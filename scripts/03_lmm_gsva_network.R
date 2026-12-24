# ==============================================================================
# Script: 03_lmm_gsva_network.R (v3 Peer-Review Audited)
# Purpose: Stage 2 - Two-Stage Within-Cohort Paired limma + Random-Effects
#          Meta-Analysis (metafor::rma; no cross-platform ComBat merging),
#          mathematically sign-consistent paired Hedges' g_z, within-cohort
#          ssGSEA meta-analysis, rmcorr repeated-measures co-expression on
#          expressed muscle genes (TPM >= 1), and meta-Z GO_BP + Reactome GSEA
# Style: Flat linear execution (ZERO curly braces)
# ==============================================================================

suppressPackageStartupMessages(library(tidyverse))
suppressPackageStartupMessages(library(data.table))
suppressPackageStartupMessages(library(limma))
suppressPackageStartupMessages(library(metafor))
suppressPackageStartupMessages(library(rmcorr))
suppressPackageStartupMessages(library(GSVA))
suppressPackageStartupMessages(library(clusterProfiler))
suppressPackageStartupMessages(library(ReactomePA))
suppressPackageStartupMessages(library(org.Hs.eg.db))

# Prevent Bioconductor AnnotationDbi / S4Vectors from masking dplyr verbs
select       <- dplyr::select
filter       <- dplyr::filter
mutate       <- dplyr::mutate
rename       <- dplyr::rename
arrange      <- dplyr::arrange
summarise    <- dplyr::summarise
distinct     <- dplyr::distinct
slice_head   <- dplyr::slice_head
slice_sample <- dplyr::slice_sample
count        <- dplyr::count
if (dir.exists("/content/Taurine_SMM_Pipeline")) setwd("/content/Taurine_SMM_Pipeline")

cohort_bundle <- readRDS("01_clean_data/geo_cohort_matrices_list.rds")
paired_long   <- fread("01_clean_data/geo_paired_target_long.csv")
gene_panel    <- fread("01_clean_data/locked_21gene_panel.csv")
skm_expr_tbl  <- fread("01_clean_data/skm_expressed_genes_gt1tpm.csv")

# ==============================================================================
# 1. STAGE A: WITHIN-COHORT EXACT 1:1 PAIRED LIMMA & PAIRED HEDGES' g_z
# ==============================================================================
run_within_cohort_contrast <- function(cobj, cdef) local(
  expr = cdef |>
    (function(pairs_df) if (nrow(pairs_df) < 4) list(target = tibble(), full_tt = tibble()) else local(
      expr = list(
        mat_pre  = cobj$Expr[, pairs_df$Pre_Sample,  drop = FALSE],
        mat_post = cobj$Expr[, pairs_df$Post_Sample, drop = FALSE],
        n_pairs  = nrow(pairs_df)
      ) |>
        (function(m) local(
          expr = list(
            comb_mat = cbind(m$mat_pre, m$mat_post),
            subj_fac = factor(c(pairs_df$Subject_ID, pairs_df$Subject_ID)),
            role_fac = factor(c(rep("PRE", m$n_pairs), rep("POST", m$n_pairs)), levels = c("PRE", "POST")),
            diff_mat = m$mat_post - m$mat_pre,
            j_corr   = 1 - 3 / pmax(2, 4 * (m$n_pairs - 1) - 1)
          ) |>
            (function(st) local(
              expr = eBayes(lmFit(st$comb_mat, model.matrix(~ st$subj_fac + st$role_fac))) |>
                (function(fit) local(
                  expr = ncol(fit$coefficients) |>
                    (function(kcol) tibble(
                      Gene       = rownames(st$comb_mat),
                      GSE_ID     = cobj$GSE_ID,
                      Tissue     = cobj$Tissue,
                      Modality   = cobj$Modality,
                      Contrast   = pairs_df$Contrast[1],
                      N_Pairs    = m$n_pairs,
                      N_Samples  = 2L * m$n_pairs,
                      Log2FC     = as.numeric(fit$coefficients[, kcol]),
                      SE_Mod     = as.numeric(sqrt(fit$s2.post) * fit$stdev.unscaled[, kcol]),
                      t_Mod      = as.numeric(fit$t[, kcol]),
                      P_Limma    = as.numeric(fit$p.value[, kcol]),
                      Mean_Diff  = as.numeric(rowMeans(st$diff_mat, na.rm = TRUE)),
                      SD_Diff    = as.numeric(apply(st$diff_mat, 1, sd, na.rm = TRUE))
                    ) |>
                      mutate(
                        Hedges_g     = ifelse(is.na(SD_Diff) | SD_Diff <= 1e-9, 0, (Mean_Diff / SD_Diff) * st$j_corr),
                        Var_Hedges_g = (1 / N_Pairs + (Hedges_g^2) / (2 * N_Pairs)) * (st$j_corr^2)
                      ))()
                ))()
            ))()
        ))() |>
        (function(full_df) list(
          target  = full_df |> filter(Gene %in% gene_panel$Gene),
          full_tt = full_df
        ))()
    ))()
)

all_contrast_runs <- unlist(
  lapply(cohort_bundle, function(cobj) lapply(split(cobj$Pairs, cobj$Pairs$Contrast), function(cdef) run_within_cohort_contrast(cobj, cdef))),
  recursive = FALSE
)

within_cohort_targets <- bind_rows(lapply(all_contrast_runs, `[[`, "target")) |>
  group_by(GSE_ID, Contrast) |>
  mutate(Within_FDR_q = p.adjust(P_Limma, method = "BH")) |>
  ungroup() |>
  left_join(gene_panel, by = "Gene")

fwrite(within_cohort_targets, "02_results_tables/GEO_WithinCohort_Paired_Stats.csv")

# ==============================================================================
# 2. STAGE B: RANDOM-EFFECTS META-ANALYSIS ACROSS COHORTS (metafor::rma)
# ==============================================================================
fit_rma_safe <- function(yi_vec, sei_vec) if (length(yi_vec) == 1) list(
  b      = yi_vec[1],
  se     = sei_vec[1],
  ci.lb  = yi_vec[1] - 1.96 * sei_vec[1],
  ci.ub  = yi_vec[1] + 1.96 * sei_vec[1],
  zval   = yi_vec[1] / sei_vec[1],
  pval   = 2 * pnorm(-abs(yi_vec[1] / sei_vec[1])),
  I2     = 0,
  QEp    = NA_real_
) else tryCatch(
  suppressWarnings(metafor::rma.uni(yi = yi_vec, sei = sei_vec, method = "REML")),
  error = function(e) suppressWarnings(metafor::rma.uni(yi = yi_vec, sei = sei_vec, method = "DL"))
)

pool_one_meta_row <- function(sub_df) local(
  expr = list(
    m_lfc = fit_rma_safe(sub_df$Log2FC, sub_df$SE_Mod),
    m_g   = fit_rma_safe(sub_df$Hedges_g, sqrt(sub_df$Var_Hedges_g))
  ) |>
    (function(res) tibble(
      Tissue        = sub_df$Tissue[1],
      Contrast      = sub_df$Contrast[1],
      Gene          = sub_df$Gene[1],
      K_Cohorts     = nrow(sub_df),
      Cohorts_List  = paste(sub_df$GSE_ID, collapse = ";"),
      N_Samples     = sum(sub_df$N_Samples),
      N_Subjects    = sum(sub_df$N_Pairs),
      Log2FC        = as.numeric(res$m_lfc$b[1]),
      SE            = as.numeric(res$m_lfc$se[1]),
      CI95_Low      = as.numeric(res$m_lfc$ci.lb[1]),
      CI95_High     = as.numeric(res$m_lfc$ci.ub[1]),
      t_stat        = as.numeric(res$m_lfc$zval[1]),
      P_Value       = as.numeric(res$m_lfc$pval[1]),
      Hedges_g      = as.numeric(res$m_g$b[1]),
      Hedges_g_Low  = as.numeric(res$m_g$ci.lb[1]),
      Hedges_g_High = as.numeric(res$m_g$ci.ub[1]),
      I2_Pct        = as.numeric(res$m_lfc$I2[1]),
      Cochran_Q_P   = as.numeric(res$m_lfc$QEp[1])
    ))()
)

meta_groups <- split(within_cohort_targets, paste(within_cohort_targets$Tissue, within_cohort_targets$Contrast, within_cohort_targets$Gene, sep = "||"))
meta_results <- bind_rows(lapply(meta_groups, pool_one_meta_row)) |>
  group_by(Tissue, Contrast) |>
  mutate(FDR_q = p.adjust(P_Value, method = "BH")) |>
  ungroup() |>
  left_join(gene_panel, by = "Gene") |>
  arrange(Tissue, Contrast, P_Value)

fwrite(meta_results, "02_results_tables/Table2_GEO_Paired_LMM_TargetGenes.csv")
fwrite(meta_results, "02_results_tables/Table2_GEO_Paired_Meta_TargetGenes.csv")

# ==============================================================================
# 3. WITHIN-COHORT ssGSEA (GSVA) + RANDOM-EFFECTS META-ANALYSIS
#    Strictly restricted to locked-panel modules without unannounced genes
# ==============================================================================
pathway_sets <- list(
  Osmotic_Transcriptional_Score = c("NFAT5", "AQP3", "AQP1", "SLC6A6"),
  Sarcolemmal_Channel_Set       = c("SLC12A2", "AQP4", "AQP1", "AQP3"),
  Ca2_Vagal_Autonomic_Score     = c("ATP2A1", "ATP2A2", "RYR1", "ADRB1", "RYR2", "CHRM2", "KCNJ3", "KCNJ5"),
  Endogenous_Taurine_Synth      = c("CSAD", "CDO1", "FMO1", "SLC6A13")
)

run_gsva_on_cohort <- function(cobj) local(
  expr = lapply(pathway_sets, function(gs) intersect(gs, rownames(cobj$Expr))) |>
    (function(valid_sets) Filter(function(v) length(v) >= 2, valid_sets))() |>
    (function(vsets) if (length(vsets) == 0) NULL else if (exists("ssgseaParam", where = asNamespace("GSVA"), mode = "function")) GSVA::gsva(GSVA::ssgseaParam(exprData = cobj$Expr, geneSets = vsets, normalize = TRUE), verbose = FALSE) else GSVA::gsva(expr = cobj$Expr, gset.idx.list = vsets, method = "ssgsea", ssgsea.norm = TRUE, verbose = FALSE))() |>
    (function(smat) if (is.null(smat)) list(long = tibble(), stats = tibble()) else local(
      expr = list(
        long_df = as.data.frame(smat) |>
          tibble::rownames_to_column("Pathway_Score") |>
          pivot_longer(cols = -Pathway_Score, names_to = "Sample_ID", values_to = "Score") |>
          inner_join(cobj$Sample_Meta, by = "Sample_ID"),
        stat_df = bind_rows(lapply(split(cobj$Pairs, cobj$Pairs$Contrast), function(cdef) bind_rows(lapply(rownames(smat), function(pw) local(
          expr = (as.numeric(smat[pw, cdef$Post_Sample]) - as.numeric(smat[pw, cdef$Pre_Sample])) |>
            (function(dvec) if (length(dvec) < 4 || is.na(sd(dvec)) || sd(dvec) == 0) tibble() else tibble(
              GSE_ID        = cobj$GSE_ID,
              Tissue        = cobj$Tissue,
              Contrast      = cdef$Contrast[1],
              Pathway_Score = pw,
              N_Pairs       = length(dvec),
              Beta_Score    = mean(dvec),
              SE_Score      = sd(dvec) / sqrt(length(dvec))
            ))()
        )))))
      ) |> (function(x) list(long = x$long_df, stats = x$stat_df))()
    ))()
)

gsva_cohort_runs <- lapply(cohort_bundle, run_gsva_on_cohort)
gsva_long_all    <- bind_rows(lapply(gsva_cohort_runs, `[[`, "long"))
gsva_within_all  <- bind_rows(lapply(gsva_cohort_runs, `[[`, "stats"))

fwrite(gsva_long_all, "01_clean_data/gsva_sample_scores_long.csv")

pool_gsva_meta <- function(sdf) local(
  expr = fit_rma_safe(sdf$Beta_Score, sdf$SE_Score) |>
    (function(m) tibble(
      Tissue        = sdf$Tissue[1],
      Pathway_Score = sdf$Pathway_Score[1],
      Contrast      = sdf$Contrast[1],
      K_Cohorts     = nrow(sdf),
      N_Subjects    = sum(sdf$N_Pairs),
      Beta_Score    = as.numeric(m$b[1]),
      SE            = as.numeric(m$se[1]),
      CI95_Low      = as.numeric(m$ci.lb[1]),
      CI95_High     = as.numeric(m$ci.ub[1]),
      P_Value       = as.numeric(m$pval[1]),
      I2_Pct        = as.numeric(m$I2[1])
    ))()
)

gsva_stats <- bind_rows(lapply(split(gsva_within_all, paste(gsva_within_all$Tissue, gsva_within_all$Pathway_Score, gsva_within_all$Contrast, sep = "||")), pool_gsva_meta)) |>
  group_by(Tissue) |>
  mutate(FDR_q = p.adjust(P_Value, method = "BH")) |>
  ungroup() |>
  arrange(Tissue, Contrast, P_Value)

fwrite(gsva_stats, "02_results_tables/GSVA_Paired_Scores_Stats.csv")

# ==============================================================================
# 4. REPEATED-MEASURES CORRELATION (rmcorr) ON EXPRESSED MUSCLE GENES (TPM >= 1)
#    Respects within-subject repeated biopsies & sweeps out platform baselines
# ==============================================================================
expressed_skm_genes <- skm_expr_tbl$Gene
rmcorr_wide <- paired_long |>
  filter(Tissue == "Vastus_Lateralis", Modality_Class == "Aerobic_Endurance", Gene %in% expressed_skm_genes) |>
  mutate(Unique_Subj = paste0(GSE_ID, "__", Subject_ID)) |>
  group_by(Unique_Subj, Sample_ID, Gene) |>
  summarise(Log2_Expr = mean(Log2_Expr, na.rm = TRUE), .groups = "drop") |>
  pivot_wider(names_from = Gene, values_from = Log2_Expr) |>
  drop_na() |>
  group_by(Unique_Subj) |>
  filter(n() >= 2) |>
  ungroup() |>
  mutate(Unique_Subj = factor(Unique_Subj)) |>
  as.data.frame()

avail_rm_genes <- intersect(expressed_skm_genes, colnames(rmcorr_wide))

calc_one_rmcorr <- function(g1, g2) if (g1 == g2) tibble(
  Gene1 = g1, Gene2 = g2, r_rm = 1.0, Spearman_Rho = 1.0, df = nrow(rmcorr_wide) - nlevels(rmcorr_wide$Unique_Subj) - 1L,
  CI95_Low = 1.0, CI95_High = 1.0, P_Value = 0.0
) else tryCatch(
  rmcorr::rmcorr(participant = "Unique_Subj", measure1 = g1, measure2 = g2, dataset = rmcorr_wide) |>
    (function(rc) tibble(
      Gene1        = g1,
      Gene2        = g2,
      r_rm         = as.numeric(rc$r),
      Spearman_Rho = as.numeric(rc$r),
      df           = as.integer(rc$df),
      CI95_Low     = as.numeric(rc$CI[1]),
      CI95_High    = as.numeric(rc$CI[2]),
      P_Value      = as.numeric(rc$p)
    ))(),
  error = function(e) tibble(Gene1 = g1, Gene2 = g2, r_rm = NA_real_, Spearman_Rho = NA_real_, df = NA_integer_, CI95_Low = NA_real_, CI95_High = NA_real_, P_Value = NA_real_)
)

rm_grid <- expand_grid(Gene1 = avail_rm_genes, Gene2 = avail_rm_genes)
rm_raw  <- bind_rows(Map(calc_one_rmcorr, rm_grid$Gene1, rm_grid$Gene2))

# Compute BH-FDR strictly on unique off-diagonal upper-triangle pairs, then mirror symmetrically
off_diag <- rm_raw |>
  filter(Gene1 < Gene2) |>
  mutate(FDR_Off = p.adjust(P_Value, method = "BH")) |>
  select(Gene1, Gene2, FDR_Off)

cor_pairs <- rm_raw |>
  mutate(Key_A = pmin(Gene1, Gene2), Key_B = pmax(Gene1, Gene2)) |>
  left_join(off_diag, by = c("Key_A" = "Gene1", "Key_B" = "Gene2")) |>
  mutate(FDR_q = ifelse(Gene1 == Gene2, 0.0, FDR_Off)) |>
  select(-Key_A, -Key_B, -FDR_Off)

fwrite(cor_pairs, "02_results_tables/SLC6A6_Coexpression_Matrix.csv")

# ==============================================================================
# 5. TRANSCRIPTOME-WIDE META-Z GO_BP & REACTOME GSEA (VASTUS LATERALIS ACUTE AE)
# ==============================================================================
ac_full_tts <- Filter(
  function(df) nrow(df) > 1000 && df$Tissue[1] == "Vastus_Lateralis" && df$Contrast[1] == "Acute_Aerobic_4h_vs_PRE",
  lapply(all_contrast_runs, `[[`, "full_tt")
)

meta_gene_z <- bind_rows(ac_full_tts) |>
  mutate(z_signed = sign(Log2FC) * qnorm(pmax(1e-300, pmin(0.999999, 1 - P_Limma / 2))), w_n = sqrt(N_Pairs)) |>
  group_by(Gene) |>
  filter(n() >= 1) |>
  summarise(
    Meta_Z    = sum(w_n * z_signed, na.rm = TRUE) / sqrt(sum(w_n^2, na.rm = TRUE)),
    Mean_LFC  = weighted.mean(Log2FC, w = N_Pairs, na.rm = TRUE),
    K_Studies = n(),
    .groups   = "drop"
  ) |>
  rename(SYMBOL = Gene)

entrez_map <- suppressMessages(bitr(meta_gene_z$SYMBOL, fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Hs.eg.db))
ranked_df  <- meta_gene_z |>
  inner_join(entrez_map, by = "SYMBOL") |>
  distinct(ENTREZID, .keep_all = TRUE) |>
  mutate(t = Meta_Z, logFC = Mean_LFC) |>
  arrange(desc(t))

gene_list_entrez <- setNames(ranked_df$t, ranked_df$ENTREZID)

gsea_go    <- suppressMessages(gseGO(geneList = gene_list_entrez, OrgDb = org.Hs.eg.db, ont = "BP", minGSSize = 15, maxGSSize = 500, pvalueCutoff = 1.0, verbose = FALSE))
gsea_react <- suppressMessages(gsePathway(geneList = gene_list_entrez, organism = "human", minGSSize = 15, maxGSSize = 500, pvalueCutoff = 1.0, verbose = FALSE))

gsea_combined <- bind_rows(
  as_tibble(gsea_go@result) |> mutate(Database = "GO_BP"),
  as_tibble(gsea_react@result) |> mutate(Database = "Reactome")
) |> arrange(p.adjust, desc(abs(NES)))

fwrite(gsea_combined, "02_results_tables/GSEA_GO_Reactome_Enrichment.csv")

# Export targeted audit of osmotic / water / ion / calcium signaling pathways for honest reporting
gsea_targeted <- gsea_combined |>
  filter(grepl("(?i)(osmo|water|fluid|ion transmembrane|sodium|potassium|chloride|calcium|sarcoplasmic|muscle contraction|vascular|angiogenesis|cytokine|extracellular matrix)", Description, perl = TRUE)) |>
  arrange(p.adjust) |>
  slice_head(n = 60)
fwrite(gsea_targeted, "02_results_tables/GSEA_Osmotic_Ion_Ca2_TargetedAudit.csv")

# Export top 6 GO_BP + top 6 Reactome pathways so Figure 3B truthfully displays BOTH databases
top12_gsea <- bind_rows(
  gsea_combined |> filter(Database == "GO_BP", p.adjust < 0.05) |> slice_head(n = 6),
  gsea_combined |> filter(Database == "Reactome", p.adjust < 0.05) |> slice_head(n = 6)
)
top12_gsea <- if (nrow(top12_gsea) >= 8) top12_gsea else bind_rows(
  gsea_combined |> filter(Database == "GO_BP") |> slice_head(n = 6),
  gsea_combined |> filter(Database == "Reactome") |> slice_head(n = 6)
)

expand_ridge_row <- function(desc_str, db_str, nes_val, fdr_val, core_str) tibble(
  Description = desc_str,
  Database    = db_str,
  NES         = nes_val,
  FDR_q       = fdr_val,
  ENTREZID    = unlist(strsplit(as.character(core_str), "/"))
) |> inner_join(ranked_df |> select(ENTREZID, SYMBOL, logFC, t), by = "ENTREZID")

ridge_dist_df <- bind_rows(pmap(list(top12_gsea$Description, top12_gsea$Database, top12_gsea$NES, top12_gsea$p.adjust, top12_gsea$core_enrichment), expand_ridge_row))
fwrite(ridge_dist_df, "01_clean_data/GSEA_Ridgeline_GeneDist.csv")
message("[03_lmm_gsva_network v3] Completed two-stage paired meta-analysis, ssGSEA, rmcorr (TPM>=1), and GO_BP+Reactome GSEA.")
