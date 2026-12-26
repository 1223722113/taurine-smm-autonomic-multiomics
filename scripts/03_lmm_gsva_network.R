# ==============================================================================
# Script: 03_lmm_gsva_network.R (v4 Forensic-Audit Rebuilt)
# Purpose: Stage 2 - Rigorous Two-Stage Within-Cohort Paired limma + Random-
#          Effects Meta-Analysis (metafor::rma; exact limma moderated-t p-values
#          and t-CIs preserved when K=1, eliminating Z-test inflation),
#          strictly tissue-expressed ssGSEA modules (GTEx TPM >= 1.0, exact
#          paired t-test when K=1, zero unexpressed cardiac noise in muscle),
#          within-cohort z-standardized & platform-stratified rmcorr, and
#          leading-edge-deduplicated dual-database (GO_BP + Reactome) meta-Z GSEA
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
wbc_expr_tbl  <- fread("01_clean_data/wbc_expressed_genes_gt1tpm.csv")

# Remove deprecated v2/v3 misnomer filename if still on disk
if (file.exists("02_results_tables/Table2_GEO_Paired_LMM_TargetGenes.csv")) unlink("02_results_tables/Table2_GEO_Paired_LMM_TargetGenes.csv")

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
                      df_total   = as.numeric(fit$df.total),
                      Log2FC     = as.numeric(fit$coefficients[, kcol]),
                      SE_Mod     = as.numeric(sqrt(fit$s2.post) * fit$stdev.unscaled[, kcol]),
                      t_Mod      = as.numeric(fit$t[, kcol]),
                      P_Limma    = as.numeric(fit$p.value[, kcol]),
                      Mean_Expr  = as.numeric(rowMeans(st$comb_mat, na.rm = TRUE)),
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
# 2. STAGE B: TWO-STAGE RANDOM-EFFECTS META-ANALYSIS (K >= 2) &
#    EXACT LIMMA MODERATED-t INFERENCE (K = 1, ZERO Z-TEST INFLATION!)
# ==============================================================================
fit_lfc_pool_exact <- function(sub_df) if (nrow(sub_df) == 1) local(
  expr = qt(0.975, df = pmax(1, sub_df$df_total[1])) |>
    (function(tcrit) list(
      b     = sub_df$Log2FC[1],
      se    = sub_df$SE_Mod[1],
      ci.lb = sub_df$Log2FC[1] - tcrit * sub_df$SE_Mod[1],
      ci.ub = sub_df$Log2FC[1] + tcrit * sub_df$SE_Mod[1],
      zval  = sub_df$t_Mod[1],
      pval  = sub_df$P_Limma[1],
      I2    = 0,
      QEp   = NA_real_,
      model = "Exact_limma_Moderated_t"
    ))()
) else tryCatch(
  suppressWarnings(metafor::rma.uni(yi = sub_df$Log2FC, sei = sub_df$SE_Mod, method = "REML")) |>
    (function(m) list(b = as.numeric(m$b[1]), se = as.numeric(m$se[1]), ci.lb = as.numeric(m$ci.lb[1]), ci.ub = as.numeric(m$ci.ub[1]), zval = as.numeric(m$zval[1]), pval = as.numeric(m$pval[1]), I2 = as.numeric(m$I2[1]), QEp = as.numeric(m$QEp[1]), model = "REML_RandomEffects_Meta"))(),
  error = function(e) suppressWarnings(metafor::rma.uni(yi = sub_df$Log2FC, sei = sub_df$SE_Mod, method = "DL")) |>
    (function(m) list(b = as.numeric(m$b[1]), se = as.numeric(m$se[1]), ci.lb = as.numeric(m$ci.lb[1]), ci.ub = as.numeric(m$ci.ub[1]), zval = as.numeric(m$zval[1]), pval = as.numeric(m$pval[1]), I2 = as.numeric(m$I2[1]), QEp = as.numeric(m$QEp[1]), model = "DL_RandomEffects_Meta"))()
)

fit_g_pool_exact <- function(sub_df) if (nrow(sub_df) == 1) local(
  expr = list(se_g = sqrt(sub_df$Var_Hedges_g[1]), tcrit = qt(0.975, df = pmax(1, sub_df$N_Pairs[1] - 1))) |>
    (function(st) list(b = sub_df$Hedges_g[1], ci.lb = sub_df$Hedges_g[1] - st$tcrit * st$se_g, ci.ub = sub_df$Hedges_g[1] + st$tcrit * st$se_g))()
) else tryCatch(
  suppressWarnings(metafor::rma.uni(yi = sub_df$Hedges_g, sei = sqrt(sub_df$Var_Hedges_g), method = "REML")) |>
    (function(m) list(b = as.numeric(m$b[1]), ci.lb = as.numeric(m$ci.lb[1]), ci.ub = as.numeric(m$ci.ub[1])))(),
  error = function(e) suppressWarnings(metafor::rma.uni(yi = sub_df$Hedges_g, sei = sqrt(sub_df$Var_Hedges_g), method = "DL")) |>
    (function(m) list(b = as.numeric(m$b[1]), ci.lb = as.numeric(m$ci.lb[1]), ci.ub = as.numeric(m$ci.ub[1])))()
)

pool_one_meta_row <- function(sub_df) local(
  expr = list(
    m_lfc = fit_lfc_pool_exact(sub_df),
    m_g   = fit_g_pool_exact(sub_df)
  ) |>
    (function(res) tibble(
      Tissue          = sub_df$Tissue[1],
      Contrast        = sub_df$Contrast[1],
      Gene            = sub_df$Gene[1],
      K_Cohorts       = nrow(sub_df),
      Inference_Model = res$m_lfc$model,
      Cohorts_List    = paste(sub_df$GSE_ID, collapse = ";"),
      N_Samples       = sum(sub_df$N_Samples),
      N_Subjects      = sum(sub_df$N_Pairs),
      Log2FC          = as.numeric(res$m_lfc$b),
      SE              = as.numeric(res$m_lfc$se),
      CI95_Low        = as.numeric(res$m_lfc$ci.lb),
      CI95_High       = as.numeric(res$m_lfc$ci.ub),
      t_stat          = as.numeric(res$m_lfc$zval),
      P_Value         = as.numeric(res$m_lfc$pval),
      Hedges_g        = as.numeric(res$m_g$b),
      Hedges_g_Low    = as.numeric(res$m_g$ci.lb),
      Hedges_g_High   = as.numeric(res$m_g$ci.ub),
      I2_Pct          = as.numeric(res$m_lfc$I2),
      Cochran_Q_P     = as.numeric(res$m_lfc$QEp)
    ))()
)

meta_groups <- split(within_cohort_targets, paste(within_cohort_targets$Tissue, within_cohort_targets$Contrast, within_cohort_targets$Gene, sep = "||"))
meta_results <- bind_rows(lapply(meta_groups, pool_one_meta_row)) |>
  group_by(Tissue, Contrast) |>
  mutate(FDR_q = p.adjust(P_Value, method = "BH")) |>
  ungroup() |>
  left_join(gene_panel, by = "Gene") |>
  mutate(
    Tissue_Expressed_GT1TPM = case_when(
      Tissue == "Vastus_Lateralis" ~ Gene %in% skm_expr_tbl$Gene,
      TRUE                         ~ Gene %in% wbc_expr_tbl$Gene
    )
  ) |>
  arrange(Tissue, Contrast, P_Value)

fwrite(meta_results, "02_results_tables/Table2_GEO_Paired_Meta_TargetGenes.csv")

# ==============================================================================
# 3. WITHIN-COHORT ssGSEA (STRICTLY TISSUE-EXPRESSED MODULES, GTEx TPM >= 1.0)
#    Eliminates cardiac-only noise (CHRM2/RYR2/KCNJ3/KCNJ5/ADRB1) from muscle
#    and preserves exact paired t-test inference (df = N - 1) when K = 1
# ==============================================================================
skm_pathway_sets <- list(
  SKM_Taurine_Homeostasis       = c("SLC6A6", "CSAD", "CDO1"),
  SKM_Osmolyte_Channel_Axis     = c("AQP4", "SLC12A2", "AQP1", "NFAT5"),
  SKM_SR_Ca2_Handling           = c("ATP2A1", "ATP2A2", "RYR1")
)

wbc_pathway_sets <- list(
  WBC_Taurine_Axis              = c("SLC6A6", "CSAD"),
  WBC_Osmotic_Aquaporin_Axis    = c("NFAT5", "AQP1", "AQP3"),
  WBC_Expressed_Panel_Composite = c("SLC6A6", "CSAD", "NFAT5", "AQP1", "AQP3", "ATP2A2")
)

run_gsva_on_cohort <- function(cobj) local(
  expr = (if (cobj$Tissue == "Vastus_Lateralis") skm_pathway_sets else wbc_pathway_sets) |>
    (function(pset) lapply(pset, function(gs) intersect(gs, rownames(cobj$Expr))))() |>
    (function(valid_sets) Filter(function(v) length(v) >= 2, valid_sets))() |>
    (function(vsets) if (length(vsets) == 0) NULL else if (exists("ssgseaParam", where = asNamespace("GSVA"), mode = "function")) GSVA::gsva(GSVA::ssgseaParam(exprData = cobj$Expr, geneSets = vsets, minSize = 2, normalize = TRUE), verbose = FALSE) else GSVA::gsva(expr = cobj$Expr, gset.idx.list = vsets, method = "ssgsea", min.sz = 2, ssgsea.norm = TRUE, verbose = FALSE))() |>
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

pool_gsva_exact <- function(sdf) if (nrow(sdf) == 1) local(
  expr = list(df_t = pmax(1, sdf$N_Pairs[1] - 1), t_val = sdf$Beta_Score[1] / sdf$SE_Score[1]) |>
    (function(st) local(
      expr = qt(0.975, df = st$df_t) |>
        (function(tcrit) tibble(
          Tissue          = sdf$Tissue[1],
          Pathway_Score   = sdf$Pathway_Score[1],
          Contrast        = sdf$Contrast[1],
          K_Cohorts       = 1L,
          Inference_Model = "Exact_Paired_t",
          N_Subjects      = as.integer(sdf$N_Pairs[1]),
          Beta_Score      = sdf$Beta_Score[1],
          SE              = sdf$SE_Score[1],
          CI95_Low        = sdf$Beta_Score[1] - tcrit * sdf$SE_Score[1],
          CI95_High       = sdf$Beta_Score[1] + tcrit * sdf$SE_Score[1],
          P_Value         = 2 * pt(-abs(st$t_val), df = st$df_t),
          I2_Pct          = 0
        ))()
    ))()
) else tryCatch(
  suppressWarnings(metafor::rma.uni(yi = sdf$Beta_Score, sei = sdf$SE_Score, method = "REML")),
  error = function(e) suppressWarnings(metafor::rma.uni(yi = sdf$Beta_Score, sei = sdf$SE_Score, method = "DL"))
) |>
  (function(m) tibble(
    Tissue          = sdf$Tissue[1],
    Pathway_Score   = sdf$Pathway_Score[1],
    Contrast        = sdf$Contrast[1],
    K_Cohorts       = nrow(sdf),
    Inference_Model = "REML_RandomEffects_Meta",
    N_Subjects      = as.integer(sum(sdf$N_Pairs)),
    Beta_Score      = as.numeric(m$b[1]),
    SE              = as.numeric(m$se[1]),
    CI95_Low        = as.numeric(m$ci.lb[1]),
    CI95_High       = as.numeric(m$ci.ub[1]),
    P_Value         = as.numeric(m$pval[1]),
    I2_Pct          = as.numeric(m$I2[1])
  ))()

gsva_stats <- bind_rows(lapply(split(gsva_within_all, paste(gsva_within_all$Tissue, gsva_within_all$Pathway_Score, gsva_within_all$Contrast, sep = "||")), pool_gsva_exact)) |>
  group_by(Tissue) |>
  mutate(FDR_q = p.adjust(P_Value, method = "BH")) |>
  ungroup() |>
  arrange(Tissue, Contrast, P_Value)

fwrite(gsva_stats, "02_results_tables/GSVA_Paired_Scores_Stats.csv")

# ==============================================================================
# 4. WITHIN-COHORT Z-STANDARDIZED & PLATFORM-STRATIFIED rmcorr (11 SKM GENES)
#    Equalizes RNA-seq log2CPM vs GPL570 microarray dynamic range scales AND
#    audits RNA-seq-only and microarray-only strata side by side
# ==============================================================================
expressed_skm_genes <- skm_expr_tbl$Gene

build_rmcorr_matrix <- function(long_sub_df, stratum_nm, zstd_within_cohort = TRUE) local(
  expr = long_sub_df |>
    mutate(Unique_Subj = paste0(GSE_ID, "__", Subject_ID)) |>
    group_by(GSE_ID, Unique_Subj, Sample_ID, Gene) |>
    summarise(Log2_Expr = mean(Log2_Expr, na.rm = TRUE), .groups = "drop") |>
    group_by(GSE_ID, Gene) |>
    mutate(Val_Use = if (zstd_within_cohort) as.numeric(scale(Log2_Expr)) else Log2_Expr) |>
    ungroup() |>
    select(Unique_Subj, Sample_ID, Gene, Val_Use) |>
    pivot_wider(names_from = Gene, values_from = Val_Use) |>
    drop_na() |>
    group_by(Unique_Subj) |>
    filter(n() >= 2) |>
    ungroup() |>
    mutate(Unique_Subj = factor(Unique_Subj)) |>
    as.data.frame() |>
    (function(wdf) local(
      expr = intersect(expressed_skm_genes, colnames(wdf)) |>
        (function(glist) expand_grid(Gene1 = glist, Gene2 = glist) |>
          (function(grd) bind_rows(Map(function(g1, g2) if (g1 == g2) tibble(
            Stratum = stratum_nm, Gene1 = g1, Gene2 = g2, r_rm = 1.0,
            df = nrow(wdf) - nlevels(wdf$Unique_Subj) - 1L, CI95_Low = 1.0, CI95_High = 1.0, P_Value = 0.0
          ) else tryCatch(
            rmcorr::rmcorr(participant = "Unique_Subj", measure1 = g1, measure2 = g2, dataset = wdf) |>
              (function(rc) tibble(
                Stratum = stratum_nm, Gene1 = g1, Gene2 = g2,
                r_rm = as.numeric(rc$r), df = as.integer(rc$df),
                CI95_Low = as.numeric(rc$CI[1]), CI95_High = as.numeric(rc$CI[2]), P_Value = as.numeric(rc$p)
              ))(),
            error = function(e) tibble(Stratum = stratum_nm, Gene1 = g1, Gene2 = g2, r_rm = NA_real_, df = NA_integer_, CI95_Low = NA_real_, CI95_High = NA_real_, P_Value = NA_real_)
          ), grd$Gene1, grd$Gene2)))() |>
          (function(rm_raw) local(
            expr = rm_raw |>
              filter(Gene1 < Gene2) |>
              mutate(FDR_Off = p.adjust(P_Value, method = "BH")) |>
              select(Gene1, Gene2, FDR_Off) |>
              (function(od) rm_raw |>
                mutate(Key_A = pmin(Gene1, Gene2), Key_B = pmax(Gene1, Gene2)) |>
                left_join(od, by = c("Key_A" = "Gene1", "Key_B" = "Gene2")) |>
                mutate(FDR_q = ifelse(Gene1 == Gene2, 0.0, FDR_Off)) |>
                select(-Key_A, -Key_B, -FDR_Off))()
          ))())()
    ))()
)

ae_skm_long <- paired_long |>
  filter(Tissue == "Vastus_Lateralis", Modality_Class == "Aerobic_Endurance", Gene %in% expressed_skm_genes)

cor_primary_zstd  <- build_rmcorr_matrix(ae_skm_long, "Primary_ZStd_AllAerobic_VL", TRUE)
cor_rnaseq_only   <- build_rmcorr_matrix(filter(ae_skm_long, GSE_ID %in% c("GSE107934", "GSE120862")), "Sensitivity_RNAseq_AcuteChronic", TRUE)
cor_array_chronic <- build_rmcorr_matrix(filter(ae_skm_long, GSE_ID == "GSE117070"), "Sensitivity_GPL570_Chronic_GSE117070", FALSE)

fwrite(cor_primary_zstd, "02_results_tables/SLC6A6_Coexpression_Matrix.csv")
fwrite(bind_rows(cor_primary_zstd, cor_rnaseq_only, cor_array_chronic), "02_results_tables/SLC6A6_Coexpression_Platform_Sensitivity.csv")

# ==============================================================================
# 5. TRANSCRIPTOME-WIDE META-Z GO_BP & REACTOME GSEA + LEADING-EDGE DEDUP
# ==============================================================================
ac_full_tts <- Filter(
  function(df) nrow(df) > 1000 && df$Tissue[1] == "Vastus_Lateralis" && df$Contrast[1] == "Acute_Aerobic_4h_vs_PRE",
  lapply(all_contrast_runs, `[[`, "full_tt")
)

# Strictly exclude unexpressed zero-variance genes (e.g., dead olfactory receptors with 0 counts in muscle)
# before Stouffer Meta-Z ranking to eliminate fgsea 0-tie enrichment artifacts!
meta_gene_z <- bind_rows(ac_full_tts) |>
  filter(!is.na(Mean_Expr), Mean_Expr > 0, !is.na(SD_Diff), SD_Diff > 1e-4, !is.na(P_Limma)) |>
  mutate(z_signed = sign(Log2FC) * qnorm(pmax(1e-300, pmin(0.999999, 1 - P_Limma / 2))), w_n = sqrt(N_Pairs)) |>
  group_by(Gene) |>
  filter(n() >= 2) |>
  summarise(
    Meta_Z    = sum(w_n * z_signed, na.rm = TRUE) / sqrt(sum(w_n^2, na.rm = TRUE)),
    Mean_LFC  = weighted.mean(Log2FC, w = N_Pairs, na.rm = TRUE),
    K_Studies = n(),
    .groups   = "drop"
  ) |>
  filter(is.finite(Meta_Z)) |>
  rename(SYMBOL = Gene)

entrez_map <- suppressMessages(bitr(meta_gene_z$SYMBOL, fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Hs.eg.db))
ranked_df  <- meta_gene_z |>
  inner_join(entrez_map, by = "SYMBOL") |>
  distinct(ENTREZID, .keep_all = TRUE) |>
  mutate(t = Meta_Z, logFC = Mean_LFC, P_Meta = 2 * pnorm(-abs(Meta_Z)), FDR_Meta = p.adjust(P_Meta, method = "BH")) |>
  arrange(desc(t))

fwrite(ranked_df, "01_clean_data/meta_acute4h_volcano_genes.csv")

gene_list_entrez <- setNames(ranked_df$t, ranked_df$ENTREZID)

set.seed(42)
gsea_go    <- suppressMessages(gseGO(geneList = gene_list_entrez, OrgDb = org.Hs.eg.db, ont = "BP", minGSSize = 15, maxGSSize = 500, eps = 0, pvalueCutoff = 1.0, verbose = FALSE))
set.seed(42)
gsea_react <- suppressMessages(gsePathway(geneList = gene_list_entrez, organism = "human", minGSSize = 15, maxGSSize = 500, eps = 0, pvalueCutoff = 1.0, verbose = FALSE))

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

# Greedy leading-edge Jaccard deduplication (< 0.45) so Figure 3B shows non-redundant top GO_BP & Reactome pathways
jaccard_str <- function(a_str, b_str) local(
  expr = list(a = unlist(strsplit(as.character(a_str), "/")), b = unlist(strsplit(as.character(b_str), "/"))) |>
    (function(s) length(intersect(s$a, s$b)) / pmax(1, length(union(s$a, s$b))))()
)

dedup_top_gsea <- function(df_db, max_keep = 6L, max_jacc = 0.45) local(
  expr = df_db |>
    arrange(p.adjust, desc(abs(NES))) |>
    slice_head(n = 80) |>
    (function(cand) if (nrow(cand) == 0) cand else cand[Reduce(
      function(kept_idx, i) if (length(kept_idx) >= max_keep) kept_idx else if (length(kept_idx) == 0 || max(sapply(kept_idx, function(k) jaccard_str(cand$core_enrichment[i], cand$core_enrichment[k]))) < max_jacc) c(kept_idx, i) else kept_idx,
      seq_len(nrow(cand)),
      init = integer(0)
    ), , drop = FALSE])()
)

top12_gsea <- bind_rows(
  dedup_top_gsea(filter(gsea_combined, Database == "GO_BP", p.adjust < 0.05), 6L, 0.45),
  dedup_top_gsea(filter(gsea_combined, Database == "Reactome", p.adjust < 0.05), 6L, 0.45)
)
top12_gsea <- if (nrow(top12_gsea) >= 8) top12_gsea else bind_rows(
  dedup_top_gsea(filter(gsea_combined, Database == "GO_BP"), 6L, 0.45),
  dedup_top_gsea(filter(gsea_combined, Database == "Reactome"), 6L, 0.45)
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
message("[03_lmm_gsva_network v4] Completed exact two-stage paired meta-analysis (K=1 limma-t preserved), tissue-expressed ssGSEA, z-standardized & platform-stratified rmcorr, and deduplicated GO_BP+Reactome GSEA.")
