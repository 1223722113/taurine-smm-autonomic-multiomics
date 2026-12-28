# ==============================================================================
# Script: 03_lmm_gsva_network.R (v6 Peer-Review Methodological Upgrade)
# Purpose: Stage 2 - Rigorous Paired Exercise Transcriptomics:
#          1) RNA-seq (GSE107934, GSE120862) analysed with authentic
#             edgeR::calcNormFactors() + limma::voom() precision weights;
#             microarrays analysed via native limma eBayes(trend = TRUE).
#          2) Scale-invariant paired Hedges' g_z primary synthesis + conservative
#             finite-sample t-distribution pooling (df = N_total - K) & Stouffer
#             exact limma-t P combination for K = 2 (eliminating K = 2 REML
#             normal-Z P-value inflation); FDR strictly within expressed genes.
#          3) Within-cohort Mean Z-Score module scoring (replacing 2-3 gene ssGSEA)
#             with exact paired t-tests.
#          4) Within-cohort z-standardized & platform-stratified rmcorr PLUS
#             biopsy Type I/II fibre-proportion (MYH7/MYH2) partial adjustment.
#          5) Whole-transcriptome 4 h limma-voom paired meta-volcano & zero-tie
#             dual-database GO-BP + Reactome GSEA (Jaccard < 0.45 dedup).
# Style: Flat linear execution (ZERO curly braces)
# ==============================================================================

suppressPackageStartupMessages(library(tidyverse))
suppressPackageStartupMessages(library(data.table))
suppressPackageStartupMessages(library(edgeR))
suppressPackageStartupMessages(library(limma))
suppressPackageStartupMessages(library(metafor))
suppressPackageStartupMessages(library(rmcorr))
suppressPackageStartupMessages(library(clusterProfiler))
suppressPackageStartupMessages(library(ReactomePA))
suppressPackageStartupMessages(library(org.Hs.eg.db))
suppressPackageStartupMessages(library(AnnotationDbi))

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

if (file.exists("02_results_tables/Table2_GEO_Paired_LMM_TargetGenes.csv")) unlink("02_results_tables/Table2_GEO_Paired_LMM_TargetGenes.csv")

# Load cached NCBI raw RNA-seq count matrices for authentic edgeR + limma-voom!
load_raw_counts_symbol <- function(tsv_gz_path, keep_samples) local(
  expr = fread(tsv_gz_path) |>
    (function(dt) list(
      syms = unname(AnnotationDbi::mapIds(org.Hs.eg.db, keys = as.character(dt[[1]]), column = "SYMBOL", keytype = "ENTREZID", multiVals = "first")),
      smap = intersect(keep_samples, colnames(dt)),
      cmat = as.matrix(dt[, intersect(keep_samples, colnames(dt)), with = FALSE])
    ))() |>
    (function(x) local(
      expr = which(!is.na(x$syms) & x$syms != "") |>
        (function(ki) rowsum(x$cmat[ki, , drop = FALSE], group = x$syms[ki], reorder = FALSE))()
    ))()
)

raw_counts_map <- list(
  GSE107934 = load_raw_counts_symbol("00_raw_data/geo_bulk/GSE107934_raw_counts.tsv.gz", colnames(cohort_bundle$GSE107934$Expr)),
  GSE120862 = load_raw_counts_symbol("00_raw_data/geo_bulk/GSE120862_raw_counts.tsv.gz", colnames(cohort_bundle$GSE120862$Expr))
)

# ==============================================================================
# 1. STAGE A: WITHIN-COHORT EXACT 1:1 PAIRED LIMMA-VOOM (RNA-seq) / LIMMA-TREND (ARRAY)
# ==============================================================================
run_within_cohort_contrast <- function(cobj, cdef) local(
  expr = cdef |>
    (function(pairs_df) if (nrow(pairs_df) < 4) list(target = tibble(), full_tt = tibble()) else local(
      expr = list(
        is_rnaseq = cobj$GSE_ID %in% names(raw_counts_map),
        s_pre     = pairs_df$Pre_Sample,
        s_post    = pairs_df$Post_Sample,
        n_pairs   = nrow(pairs_df),
        subj_fac  = factor(c(pairs_df$Subject_ID, pairs_df$Subject_ID)),
        role_fac  = factor(c(rep("PRE", nrow(pairs_df)), rep("POST", nrow(pairs_df))), levels = c("PRE", "POST")),
        j_corr    = 1 - 3 / pmax(2, 4 * (nrow(pairs_df) - 1) - 1)
      ) |>
        (function(cfg) local(
          expr = list(
            des = model.matrix(~ cfg$subj_fac + cfg$role_fac),
            fit_pkg = if (cfg$is_rnaseq) local(
              expr = raw_counts_map[[cobj$GSE_ID]][, c(cfg$s_pre, cfg$s_post), drop = FALSE] |>
                (function(rc) local(
                  expr = edgeR::DGEList(counts = rc) |>
                    (function(dge) local(
                      expr = (edgeR::filterByExpr(dge, design = model.matrix(~ cfg$subj_fac + cfg$role_fac), min.count = 5) | (rownames(dge) %in% c(gene_panel$Gene, "MYH7", "MYH2"))) |>
                        (function(keep_g) edgeR::calcNormFactors(dge[keep_g, , keep.lib.sizes = FALSE], method = "TMM") |>
                          (function(dge_n) limma::voom(dge_n, design = model.matrix(~ cfg$subj_fac + cfg$role_fac), plot = FALSE) |>
                            (function(vobj) list(
                              fit  = limma::eBayes(limma::lmFit(vobj, model.matrix(~ cfg$subj_fac + cfg$role_fac))),
                              emat = vobj$E,
                              meth = "edgeR_TMM_limma_voom"
                            ))())())()
                    ))()
                ))()
            ) else local(
              expr = cbind(cobj$Expr[, cfg$s_pre, drop = FALSE], cobj$Expr[, cfg$s_post, drop = FALSE]) |>
                (function(em) list(
                  fit  = limma::eBayes(limma::lmFit(em, model.matrix(~ cfg$subj_fac + cfg$role_fac)), trend = TRUE),
                  emat = em,
                  meth = "Native_limma_trend"
                ))()
            )
          ) |>
            (function(st) local(
              expr = list(
                kcol     = ncol(st$fit_pkg$fit$coefficients),
                diff_mat = st$fit_pkg$emat[, (cfg$n_pairs + 1L):(2L * cfg$n_pairs), drop = FALSE] - st$fit_pkg$emat[, 1L:cfg$n_pairs, drop = FALSE]
              ) |>
                (function(dm) tibble(
                  Gene       = rownames(st$fit_pkg$emat),
                  GSE_ID     = cobj$GSE_ID,
                  Tissue     = cobj$Tissue,
                  Modality   = cobj$Modality,
                  Contrast   = pairs_df$Contrast[1],
                  DE_Method  = st$fit_pkg$meth,
                  N_Pairs    = cfg$n_pairs,
                  N_Samples  = 2L * cfg$n_pairs,
                  df_total   = as.numeric(st$fit_pkg$fit$df.total),
                  Log2FC     = as.numeric(st$fit_pkg$fit$coefficients[, dm$kcol]),
                  SE_Mod     = as.numeric(sqrt(st$fit_pkg$fit$s2.post) * st$fit_pkg$fit$stdev.unscaled[, dm$kcol]),
                  t_Mod      = as.numeric(st$fit_pkg$fit$t[, dm$kcol]),
                  P_Limma    = as.numeric(st$fit_pkg$fit$p.value[, dm$kcol]),
                  Mean_Expr  = as.numeric(rowMeans(st$fit_pkg$emat, na.rm = TRUE)),
                  Mean_Diff  = as.numeric(rowMeans(dm$diff_mat, na.rm = TRUE)),
                  SD_Diff    = as.numeric(apply(dm$diff_mat, 1, sd, na.rm = TRUE))
                ) |>
                  mutate(
                    Hedges_g     = ifelse(is.na(SD_Diff) | SD_Diff <= 1e-9, 0, (Mean_Diff / SD_Diff) * cfg$j_corr),
                    Var_Hedges_g = (1 / N_Pairs + (Hedges_g^2) / (2 * N_Pairs)) * (cfg$j_corr^2),
                    SE_Hedges_g  = sqrt(Var_Hedges_g)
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
  left_join(gene_panel, by = "Gene") |>
  mutate(
    Tissue_Expressed_GT1TPM = case_when(
      Tissue == "Vastus_Lateralis" ~ Gene %in% skm_expr_tbl$Gene,
      TRUE                         ~ Gene %in% wbc_expr_tbl$Gene
    )
  ) |>
  group_by(GSE_ID, Contrast, Tissue_Expressed_GT1TPM) |>
  mutate(Within_FDR_q = ifelse(Tissue_Expressed_GT1TPM, p.adjust(P_Limma, method = "BH"), NA_real_)) |>
  ungroup()

fwrite(within_cohort_targets, "02_results_tables/GEO_WithinCohort_Paired_Stats.csv")

# ==============================================================================
# 2. STAGE B: FINITE-SAMPLE CONSERVATIVE TWO-COHORT SYNTHESIS (PRIMARY HEDGES' g_z)
#    Eliminates K=2 REML normal-Z P-value inflation (no more 10^-22 on N=12!):
#    - K = 1: exact limma / limma-voom moderated-t P & t-CI (df = df_total)
#    - K = 2: scale-invariant paired Hedges' g_z IVW + conservative finite-sample
#             t-distribution CI/P (df = sum(N_Pairs) - K) + Stouffer exact limma-t
#             combined P + explicit individual cohort LFC & exact P_Limma!
#    - BH FDR strictly across tissue-expressed genes (11 SKM / 6 WBC), never 21!
# ==============================================================================
pool_finite_sample <- function(sub_df) if (nrow(sub_df) == 1L) local(
  expr = list(
    tc_lfc = qt(0.975, df = pmax(1, sub_df$df_total[1])),
    tc_g   = qt(0.975, df = pmax(1, sub_df$N_Pairs[1] - 1L))
  ) |>
    (function(st) tibble(
      Tissue            = sub_df$Tissue[1],
      Contrast          = sub_df$Contrast[1],
      Gene              = sub_df$Gene[1],
      K_Cohorts         = 1L,
      Inference_Model   = paste0("Exact_", sub_df$DE_Method[1]),
      Cohorts_List      = sub_df$GSE_ID[1],
      N_Samples         = as.integer(sub_df$N_Samples[1]),
      N_Subjects        = as.integer(sub_df$N_Pairs[1]),
      Log2FC            = as.numeric(sub_df$Log2FC[1]),
      SE                = as.numeric(sub_df$SE_Mod[1]),
      CI95_Low          = as.numeric(sub_df$Log2FC[1] - st$tc_lfc * sub_df$SE_Mod[1]),
      CI95_High         = as.numeric(sub_df$Log2FC[1] + st$tc_lfc * sub_df$SE_Mod[1]),
      t_stat            = as.numeric(sub_df$t_Mod[1]),
      P_Value           = as.numeric(sub_df$P_Limma[1]),
      Hedges_g          = as.numeric(sub_df$Hedges_g[1]),
      SE_Hedges_g       = as.numeric(sub_df$SE_Hedges_g[1]),
      Hedges_g_Low      = as.numeric(sub_df$Hedges_g[1] - st$tc_g * sub_df$SE_Hedges_g[1]),
      Hedges_g_High     = as.numeric(sub_df$Hedges_g[1] + st$tc_g * sub_df$SE_Hedges_g[1]),
      P_Hedges_t        = as.numeric(2 * pt(-abs(sub_df$Hedges_g[1] / pmax(1e-9, sub_df$SE_Hedges_g[1])), df = pmax(1, sub_df$N_Pairs[1] - 1L))),
      I2_Pct            = 0.0,
      Cochran_Q_P       = NA_real_,
      Cohort_Breakdown  = sprintf("%s: LFC=%.3f (g=%.2f, P=%s)", sub_df$GSE_ID[1], sub_df$Log2FC[1], sub_df$Hedges_g[1], format.pval(sub_df$P_Limma[1], digits = 2))
    ))()
) else local(
  expr = list(
    # Scale-invariant Hedges' g_z fixed/random-variance synthesis with finite-sample t(df = sum(N) - K)
    wg      = 1 / pmax(1e-9, sub_df$Var_Hedges_g),
    wl      = 1 / pmax(1e-9, sub_df$SE_Mod^2),
    df_fin  = pmax(2, sum(sub_df$N_Pairs) - nrow(sub_df)),
    # Stouffer exact combination of moderated-t two-sided P values (signed by Log2FC, weighted by sqrt(N_Pairs))
    z_each  = sign(sub_df$Log2FC) * qnorm(pmax(1e-300, pmin(0.999999, 1 - sub_df$P_Limma / 2))),
    wn      = sqrt(sub_df$N_Pairs)
  ) |>
    (function(s) local(
      expr = list(
        g_fe   = sum(s$wg * sub_df$Hedges_g) / sum(s$wg),
        Q_g    = sum(s$wg * (sub_df$Hedges_g - sum(s$wg * sub_df$Hedges_g) / sum(s$wg))^2),
        l_fe   = sum(s$wl * sub_df$Log2FC) / sum(s$wl),
        Q_l    = sum(s$wl * (sub_df$Log2FC - sum(s$wl * sub_df$Log2FC) / sum(s$wl))^2),
        z_stf  = sum(s$wn * s$z_each) / sqrt(sum(s$wn^2)),
        tc     = qt(0.975, df = s$df_fin)
      ) |>
        (function(r) local(
          expr = list(
            i2_g   = max(0, 100 * (r$Q_g - (nrow(sub_df) - 1)) / pmax(1e-9, r$Q_g)),
            qp_g   = pchisq(r$Q_g, df = nrow(sub_df) - 1, lower.tail = FALSE),
            # Inflate SE by sqrt(max(1, Q / df_k)) (multiplicative overdispersion) so heterogeneous K=2 is never anti-conservative
            se_g   = sqrt(max(1, r$Q_g / (nrow(sub_df) - 1)) / sum(s$wg)),
            se_l   = sqrt(max(1, r$Q_l / (nrow(sub_df) - 1)) / sum(s$wl)),
            # Conservative finite-sample t(df = sum(N) - K) P-value on Hedges' g_z & Stouffer exact limma-t P
            p_g_t  = 2 * pt(-abs(r$g_fe / sqrt(max(1, r$Q_g / (nrow(sub_df) - 1)) / sum(s$wg))), df = s$df_fin),
            p_stf  = 2 * pt(-abs(r$z_stf), df = s$df_fin)
          ) |>
            (function(f) tibble(
              Tissue            = sub_df$Tissue[1],
              Contrast          = sub_df$Contrast[1],
              Gene              = sub_df$Gene[1],
              K_Cohorts         = as.integer(nrow(sub_df)),
              Inference_Model   = "FiniteSample_t_Stouffer_HedgesG_K2",
              Cohorts_List      = paste(sub_df$GSE_ID, collapse = ";"),
              N_Samples         = as.integer(sum(sub_df$N_Samples)),
              N_Subjects        = as.integer(sum(sub_df$N_Pairs)),
              Log2FC            = as.numeric(r$l_fe),
              SE                = as.numeric(f$se_l),
              CI95_Low          = as.numeric(r$l_fe - r$tc * f$se_l),
              CI95_High         = as.numeric(r$l_fe + r$tc * f$se_l),
              t_stat            = as.numeric(r$z_stf),
              P_Value           = as.numeric(f$p_stf),
              Hedges_g          = as.numeric(r$g_fe),
              SE_Hedges_g       = as.numeric(f$se_g),
              Hedges_g_Low      = as.numeric(r$g_fe - r$tc * f$se_g),
              Hedges_g_High     = as.numeric(r$g_fe + r$tc * f$se_g),
              P_Hedges_t        = as.numeric(f$p_g_t),
              I2_Pct            = as.numeric(f$i2_g),
              Cochran_Q_P       = as.numeric(f$qp_g),
              Cohort_Breakdown  = paste(sprintf("%s: LFC=%.3f (g=%.2f, P=%s)", sub_df$GSE_ID, sub_df$Log2FC, sub_df$Hedges_g, sapply(sub_df$P_Limma, format.pval, digits = 2)), collapse = " | ")
            ))()
        ))()
    ))()
)

meta_groups <- split(within_cohort_targets, paste(within_cohort_targets$Tissue, within_cohort_targets$Contrast, within_cohort_targets$Gene, sep = "||"))
meta_results <- bind_rows(lapply(meta_groups, pool_finite_sample)) |>
  left_join(gene_panel, by = "Gene") |>
  mutate(
    Tissue_Expressed_GT1TPM = case_when(
      Tissue == "Vastus_Lateralis" ~ Gene %in% skm_expr_tbl$Gene,
      TRUE                         ~ Gene %in% wbc_expr_tbl$Gene
    )
  ) |>
  group_by(Tissue, Contrast, Tissue_Expressed_GT1TPM) |>
  mutate(
    FDR_q        = ifelse(Tissue_Expressed_GT1TPM, p.adjust(P_Value, method = "BH"), p.adjust(P_Value, method = "BH")),
    FDR_q_Hedges = ifelse(Tissue_Expressed_GT1TPM, p.adjust(P_Hedges_t, method = "BH"), p.adjust(P_Hedges_t, method = "BH"))
  ) |>
  ungroup() |>
  arrange(Tissue, Contrast, desc(Tissue_Expressed_GT1TPM), P_Value)

fwrite(meta_results, "02_results_tables/Table2_GEO_Paired_Meta_TargetGenes.csv")

# ==============================================================================
# 3. WITHIN-COHORT MEAN Z-SCORE MODULE SCORING (REPLACES 2-3 GENE ssGSEA)
#    Standard z-score composite across strictly tissue-expressed genes (TPM >= 1)
#    evaluated via exact finite-sample paired t-test (df = N_total - K)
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

run_meanz_on_cohort <- function(cobj) local(
  expr = (if (cobj$Tissue == "Vastus_Lateralis") skm_pathway_sets else wbc_pathway_sets) |>
    (function(pset) lapply(pset, function(gs) intersect(gs, rownames(cobj$Expr))))() |>
    (function(valid_sets) Filter(function(v) length(v) >= 2, valid_sets))() |>
    (function(vsets) local(
      expr = sapply(names(vsets), function(pw) local(
        expr = t(scale(t(cobj$Expr[vsets[[pw]], , drop = FALSE]))) |>
          (function(zm) colMeans(zm, na.rm = TRUE))()
      )) |>
        t() |>
        (function(smat) local(
          expr = list(
            long_df = as.data.frame(smat) |>
              tibble::rownames_to_column("Pathway_Score") |>
              pivot_longer(cols = -Pathway_Score, names_to = "Sample_ID", values_to = "Score") |>
              inner_join(cobj$Sample_Meta, by = "Sample_ID"),
            diff_df = bind_rows(lapply(split(cobj$Pairs, cobj$Pairs$Contrast), function(cdef) bind_rows(lapply(rownames(smat), function(pw) tibble(
              GSE_ID        = cobj$GSE_ID,
              Tissue        = cobj$Tissue,
              Contrast      = cdef$Contrast[1],
              Pathway_Score = pw,
              Subject_ID    = cdef$Subject_ID,
              Delta_Z       = as.numeric(smat[pw, cdef$Post_Sample]) - as.numeric(smat[pw, cdef$Pre_Sample])
            )))))
          )
        ))()
    ))()
)

meanz_runs     <- lapply(cohort_bundle, run_meanz_on_cohort)
meanz_long_all <- bind_rows(lapply(meanz_runs, `[[`, "long_df"))
meanz_diff_all <- bind_rows(lapply(meanz_runs, `[[`, "diff_df"))

fwrite(meanz_long_all, "01_clean_data/gsva_sample_scores_long.csv")

pool_meanz_exact <- function(ddf) local(
  expr = list(
    k      = n_distinct(ddf$GSE_ID),
    n      = nrow(ddf),
    df_t   = pmax(1L, nrow(ddf) - n_distinct(ddf$GSE_ID)),
    # Cohort-stratified paired differences (equivalent to cohort fixed effect on paired Delta_Z)
    fit_lm = if (n_distinct(ddf$GSE_ID) == 1L) lm(Delta_Z ~ 1, data = ddf) else lm(Delta_Z ~ 0 + GSE_ID, data = ddf)
  ) |>
    (function(st) local(
      expr = if (st$k == 1L) list(
        b  = mean(ddf$Delta_Z, na.rm = TRUE),
        se = sd(ddf$Delta_Z, na.rm = TRUE) / sqrt(st$n),
        i2 = 0.0
      ) else local(
        expr = ddf |>
          group_by(GSE_ID) |>
          summarise(m = mean(Delta_Z, na.rm = TRUE), v = var(Delta_Z, na.rm = TRUE) / n(), .groups = "drop") |>
          (function(cs) local(
            expr = list(w = 1 / pmax(1e-9, cs$v)) |>
              (function(ww) list(
                b  = sum(ww$w * cs$m) / sum(ww$w),
                Q  = sum(ww$w * (cs$m - sum(ww$w * cs$m) / sum(ww$w))^2)
              ))() |>
              (function(r) list(
                b  = r$b,
                se = sqrt(max(1, r$Q / (nrow(cs) - 1)) / sum(1 / pmax(1e-9, cs$v))),
                i2 = max(0, 100 * (r$Q - (nrow(cs) - 1)) / pmax(1e-9, r$Q))
              ))()
          ))()
      )
    ) |>
      (function(est) local(
        expr = qt(0.975, df = st$df_t) |>
          (function(tc) tibble(
            Tissue          = ddf$Tissue[1],
            Pathway_Score   = ddf$Pathway_Score[1],
            Contrast        = ddf$Contrast[1],
            K_Cohorts       = as.integer(st$k),
            Inference_Model = ifelse(st$k == 1L, "MeanZ_Exact_Paired_t", "MeanZ_FiniteSample_t_K2"),
            N_Subjects      = as.integer(st$n),
            Beta_Score      = as.numeric(est$b),
            SE              = as.numeric(est$se),
            CI95_Low        = as.numeric(est$b - tc * est$se),
            CI95_High       = as.numeric(est$b + tc * est$se),
            P_Value         = as.numeric(2 * pt(-abs(est$b / pmax(1e-9, est$se)), df = st$df_t)),
            I2_Pct          = as.numeric(est$i2)
          ))()
      ))())()
)

meanz_stats <- bind_rows(lapply(split(meanz_diff_all, paste(meanz_diff_all$Tissue, meanz_diff_all$Pathway_Score, meanz_diff_all$Contrast, sep = "||")), pool_meanz_exact)) |>
  group_by(Tissue) |>
  mutate(FDR_q = p.adjust(P_Value, method = "BH")) |>
  ungroup() |>
  arrange(Tissue, Contrast, P_Value)

fwrite(meanz_stats, "02_results_tables/Module_MeanZ_Paired_Stats.csv")
fwrite(meanz_stats, "02_results_tables/GSVA_Paired_Scores_Stats.csv")

# ==============================================================================
# 4. WITHIN-COHORT Z-STANDARDIZED, PLATFORM-STRATIFIED & MYH7/MYH2 FIBRE-RATIO
#    ADJUSTED rmcorr (11 EXPRESSED SKELETAL MUSCLE GENES)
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

# Fibre-proportion sensitivity: adjust within-subject SLC6A6 & partner gene residuals for log2(MYH7/MYH2) biopsy sampling fluctuation!
fibre_ratio_df <- bind_rows(lapply(c("GSE107934", "GSE120862", "GSE117070"), function(gid) local(
  expr = cohort_bundle[[gid]]$Expr |>
    (function(em) if (all(c("MYH7", "MYH2") %in% rownames(em))) tibble(
      GSE_ID      = gid,
      Sample_ID   = colnames(em),
      MYH7_Expr   = as.numeric(em["MYH7", ]),
      MYH2_Expr   = as.numeric(em["MYH2", ]),
      Fibre_Ratio = as.numeric(em["MYH7", ]) - as.numeric(em["MYH2", ])
    ) else tibble())()
)))

fibre_sens_tbl <- ae_skm_long |>
  mutate(Unique_Subj = paste0(GSE_ID, "__", Subject_ID)) |>
  group_by(GSE_ID, Unique_Subj, Sample_ID, Gene) |>
  summarise(Log2_Expr = mean(Log2_Expr, na.rm = TRUE), .groups = "drop") |>
  group_by(GSE_ID, Gene) |>
  mutate(Val_Z = as.numeric(scale(Log2_Expr))) |>
  ungroup() |>
  select(GSE_ID, Unique_Subj, Sample_ID, Gene, Val_Z) |>
  pivot_wider(names_from = Gene, values_from = Val_Z) |>
  inner_join(fibre_ratio_df, by = c("GSE_ID", "Sample_ID")) |>
  group_by(GSE_ID) |>
  mutate(Fibre_Z = as.numeric(scale(Fibre_Ratio))) |>
  ungroup() |>
  group_by(Unique_Subj) |>
  filter(n() >= 2) |>
  ungroup() |>
  (function(fdf) bind_rows(lapply(setdiff(expressed_skm_genes, "SLC6A6"), function(g2) local(
    expr = fdf |>
      select(Unique_Subj, x = SLC6A6, y = all_of(g2), fr = Fibre_Z) |>
      drop_na() |>
      (function(d2) local(
        expr = list(
          rx = residuals(lm(x ~ factor(Unique_Subj) + fr, data = d2)),
          ry = residuals(lm(y ~ factor(Unique_Subj) + fr, data = d2)),
          df_p = nrow(d2) - n_distinct(d2$Unique_Subj) - 2L,
          r_unadj = cor_primary_zstd$r_rm[cor_primary_zstd$Gene1 == "SLC6A6" & cor_primary_zstd$Gene2 == g2][1],
          q_unadj = cor_primary_zstd$FDR_q[cor_primary_zstd$Gene1 == "SLC6A6" & cor_primary_zstd$Gene2 == g2][1]
        ) |>
          (function(st) local(
            expr = cor(st$rx, st$ry) |>
              (function(rp) tibble(
                Gene1            = "SLC6A6",
                Gene2            = g2,
                r_rm_Unadjusted  = as.numeric(st$r_unadj),
                q_Unadjusted     = as.numeric(st$q_unadj),
                r_rm_FibreAdj    = as.numeric(rp),
                df_Partial       = as.integer(st$df_p),
                P_FibreAdj       = as.numeric(2 * pt(-abs(rp * sqrt(st$df_p / pmax(1e-9, 1 - rp^2))), df = st$df_p))
              ))()
          ))()
      ))()
  ))))() |>
  mutate(FDR_q_FibreAdj = p.adjust(P_FibreAdj, method = "BH")) |>
  arrange(P_FibreAdj)

fwrite(fibre_sens_tbl, "02_results_tables/SLC6A6_Coexpression_FibreRatio_Sensitivity.csv")

# ==============================================================================
# 5. TRANSCRIPTOME-WIDE LIMMA-VOOM META-Z VOLCANO + DUAL-DATABASE GSEA
# ==============================================================================
ac_full_tts <- Filter(
  function(df) nrow(df) > 1000 && df$Tissue[1] == "Vastus_Lateralis" && df$Contrast[1] == "Acute_Aerobic_4h_vs_PRE",
  lapply(all_contrast_runs, `[[`, "full_tt")
)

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

gsea_targeted <- gsea_combined |>
  filter(grepl("(?i)(osmo|water|fluid|ion transmembrane|sodium|potassium|chloride|calcium|sarcoplasmic|muscle contraction|vascular|angiogenesis|cytokine|extracellular matrix)", Description, perl = TRUE)) |>
  arrange(p.adjust) |>
  slice_head(n = 60)
fwrite(gsea_targeted, "02_results_tables/GSEA_Osmotic_Ion_Ca2_TargetedAudit.csv")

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
message("[03_lmm_gsva_network v6] Completed edgeR+limma-voom paired analysis, finite-sample t Hedges' g_z synthesis, Mean-Z module scoring, MYH7/MYH2 fibre-ratio adjusted rmcorr, and dual-database GSEA.")
