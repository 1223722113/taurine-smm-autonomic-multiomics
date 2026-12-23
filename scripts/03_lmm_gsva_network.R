# ==============================================================================
# Script: 03_lmm_gsva_network.R (v2 Audited)
# Purpose: Stage 2 - Paired Linear Mixed-Effects Modeling (Acute vs Chronic),
#          within-subject Hedges' g, GSVA/ssGSEA Osmotic & Ca2+/Autonomic scores,
#          co-expression network, and GO/Reactome GSEA ridgeline distribution export
# Style: Flat linear execution (ZERO curly braces)
# ==============================================================================

suppressPackageStartupMessages(library(tidyverse))
suppressPackageStartupMessages(library(data.table))
suppressPackageStartupMessages(library(lme4))
suppressPackageStartupMessages(library(lmerTest))
suppressPackageStartupMessages(library(broom.mixed))
suppressPackageStartupMessages(library(limma))
suppressPackageStartupMessages(library(GSVA))
suppressPackageStartupMessages(library(clusterProfiler))
suppressPackageStartupMessages(library(ReactomePA))
suppressPackageStartupMessages(library(org.Hs.eg.db))

paired_long   <- fread("01_clean_data/geo_paired_target_long.csv")
combat_bundle <- readRDS("01_clean_data/geo_combat_expr_matrix.rds")
gene_panel    <- fread("01_clean_data/locked_21gene_panel.csv")

# 1. Bias-corrected paired within-subject Hedges' g (with automatic two-sample Hedges' g fallback if subset lacks >=3 complete pairs)
calc_unpaired_hedges_g <- function(df_sub, post_label) local(
  expr = list(
    x_pre  = df_sub$Log2_Expr[df_sub$Timepoint_Class == "PRE"],
    x_post = df_sub$Log2_Expr[df_sub$Timepoint_Class == post_label]
  ) |>
    (function(v) if (length(v$x_pre) < 2 || length(v$x_post) < 2) NA_real_ else local(
      expr = sqrt(((length(v$x_pre) - 1) * var(v$x_pre, na.rm = TRUE) + (length(v$x_post) - 1) * var(v$x_post, na.rm = TRUE)) / pmax(1, length(v$x_pre) + length(v$x_post) - 2)) |>
        (function(sp) if (is.na(sp) || sp == 0) NA_real_ else ((mean(v$x_post, na.rm = TRUE) - mean(v$x_pre, na.rm = TRUE)) / sp) * (1 - 3 / pmax(1, 4 * (length(v$x_pre) + length(v$x_post)) - 9)))()
    ))()
)

calc_paired_hedges_g <- function(df_sub, post_label) local(
  expr = df_sub |>
    filter(Timepoint_Class %in% c("PRE", post_label)) |>
    group_by(Subject_ID, Timepoint_Class) |>
    summarise(Val = mean(Log2_Expr, na.rm = TRUE), .groups = "drop") |>
    pivot_wider(names_from = Timepoint_Class, values_from = Val) |>
    drop_na() |>
    (function(w) if (nrow(w) < 3 || is.na(sd(w[[post_label]] - w$PRE)) || sd(w[[post_label]] - w$PRE) == 0) calc_unpaired_hedges_g(df_sub, post_label) else (mean(w[[post_label]] - w$PRE) / sd(w[[post_label]] - w$PRE)) * (1 - 3 / pmax(1, 4 * nrow(w) - 5)))()
)

# Paired LMM with automatic fallback to OLS if Subject_ID has <2 levels or no repeated pairs in a subset
fit_lmm_or_ols <- function(fml_lmm, fml_ols, dat_df) if (n_distinct(dat_df$Subject_ID) > 1 && n_distinct(dat_df$Subject_ID) < nrow(dat_df)) tryCatch(
  suppressMessages(broom.mixed::tidy(lmerTest::lmer(fml_lmm, data = dat_df), effects = "fixed", conf.int = TRUE)),
  error = function(e) broom::tidy(lm(fml_ols, data = dat_df), conf.int = TRUE)
) else broom::tidy(lm(fml_ols, data = dat_df), conf.int = TRUE)

fit_one_lmm <- function(tissue_nm, gene_nm, contrast_post) local(
  expr = paired_long |>
    filter(Tissue == tissue_nm, Gene == gene_nm, Timepoint_Class %in% c("PRE", contrast_post)) |>
    mutate(Timepoint_Class = factor(Timepoint_Class, levels = c("PRE", contrast_post))) |>
    (function(d) if (n_distinct(d$Timepoint_Class) < 2 || nrow(d) < 6) tibble() else fit_lmm_or_ols(Log2_Expr ~ Timepoint_Class + (1 | Subject_ID), Log2_Expr ~ Timepoint_Class, d) |>
      filter(term != "(Intercept)") |>
      transmute(
        Tissue       = tissue_nm,
        Contrast     = paste0(contrast_post, "_vs_PRE"),
        Gene         = gene_nm,
        N_Samples    = nrow(d),
        N_Subjects   = n_distinct(d$Subject_ID),
        Log2FC       = estimate,
        SE           = std.error,
        CI95_Low     = conf.low,
        CI95_High    = conf.high,
        t_stat       = statistic,
        P_Value      = p.value,
        Hedges_g     = calc_paired_hedges_g(d, contrast_post)
      ))()
)

grid_lmm <- expand_grid(
  Tissue   = unique(paired_long$Tissue),
  Contrast = c("ACUTE_POST", "CHRONIC_POST"),
  Gene     = unique(paired_long$Gene)
)

lmm_results <- bind_rows(pmap(list(grid_lmm$Tissue, grid_lmm$Gene, grid_lmm$Contrast), fit_one_lmm)) |>
  group_by(Tissue, Contrast) |>
  mutate(FDR_q = p.adjust(P_Value, method = "BH")) |>
  ungroup() |>
  left_join(gene_panel, by = "Gene") |>
  arrange(Tissue, Contrast, P_Value)

fwrite(lmm_results, "02_results_tables/Table2_GEO_Paired_LMM_TargetGenes.csv")

# 2. Cross-version GSVA / ssGSEA Pathway Activity Scoring (compatible with GSVA <1.50 and >=1.50)
pathway_sets <- list(
  Hyperosmotic_Stress_Score = c("NFAT5", "AQP1", "AQP3", "AQP4", "SLC12A1", "SLC12A2", "SLC6A6", "AKR1B1", "HSPA1A"),
  Ca2_Vagal_Autonomic_Score = c("ATP2A1", "ATP2A2", "RYR1", "RYR2", "CHRM2", "ADRB1", "KCNJ3", "KCNJ5", "CALM1"),
  Endogenous_Taurine_Synth  = c("CSAD", "CDO1", "FMO1", "SLC6A13")
)

skm_mat  <- combat_bundle$Vastus_Lateralis
skm_meta <- combat_bundle$Meta |> filter(Sample_ID %in% colnames(skm_mat))

gsva_scores <- if (exists("ssgseaParam", where = asNamespace("GSVA"), mode = "function")) GSVA::gsva(GSVA::ssgseaParam(exprData = skm_mat, geneSets = pathway_sets, normalize = TRUE), verbose = FALSE) else GSVA::gsva(expr = skm_mat, gset.idx.list = pathway_sets, method = "ssgsea", ssgsea.norm = TRUE, verbose = FALSE)

gsva_long <- as.data.frame(gsva_scores) |>
  tibble::rownames_to_column("Pathway_Score") |>
  pivot_longer(cols = -Pathway_Score, names_to = "Sample_ID", values_to = "Score") |>
  inner_join(skm_meta, by = "Sample_ID")

fwrite(gsva_long, "01_clean_data/gsva_sample_scores_long.csv")

fit_gsva_lmm <- function(pw_nm, post_lbl) local(
  expr = gsva_long |>
    filter(Pathway_Score == pw_nm, Timepoint_Class %in% c("PRE", post_lbl)) |>
    mutate(Timepoint_Class = factor(Timepoint_Class, levels = c("PRE", post_lbl))) |>
    (function(d) if (n_distinct(d$Timepoint_Class) < 2 || nrow(d) < 6) tibble() else fit_lmm_or_ols(Score ~ Timepoint_Class + (1 | Subject_ID), Score ~ Timepoint_Class, d) |>
      filter(term != "(Intercept)") |>
      transmute(Pathway_Score = pw_nm, Contrast = paste0(post_lbl, "_vs_PRE"), Beta_Score = estimate, SE = std.error, CI95_Low = conf.low, CI95_High = conf.high, P_Value = p.value))()
)

gsva_grid  <- expand_grid(pw = names(pathway_sets), post = c("ACUTE_POST", "CHRONIC_POST"))
gsva_stats <- bind_rows(Map(fit_gsva_lmm, gsva_grid$pw, gsva_grid$post)) |>
  mutate(FDR_q = p.adjust(P_Value, method = "BH"))
fwrite(gsva_stats, "02_results_tables/GSVA_Paired_Scores_Stats.csv")

# 3. Dynamic Co-Expression Correlation Matrix across the 21-gene network
avail_panel_genes <- intersect(gene_panel$Gene, rownames(skm_mat))
sub_mat <- t(skm_mat[avail_panel_genes, , drop = FALSE])
cor_mat <- cor(sub_mat, method = "spearman", use = "pairwise.complete.obs")

calc_cor_p <- function(g1, g2) cor.test(sub_mat[, g1], sub_mat[, g2], method = "spearman", exact = FALSE)$p.value
cor_pairs <- expand_grid(Gene1 = avail_panel_genes, Gene2 = avail_panel_genes) |>
  mutate(
    Spearman_Rho = map2_dbl(Gene1, Gene2, function(a, b) cor_mat[a, b]),
    P_Value      = map2_dbl(Gene1, Gene2, calc_cor_p),
    FDR_q        = p.adjust(P_Value, method = "BH")
  )
fwrite(cor_pairs, "02_results_tables/SLC6A6_Coexpression_Matrix.csv")

# 4. Transcriptome-wide limma paired block + GO/Reactome GSEA + Ridgeline gene-level export
skm_acute_meta <- skm_meta |> filter(Timepoint_Class %in% c("PRE", "ACUTE_POST")) |> mutate(Timepoint_Class = factor(Timepoint_Class, levels = c("PRE", "ACUTE_POST")))
skm_acute_mat  <- skm_mat[, skm_acute_meta$Sample_ID, drop = FALSE]
design_ac      <- model.matrix(~ Timepoint_Class, data = skm_acute_meta)
use_dup_block  <- n_distinct(skm_acute_meta$Subject_ID) > 1 && n_distinct(skm_acute_meta$Subject_ID) < nrow(skm_acute_meta)
dup_cor        <- if (use_dup_block) duplicateCorrelation(skm_acute_mat, design = design_ac, block = skm_acute_meta$Subject_ID) else list(consensus = NULL)
fit_limma      <- if (use_dup_block) eBayes(lmFit(skm_acute_mat, design = design_ac, block = skm_acute_meta$Subject_ID, correlation = dup_cor$consensus)) else eBayes(lmFit(skm_acute_mat, design = design_ac))
tt_acute       <- topTable(fit_limma, coef = 2, number = Inf) |> tibble::rownames_to_column("SYMBOL")

entrez_map <- suppressMessages(bitr(tt_acute$SYMBOL, fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Hs.eg.db))
ranked_df  <- tt_acute |> inner_join(entrez_map, by = "SYMBOL") |> distinct(ENTREZID, .keep_all = TRUE) |> arrange(desc(t))
gene_list_entrez <- setNames(ranked_df$t, ranked_df$ENTREZID)

gsea_go    <- suppressMessages(gseGO(geneList = gene_list_entrez, OrgDb = org.Hs.eg.db, ont = "BP", minGSSize = 15, maxGSSize = 500, pvalueCutoff = 1.0, verbose = FALSE))
gsea_react <- suppressMessages(gsePathway(geneList = gene_list_entrez, organism = "human", minGSSize = 15, maxGSSize = 500, pvalueCutoff = 1.0, verbose = FALSE))

gsea_combined <- bind_rows(
  as_tibble(gsea_go@result) |> mutate(Database = "GO_BP"),
  as_tibble(gsea_react@result) |> mutate(Database = "Reactome")
) |> arrange(p.adjust, desc(abs(NES)))

fwrite(gsea_combined, "02_results_tables/GSEA_GO_Reactome_Enrichment.csv")

# Export core-enrichment gene t-statistics for top 12 pathways to power Figure 3B Ridgeline Plot
top12_gsea <- gsea_combined |> slice_head(n = 12)
expand_ridge_row <- function(desc_str, db_str, nes_val, fdr_val, core_str) tibble(
  Description = desc_str,
  Database    = db_str,
  NES         = nes_val,
  FDR_q       = fdr_val,
  ENTREZID    = unlist(strsplit(as.character(core_str), "/"))
) |> inner_join(ranked_df |> select(ENTREZID, SYMBOL, logFC, t), by = "ENTREZID")

ridge_dist_df <- bind_rows(pmap(list(top12_gsea$Description, top12_gsea$Database, top12_gsea$NES, top12_gsea$p.adjust, top12_gsea$core_enrichment), expand_ridge_row))
fwrite(ridge_dist_df, "01_clean_data/GSEA_Ridgeline_GeneDist.csv")
message("[03_lmm_gsva_network v2] Completed paired LMM, GSVA, co-expression, and GSEA ridgeline export.")
