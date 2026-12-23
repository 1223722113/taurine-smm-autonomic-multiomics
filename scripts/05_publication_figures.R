# ==============================================================================
# Script: 05_publication_figures.R (v2 Audited)
# Purpose: Stage 4 - Publication-grade vector PDF + 600 DPI PNG/TIFF Figures 1-5
#          NPG & Viridis colorblind-safe academic palettes, clean sans typography
# Style: Flat linear execution (ZERO curly braces)
# ==============================================================================

suppressPackageStartupMessages(library(tidyverse))
suppressPackageStartupMessages(library(data.table))
suppressPackageStartupMessages(library(patchwork))
suppressPackageStartupMessages(library(viridis))
suppressPackageStartupMessages(library(ggridges))
suppressPackageStartupMessages(library(ggrepel))

theme_pub <- theme_classic(base_size = 11, base_family = "sans") +
  theme(
    plot.title       = element_text(face = "bold", size = 11.5, hjust = 0),
    plot.subtitle    = element_text(size = 9.5, color = "#4A4A4A"),
    axis.title       = element_text(face = "bold", size = 10.5),
    axis.text        = element_text(color = "black", size = 9.5),
    strip.background = element_rect(fill = "#F2F4F7", color = NA),
    strip.text       = element_text(face = "bold", size = 9.5),
    legend.position  = "bottom",
    legend.title     = element_text(face = "bold", size = 9.5)
  )

save_pub_fig <- function(plot_obj, filename_stem, w, h) invisible(list(
  ggsave(file.path("03_figures", paste0(filename_stem, ".pdf")),  plot = plot_obj, width = w, height = h, device = "pdf"),
  ggsave(file.path("03_figures", paste0(filename_stem, ".png")),  plot = plot_obj, width = w, height = h, dpi = 600),
  ggsave(file.path("03_figures", paste0(filename_stem, ".tiff")), plot = plot_obj, width = w, height = h, dpi = 600, compression = "lzw")
))

# ==============================================================================
# FIGURE 1: Multi-Omic Architecture + GTEx/HPA Cross-Tissue & scRNA-seq Atlas
# ==============================================================================
gtex_long  <- fread("01_clean_data/gtex_target_panel_tpm.csv")
hpa_long   <- fread("01_clean_data/hpa_target_panel_ntpm.csv")
scrna_file <- "01_clean_data/scrna_celltype_dotplot_data.csv"

tier_labels <- c(
  "Tier 1: Spatial & Single-Cell Atlas\n(GTEx v8 / HPA / Multi-Organ scRNA)",
  "Tier 2: Human Exercise Dynamics\n(Paired GEO ComBat, LMM & ssGSEA)",
  "Tier 3: Human Genetic Causality\n(Non-UKB 2SMR, MVMR & cis-Coloc)"
)

p1_banner <- tibble(Step = factor(tier_labels, levels = tier_labels), x = c(1, 2, 3), y = c(1, 1, 1)) |>
  ggplot(aes(x = x, y = y, fill = Step)) +
  geom_tile(width = 0.88, height = 0.68, color = "#1D2939", linewidth = 0.5, alpha = 0.94) +
  geom_text(aes(label = Step), color = "white", fontface = "bold", size = 3.4, lineheight = 1.15) +
  scale_fill_manual(values = c("#3C5488", "#00A087", "#E64B35")) +
  coord_cartesian(xlim = c(0.4, 3.6), ylim = c(0.55, 1.45)) +
  labs(title = "A   Three-Tier Integrative Multi-Omics & Human Genetic Causality Architecture") +
  theme_void(base_family = "sans") +
  theme(plot.title = element_text(face = "bold", size = 12), legend.position = "none")

gtex_long_plot <- gtex_long |>
  mutate(
    Module_Short = case_when(
      Module == "Taurine_Transport_Synthesis" ~ "Taurine\nTransport",
      Module == "Osmosensing_Water_Ion_Transport" ~ "Osmosensing\n& Aquaporins",
      TRUE ~ "SR Ca2+ &\nAutonomic"
    )
  )

p1_gtex <- ggplot(gtex_long_plot, aes(x = Tissue, y = fct_rev(factor(Gene, levels = unique(Gene))), fill = Log2_TPM)) +
  geom_tile(color = "white", linewidth = 0.35) +
  scale_fill_viridis_c(
    option = "mako",
    direction = -1,
    name = "GTEx log2(TPM+1)",
    guide = guide_colorbar(barwidth = unit(4.6, "cm"), barheight = unit(0.38, "cm"), title.position = "top", title.hjust = 0.5)
  ) +
  facet_grid(Module_Short ~ ., scales = "free_y", space = "free_y") +
  labs(title = "B   GTEx v8 Cross-Tissue Baseline Abundance", x = NULL, y = NULL) +
  theme_pub +
  theme(axis.text.x = element_text(angle = 32, hjust = 1), strip.text.y = element_text(size = 8.2, lineheight = 0.95))

p1_right <- if (file.exists(scrna_file) && file.info(scrna_file)$size > 50) fread(scrna_file) |>
  ggplot(aes(x = paste0(Organ, ":C", Cell_Cluster), y = fct_rev(factor(Gene)), size = pct.exp, color = avg.exp.scaled)) +
  geom_point() +
  scale_color_viridis_c(
    option = "rocket",
    direction = -1,
    name = "Scaled Expr",
    guide = guide_colorbar(barwidth = unit(4.6, "cm"), barheight = unit(0.38, "cm"), title.position = "top", title.hjust = 0.5)
  ) +
  scale_size_continuous(range = c(1.0, 5.5), name = "% Expressing") +
  labs(title = "C   Multi-Organ scRNA-seq Cell-Cluster Specificity", x = NULL, y = NULL) +
  theme_pub +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 8)) else ggplot(hpa_long, aes(x = Tissue, y = fct_rev(factor(Gene)), size = Log2_nTPM, color = Log2_nTPM)) +
  geom_point() +
  scale_color_viridis_c(
    option = "rocket",
    direction = -1,
    name = "HPA log2(nTPM+1)",
    guide = guide_colorbar(barwidth = unit(4.8, "cm"), barheight = unit(0.38, "cm"), title.position = "top", title.hjust = 0.5)
  ) +
  scale_size_continuous(range = c(1.8, 6.5), guide = "none") +
  labs(title = "C   HPA Consensus Organ Cross-Validation Dot-Plot", x = NULL, y = NULL) +
  theme_pub +
  theme(axis.text.x = element_text(angle = 32, hjust = 1))

fig1 <- p1_banner / (p1_gtex | p1_right) + plot_layout(heights = c(0.17, 0.83))
save_pub_fig(fig1, "Figure1_CrossTissue_scRNA_Atlas", 14.0, 10.8)

# ==============================================================================
# FIGURE 2: Paired Human Exercise Dynamics (SLC6A6 & NFAT5 Score + LMM Forest)
# ==============================================================================
paired_long <- fread("01_clean_data/geo_paired_target_long.csv")
gsva_long   <- fread("01_clean_data/gsva_sample_scores_long.csv")
lmm_tbl     <- fread("02_results_tables/Table2_GEO_Paired_LMM_TargetGenes.csv")

tp_labels <- c(
  "PRE" = "Pre\n(Base)",
  "ACUTE_POST" = "Acute\n(0-4 h)",
  "CHRONIC_POST" = "Chronic\n(>=4 wk)"
)

tissue_labels <- c(
  "Vastus_Lateralis" = "Vastus Lateralis",
  "Whole_Blood" = "Whole Blood"
)

p2_slc6a6 <- paired_long |>
  filter(Gene == "SLC6A6") |>
  mutate(Timepoint_Class = factor(Timepoint_Class, levels = c("PRE", "ACUTE_POST", "CHRONIC_POST"))) |>
  ggplot(aes(x = Timepoint_Class, y = Log2_Expr, fill = Timepoint_Class)) +
  geom_boxplot(width = 0.45, outlier.shape = NA, alpha = 0.78) +
  geom_line(aes(group = Subject_ID), color = "#667085", alpha = 0.35, linewidth = 0.4) +
  geom_point(size = 1.6, alpha = 0.75, color = "#1D2939") +
  facet_wrap(~ Tissue, scales = "free", labeller = as_labeller(tissue_labels)) +
  scale_x_discrete(labels = tp_labels) +
  scale_fill_manual(values = c("PRE" = "#3C5488", "ACUTE_POST" = "#E64B35", "CHRONIC_POST" = "#00A087")) +
  labs(title = "A   Paired Human SLC6A6 Expression Across Exercise", x = NULL, y = "Batch-Harmonized log2 Expression") +
  theme_pub + theme(legend.position = "none", axis.text.x = element_text(size = 8.8, lineheight = 0.95))

p2_osm <- gsva_long |>
  filter(Pathway_Score == "Hyperosmotic_Stress_Score") |>
  mutate(Timepoint_Class = factor(Timepoint_Class, levels = c("PRE", "ACUTE_POST", "CHRONIC_POST"))) |>
  ggplot(aes(x = Timepoint_Class, y = Score, fill = Timepoint_Class)) +
  geom_violin(trim = FALSE, alpha = 0.45, color = NA) +
  geom_boxplot(width = 0.25, outlier.shape = NA, alpha = 0.85) +
  geom_line(aes(group = Subject_ID), color = "#667085", alpha = 0.35, linewidth = 0.4) +
  scale_x_discrete(labels = tp_labels) +
  scale_fill_manual(values = c("PRE" = "#3C5488", "ACUTE_POST" = "#E64B35", "CHRONIC_POST" = "#00A087")) +
  labs(title = "B   Vastus Lateralis NFAT5 Hyperosmotic Stress Score", x = NULL, y = "ssGSEA Normalized Activity Score") +
  theme_pub + theme(legend.position = "none", axis.text.x = element_text(size = 9.0, lineheight = 0.95))

p2_forest <- lmm_tbl |>
  filter(Tissue == "Vastus_Lateralis", Gene %in% c("SLC6A6", "NFAT5", "AQP1", "AQP3", "AQP4", "ATP2A1", "ATP2A2", "RYR1", "CSAD")) |>
  ggplot(aes(x = Log2FC, y = fct_reorder(Gene, Log2FC), color = Contrast)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey45") +
  geom_errorbarh(aes(xmin = CI95_Low, xmax = CI95_High), height = 0.22, position = position_dodge(width = 0.55), linewidth = 0.75) +
  geom_point(size = 2.6, position = position_dodge(width = 0.55)) +
  scale_color_manual(
    values = c("ACUTE_POST_vs_PRE" = "#E64B35", "CHRONIC_POST_vs_PRE" = "#00A087"),
    labels = c("ACUTE_POST_vs_PRE" = "Acute (0-4 h vs. Pre)", "CHRONIC_POST_vs_PRE" = "Chronic (>=4 wk vs. Pre)"),
    name = "Exercise Contrast"
  ) +
  labs(title = "C   Paired LMM Effect Sizes (log2FC & 95% CI) in Vastus Lateralis", x = "Paired LMM log2 Fold-Change (95% CI)", y = NULL) +
  theme_pub

fig2 <- (p2_slc6a6 | p2_osm) / p2_forest + plot_layout(heights = c(0.48, 0.52), widths = c(1.25, 0.85))
save_pub_fig(fig2, "Figure2_GEO_Paired_Exercise_Dynamics", 13.8, 10.0)

# ==============================================================================
# FIGURE 3: Co-Expression Correlation Heatmap & Genuine GSEA/Reactome Ridgeline
# ==============================================================================
cor_pairs <- fread("02_results_tables/SLC6A6_Coexpression_Matrix.csv")
ridge_df  <- fread("01_clean_data/GSEA_Ridgeline_GeneDist.csv")

p3_heat <- ggplot(cor_pairs, aes(x = Gene1, y = Gene2, fill = Spearman_Rho)) +
  geom_tile(color = "white", linewidth = 0.25) +
  scale_fill_gradient2(low = "#3C5488", mid = "white", high = "#E64B35", midpoint = 0, limits = c(-1, 1), name = "Spearman rho") +
  labs(title = "A   Dynamic Co-Expression Network (SLC6A6 - Osmoregulation - SR Ca2+ - Vagal)", x = NULL, y = NULL) +
  theme_pub +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

p3_ridge <- ridge_df |>
  mutate(Short_Desc = str_trunc(Description, 46)) |>
  ggplot(aes(x = t, y = fct_reorder(Short_Desc, NES), fill = NES)) +
  ggridges::geom_density_ridges(alpha = 0.85, scale = 1.15, rel_min_height = 0.01, color = "#1D2939", linewidth = 0.35) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "black", linewidth = 0.5) +
  scale_fill_viridis_c(option = "plasma", name = "GSEA NES") +
  facet_grid(Database ~ ., scales = "free_y", space = "free_y") +
  labs(title = "B   GO & Reactome GSEA Core-Gene Ridgeline Distribution", x = "Paired-Block Moderated t-Statistic", y = NULL) +
  theme_pub

fig3 <- p3_heat | p3_ridge
save_pub_fig(fig3, "Figure3_Coexpression_GSEA_Ridgeline", 14.2, 7.5)

# ==============================================================================
# FIGURE 4: Circulating Taurine Two-Sample MR Forest, Scatter & Locus Coloc Plot
# ==============================================================================
mr_tbl    <- fread("02_results_tables/Table3_Univariable_MR_Main_Sensitivity.csv")
harm_dat  <- fread("01_clean_data/mr_scatter_Harmonised_Pairs.csv")
locus_dat <- fread("01_clean_data/coloc_locus_regional_pvals.csv")

p4_forest <- mr_tbl |>
  filter(Exposure_Key == "Circulating_Taurine", method == "Inverse variance weighted") |>
  ggplot(aes(x = b, y = fct_reorder(outcome, b), color = pval < 0.05)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey45") +
  geom_errorbarh(aes(xmin = CI95_Low, xmax = CI95_High), height = 0.22, linewidth = 0.8) +
  geom_point(size = 3) +
  scale_color_manual(values = c("TRUE" = "#E64B35", "FALSE" = "#3C5488"), labels = c("TRUE" = "P < 0.05", "FALSE" = "P >= 0.05"), name = "IVW Significance") +
  labs(title = "A   Genetically Predicted Circulating Taurine on HRV/HRR & Renal Solutes (IVW)", x = "Causal Estimate Beta (95% CI) per 1-SD Higher Taurine", y = NULL) +
  theme_pub

p4_scatter <- harm_dat |>
  filter(Exposure_Key == "Circulating_Taurine", outcome == "HRV_lnRMSSD") |>
  ggplot(aes(x = beta.exposure, y = beta.outcome)) +
  geom_errorbar(aes(ymin = beta.outcome - se.outcome, ymax = beta.outcome + se.outcome), color = "grey70", width = 0) +
  geom_errorbarh(aes(xmin = beta.exposure - se.exposure, xmax = beta.exposure + se.exposure), color = "grey70", height = 0) +
  geom_point(color = "#3C5488", size = 2.4, alpha = 0.85) +
  geom_smooth(method = "lm", se = TRUE, color = "#E64B35", fill = "#F39B7F", alpha = 0.2) +
  labs(title = "B   SNP-Exposure vs. SNP-lnRMSSD Scatter Plot", x = "SNP Effect on Circulating Taurine", y = "SNP Effect on Cardiac Vagal HRV (lnRMSSD)") +
  theme_pub

p4_locus <- if (nrow(locus_dat) > 0) ggplot(locus_dat, aes(x = pos / 1e6, y = -log10(P_Outcome), color = -log10(P_Exposure))) +
  geom_point(size = 2.1, alpha = 0.88) +
  scale_color_viridis_c(option = "viridis", name = "Taurine -log10(P)") +
  facet_wrap(~ Locus_Gene + Outcome, scales = "free") +
  labs(title = "C   Regional cis-Locus Association (+/- 100 kb Around SLC6A6 & SLC6A13)", x = "Genomic Position (Mb)", y = "Outcome -log10(P)") +
  theme_pub else ggplot() + annotate("text", x = 0.5, y = 0.5, label = "Regional cis-locus panel populated upon local GWAS summary statistics download") + theme_void()

fig4 <- (p4_forest | p4_scatter) / p4_locus + plot_layout(heights = c(0.48, 0.52))
save_pub_fig(fig4, "Figure4_Taurine_HRV_Solute_MR_Coloc", 13.5, 9.8)

# ==============================================================================
# FIGURE 5: SMM (ALM) Univariable vs Multivariable MR & Integrative Model
# ==============================================================================
mvmr_tbl <- fread("02_results_tables/MVMR_SMM_UrinarySolutes_Results.csv")

alm_uv <- mr_tbl |>
  filter(Exposure_Key == "ALM_SMM", method == "Inverse variance weighted") |>
  transmute(Outcome = outcome, Model = "Univariable IVW (Total ALM Effect)", Beta = b, CI_Low = CI95_Low, CI_High = CI95_High, P = pval)

alm_mv <- mvmr_tbl |>
  filter(Exposure_Key == "ALM_SMM") |>
  transmute(Outcome, Model = "Multivariable MR (Adjusted for BMI & eGFR)", Beta = Beta_MVMR, CI_Low = CI95_Low, CI_High = CI95_High, P = P_Value)

p5_mvmr <- bind_rows(alm_uv, alm_mv) |>
  ggplot(aes(x = Beta, y = Outcome, color = Model)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey45") +
  geom_errorbarh(aes(xmin = CI_Low, xmax = CI_High), height = 0.24, position = position_dodge(width = 0.5), linewidth = 0.85) +
  geom_point(size = 3.2, position = position_dodge(width = 0.5)) +
  scale_color_manual(values = c("Univariable IVW (Total ALM Effect)" = "#3C5488", "Multivariable MR (Adjusted for BMI & eGFR)" = "#E64B35")) +
  labs(title = "A   Causal Effect of Skeletal Muscle Mass (ALM) on Urinary Solute & Electrolyte Load", x = "Causal Beta (95% CI) per 1-SD Higher Appendicular Lean Mass", y = NULL) +
  theme_pub

schema_boxes <- c(
  "1. Skeletal Muscle SLC6A6 Ceiling\nHigh baseline TauT + minimal CSAD/CDO1\n-> Tightly buffered intracellular pool\n-> Diminishing returns of multi-day loading",
  "2. SMM -> Renal Solute Bias\nHigher genetic ALM independently elevates\nurinary creatinine density (MVMR)\n-> Biases resting/recovery USG >= 1.020",
  "3. Osmotic-Autonomic Coupling\nAcute osmotic perturbation & Ca2+ handling\ncouple with cardiac vagal reactivation\n(lnRMSSD / HF / HRR60)"
)

p5_schema <- tibble(Box = factor(schema_boxes, levels = schema_boxes), x = c(1, 2, 3), y = c(1, 1, 1)) |>
  ggplot(aes(x = x, y = y, fill = Box)) +
  geom_tile(width = 0.88, height = 0.72, color = "#1D2939", linewidth = 0.55) +
  geom_text(aes(label = Box), color = "white", fontface = "bold", size = 3.2, lineheight = 1.15) +
  scale_fill_manual(values = c("#3C5488", "#E64B35", "#00A087")) +
  coord_cartesian(xlim = c(0.4, 3.6), ylim = c(0.5, 1.5)) +
  labs(title = "B   Integrative Multi-Omic & Genetic Framework Informing the Two-Phase Rehydration RCT") +
  theme_void(base_family = "sans") +
  theme(plot.title = element_text(face = "bold", size = 12), legend.position = "none")

fig5 <- p5_mvmr / p5_schema + plot_layout(heights = c(0.62, 0.38))
save_pub_fig(fig5, "Figure5_SMM_MVMR_Integrative_Model", 12.6, 8.4)
message("[05_publication_figures v2] Generated all Figures 1-5 in PDF, 600 DPI PNG, and LZW TIFF.")
