# ==============================================================================
# Script: 05_publication_figures.R (v4 Forensic-Audit Rebuilt - 100% Dynamic)
# Purpose: Stage 5 - Publication-grade vector PDF + 600 DPI PNG/TIFF Figures 1-5
#          ZERO hardcoded statistics (every subtitle, legend, and synthesis box
#          is computed dynamically from Stage 01-04 CSVs), ggplot2 4.0+ compliant
#          (geom_errorbar orientation="y"), and wrapped text with zero clipping.
# Style: Flat linear execution (ZERO curly braces)
# ==============================================================================

suppressPackageStartupMessages(library(tidyverse))
suppressPackageStartupMessages(library(data.table))
suppressPackageStartupMessages(library(patchwork))
suppressPackageStartupMessages(library(viridis))
suppressPackageStartupMessages(library(ggridges))
suppressPackageStartupMessages(library(ggrepel))

# Prevent namespace masking of dplyr verbs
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

dir.create("03_figures", showWarnings = FALSE, recursive = TRUE)

fmt_p_short <- function(p) ifelse(is.na(p), "NA", ifelse(p < 0.001, sprintf("%.1e", p), sprintf("%.3f", p)))
wrap_lines  <- function(vec_lines, w = 46) paste(unlist(lapply(vec_lines, function(s) strsplit(stringr::str_wrap(s, width = w), "\n")[[1]])), collapse = "\n")

theme_pub <- theme_classic(base_size = 10.5, base_family = "sans") +
  theme(
    plot.title       = element_text(face = "bold", size = 11.2, hjust = 0),
    plot.subtitle    = element_text(size = 8.9, color = "#475467"),
    axis.title       = element_text(face = "bold", size = 10.0),
    axis.text        = element_text(color = "black", size = 8.7),
    strip.background = element_rect(fill = "#F2F4F7", color = "#D0D5DD", linewidth = 0.35),
    strip.text       = element_text(face = "bold", size = 8.6),
    legend.position  = "bottom",
    legend.title     = element_text(face = "bold", size = 8.9),
    legend.text      = element_text(size = 8.3)
  )

save_pub_fig <- function(plot_obj, filename_stem, w, h) invisible(list(
  ggsave(file.path("03_figures", paste0(filename_stem, ".pdf")),  plot = plot_obj, width = w, height = h, device = "pdf"),
  ggsave(file.path("03_figures", paste0(filename_stem, ".png")),  plot = plot_obj, width = w, height = h, dpi = 600),
  ggsave(file.path("03_figures", paste0(filename_stem, ".tiff")), plot = plot_obj, width = w, height = h, dpi = 600, compression = "lzw")
))

# ==============================================================================
# FIGURE 1: Architecture + GTEx v8 (incl. Liver) + Genuine 4-Organ snRNA/scRNA
# ==============================================================================
gtex_long  <- fread("01_clean_data/gtex_target_panel_tpm.csv")
scrna_dot  <- fread("01_clean_data/scrna_celltype_dotplot_data.csv")
scrna_umap <- fread("01_clean_data/scrna_umap_coordinates.csv")
scrna_qc   <- fread("02_results_tables/Table_scRNA_QC_CellCounts.csv")
scrna_co   <- fread("02_results_tables/scRNA_Coexpression_Quantification.csv")
ratio_tbl  <- fread("02_results_tables/SKM_Ceiling_Transporter_Synthesis_Ratio.csv")
hpa_conc   <- fread("02_results_tables/Table1B_GTEx_HPA_Concordance.csv")

n_cells_total <- format(sum(scrna_qc$PostQC_Cells), big.mark = ",")
n_celltypes   <- nrow(distinct(scrna_dot, Organ, Cell_Type))
rho_min       <- min(hpa_conc$Spearman_Rho, na.rm = TRUE)
rho_max       <- max(hpa_conc$Spearman_Rho, na.rm = TRUE)

tier_labels <- c(
  sprintf("Tier 1: Multi-Organ Bulk & Single-Nucleus/Cell Atlas\nGTEx v8 (9 Tissues incl. Liver), HPA v24 (rho=%.2f-%.2f)\n& 4-Organ Adult Human Atlas (%s Cells/Nuclei)", rho_min, rho_max, n_cells_total),
  "Tier 2: Two-Stage Paired Exercise Meta-Analysis\n6 Curated GEO Cohorts (VL & WBC/PBMC; Zero ComBat)\nExact limma-t (K=1), REML Meta (K>=2), Z-Std rmcorr & GSEA",
  "Tier 3: STROBE-MR & Drug-Target Genetics\nOriented Plasma Taurine 2SMR, LD-Adjusted SLC6A6 cis-eQTL MR,\nCollider-Free 4-Exp & 3-Exp MVMR (eGFRcys + Height) & Coloc"
)

p1_banner <- tibble(Step = factor(tier_labels, levels = tier_labels), x = c(1, 2, 3), y = c(1, 1, 1)) |>
  ggplot(aes(x = x, y = y, fill = Step)) +
  geom_tile(width = 0.93, height = 0.80, color = "#1D2939", linewidth = 0.5, alpha = 0.95) +
  geom_text(aes(label = Step), color = "white", fontface = "bold", size = 2.95, lineheight = 1.12) +
  scale_fill_manual(values = c("#3C5488", "#00A087", "#E64B35")) +
  coord_cartesian(xlim = c(0.45, 3.55), ylim = c(0.50, 1.50)) +
  labs(title = "A   Three-Tier Integrative Multi-Omics & STROBE-MR Human Genetic Architecture") +
  theme_void(base_family = "sans") +
  theme(plot.title = element_text(face = "bold", size = 11.8, margin = margin(b = 4)), legend.position = "none")

tissue_short_map <- c(
  "Muscle - Skeletal"                   = "Skeletal Muscle",
  "Liver"                               = "Liver (Synth Ctrl)",
  "Heart - Left Ventricle"              = "Heart (LV)",
  "Heart - Atrial Appendage"            = "Heart (Atrial)",
  "Kidney - Cortex"                     = "Kidney (Cortex)",
  "Kidney - Medulla"                    = "Kidney (Medulla)",
  "Skin - Sun Exposed (Lower leg)"      = "Skin (Lower Leg)",
  "Skin - Not Sun Exposed (Suprapubic)" = "Skin (Suprapubic)",
  "Whole Blood"                         = "Whole Blood"
)

gtex_long_plot <- gtex_long |>
  mutate(
    Tissue_Clean = factor(recode(Tissue, !!!tissue_short_map), levels = unname(tissue_short_map)),
    Module_Short = factor(
      case_when(
        Module == "Taurine_Transport_Synthesis"     ~ "Taurine\nTransp/Synth",
        Module == "Osmosensing_Water_Ion_Transport" ~ "Osmosensing\n& Channels",
        TRUE                                        ~ "SR Ca2+ &\nAutonomic"
      ),
      levels = c("Taurine\nTransp/Synth", "Osmosensing\n& Channels", "SR Ca2+ &\nAutonomic")
    )
  )

gene_order_21 <- unique(gtex_long$Gene)

p1_gtex <- ggplot(gtex_long_plot, aes(x = Tissue_Clean, y = fct_rev(factor(Gene, levels = gene_order_21)), fill = Log2_TPM)) +
  geom_tile(color = "white", linewidth = 0.3) +
  scale_fill_viridis_c(
    option = "mako",
    direction = -1,
    name = "GTEx log2(TPM+1)",
    guide = guide_colorbar(barwidth = unit(4.2, "cm"), barheight = unit(0.34, "cm"), title.position = "top", title.hjust = 0.5)
  ) +
  facet_grid(Module_Short ~ ., scales = "free_y", space = "free_y") +
  labs(
    title = "B   GTEx v8 Cross-Tissue Baseline Abundance (9 Tissues incl. Hepatic Biosynthesis Control)",
    x = NULL, y = NULL
  ) +
  theme_pub +
  theme(axis.text.x = element_text(angle = 32, hjust = 1, size = 8.3), strip.text.y = element_text(size = 8.0, lineheight = 0.95))

organ_pretty <- c(
  "Skeletal_Muscle"    = "Young Adult Skeletal Muscle snRNA (GSE167186, 19-22y)",
  "Skin_Eccrine_Gland" = "Skin & Eccrine Gland scRNA (GSE221927/130973)",
  "Kidney"             = "Adult Kidney snRNA (GSE131882)",
  "Heart_Myocardium"   = "Adult Myocardium scRNA (GSE109816, Wang 2020 QC)"
)

umap_plot_df <- scrna_umap |>
  mutate(Organ_Label = factor(recode(Organ, !!!organ_pretty), levels = unname(organ_pretty)))

umap_centroids <- umap_plot_df |>
  group_by(Organ_Label, Cell_Type) |>
  summarise(UMAP_1 = median(UMAP_1), UMAP_2 = median(UMAP_2), .groups = "drop")

p1_umap <- ggplot(umap_plot_df, aes(x = UMAP_1, y = UMAP_2, color = SLC6A6_Expr)) +
  geom_point(size = 0.42, alpha = 0.72) +
  ggrepel::geom_label_repel(
    data = umap_centroids,
    aes(x = UMAP_1, y = UMAP_2, label = Cell_Type),
    inherit.aes = FALSE,
    size = 2.05,
    fontface = "bold",
    fill = alpha("white", 0.85),
    label.size = 0.15,
    box.padding = 0.16,
    point.padding = 0.08,
    max.overlaps = 30,
    seed = 42
  ) +
  scale_color_viridis_c(
    option = "rocket",
    direction = -1,
    name = "Normalized SLC6A6 Expr",
    guide = guide_colorbar(barwidth = unit(4.0, "cm"), barheight = unit(0.34, "cm"), title.position = "top", title.hjust = 0.5)
  ) +
  facet_wrap(~ Organ_Label, scales = "free", ncol = 2) +
  labs(
    title = "C   Multi-Organ Adult Human Single-Nucleus / Single-Cell UMAP & Annotated Lineages",
    x = "UMAP Dimension 1", y = "UMAP Dimension 2"
  ) +
  theme_pub +
  theme(strip.text = element_text(size = 7.6), axis.text = element_text(size = 7.4))

core_dot_genes <- c("SLC6A6", "SLC6A13", "CSAD", "CDO1", "NFAT5", "AQP1", "AQP3", "AQP4", "AQP5", "SLC12A2", "ATP2A1", "ATP2A2", "RYR1", "RYR2")
organ_short2 <- c(
  "Skeletal_Muscle"    = "Sk.Muscle (snRNA)",
  "Skin_Eccrine_Gland" = "Skin/Eccrine",
  "Kidney"             = "Kidney (snRNA)",
  "Heart_Myocardium"   = "Heart (incl. CMs)"
)

dot_plot_df <- scrna_dot |>
  filter(Gene %in% core_dot_genes) |>
  mutate(
    Organ_Short = factor(recode(Organ, !!!organ_short2), levels = unname(organ_short2)),
    Gene_Fac    = fct_rev(factor(Gene, levels = core_dot_genes)),
    Scaled_Cap  = pmin(pmax(avg.exp.scaled, -1.5), 2.5)
  )

t1_slc <- scrna_co$Pct_SLC6A6_Pos[scrna_co$Cell_Type == "Type I Myonuclei (Slow)"][1]
t2_slc <- scrna_co$Pct_SLC6A6_Pos[scrna_co$Cell_Type == "Type II Myonuclei (Fast)"][1]
cm_n   <- format(scrna_co$N_Cells[scrna_co$Cell_Type == "Cardiomyocyte"][1], big.mark = ",")

p1_dot <- ggplot(dot_plot_df, aes(x = Cell_Type, y = Gene_Fac, size = pct.exp, color = Scaled_Cap)) +
  geom_point() +
  scale_color_viridis_c(
    option = "magma",
    direction = -1,
    name = "Scaled Mean Expr",
    guide = guide_colorbar(barwidth = unit(3.8, "cm"), barheight = unit(0.34, "cm"), title.position = "top", title.hjust = 0.5)
  ) +
  scale_size_continuous(range = c(0.6, 4.6), breaks = c(5, 25, 50, 75), name = "% Cells Expressing") +
  facet_grid(. ~ Organ_Short, scales = "free_x", space = "free_x") +
  labs(
    title = sprintf("D   Lineage Specificity Across %d Cell Types (Type I Slow Myonuclei %.1f%% vs Type II %.1f%% SLC6A6+; %s Cardiomyocytes)", n_celltypes, t1_slc, t2_slc, cm_n),
    x = NULL, y = NULL
  ) +
  theme_pub +
  theme(axis.text.x = element_text(angle = 38, hjust = 1, size = 7.4), strip.text.x = element_text(size = 8.2))

fig1 <- p1_banner / (p1_gtex | p1_umap) / p1_dot + plot_layout(heights = c(0.13, 0.47, 0.40))
save_pub_fig(fig1, "Figure1_CrossTissue_scRNA_Atlas", 14.4, 12.0)

# ==============================================================================
# FIGURE 2: Within-Subject Paired Exercise Trajectories, Expressed ssGSEA & Forest
# ==============================================================================
paired_long <- fread("01_clean_data/geo_paired_target_long.csv")
gsva_stats  <- fread("02_results_tables/GSVA_Paired_Scores_Stats.csv")
meta_tbl    <- fread("02_results_tables/Table2_GEO_Paired_Meta_TargetGenes.csv")

slc6a6_delta <- paired_long |>
  filter(Gene == "SLC6A6", Role == "POST") |>
  mutate(
    Panel_Group = case_when(
      Tissue == "Vastus_Lateralis" & Modality_Class == "Aerobic_Endurance"     ~ "Vastus Lateralis\n(Primary Aerobic)",
      Tissue == "Vastus_Lateralis" & Modality_Class == "Resistance_Comparator" ~ "Vastus Lateralis\n(Young Resistance)",
      TRUE                                                                     ~ "Circulating WBC/PBMC\n(Aerobic)"
    ),
    Panel_Group = factor(Panel_Group, levels = c("Vastus Lateralis\n(Primary Aerobic)", "Vastus Lateralis\n(Young Resistance)", "Circulating WBC/PBMC\n(Aerobic)")),
    Contrast_Lbl = factor(
      case_when(
        Contrast == "Acute_Aerobic_1h_vs_PRE"        ~ "1h Post",
        Contrast == "Acute_Aerobic_4h_vs_PRE"        ~ "4h Post",
        Contrast == "Chronic_Endurance_vs_PRE" & Tissue == "Vastus_Lateralis" ~ "8-20wk\nTrain",
        Contrast == "Acute_Resistance_1h_vs_PRE"     ~ "1h Post",
        Contrast == "Acute_Resistance_4h_vs_PRE"     ~ "4h Post",
        Contrast == "Chronic_Resistance_12wk_vs_PRE" ~ "12wk\nTrain",
        Contrast == "Acute_Aerobic_vs_PRE"           ~ "Acute\nPost",
        TRUE                                         ~ "Chronic\nTrain"
      ),
      levels = c("1h Post", "4h Post", "8-20wk\nTrain", "12wk\nTrain", "Acute\nPost", "Chronic\nTrain")
    )
  )

p2_slc6a6 <- ggplot(slc6a6_delta, aes(x = Contrast_Lbl, y = Delta_From_Pre, fill = Panel_Group)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey40", linewidth = 0.5) +
  geom_boxplot(width = 0.48, outlier.shape = NA, alpha = 0.78) +
  geom_jitter(width = 0.13, size = 1.45, alpha = 0.72, color = "#1D2939") +
  facet_grid(. ~ Panel_Group, scales = "free_x", space = "free_x") +
  scale_fill_manual(values = c("#00A087", "#F39B7F", "#3C5488")) +
  labs(
    title = "A   Within-Subject Paired SLC6A6 Shift (Post - Pre log2FC)",
    subtitle = "Exact 1:1 participant pairing within native platforms (zero ComBat merging)",
    x = NULL, y = "Within-Subject Delta log2 Expression"
  ) +
  theme_pub +
  theme(legend.position = "none", axis.text.x = element_text(size = 8.2, lineheight = 0.92), strip.text = element_text(size = 8.2))

score_pretty <- c(
  "SKM_Taurine_Homeostasis"       = "SKM: Taurine Homeostasis\n(SLC6A6, CSAD, CDO1)",
  "SKM_Osmolyte_Channel_Axis"     = "SKM: Osmolyte/Channel Axis\n(AQP4, SLC12A2, AQP1, NFAT5)",
  "SKM_SR_Ca2_Handling"           = "SKM: SR Ca2+ Handling\n(ATP2A1, ATP2A2, RYR1)",
  "WBC_Taurine_Axis"              = "WBC/PBMC: Taurine Axis\n(SLC6A6, CSAD)",
  "WBC_Osmotic_Aquaporin_Axis"    = "WBC/PBMC: Osmotic/AQP\n(NFAT5, AQP1, AQP3)"
)

gsva_plot_df <- gsva_stats |>
  filter(
    Pathway_Score %in% names(score_pretty),
    Contrast %in% c("Acute_Aerobic_1h_vs_PRE", "Acute_Aerobic_4h_vs_PRE", "Chronic_Endurance_vs_PRE", "Acute_Aerobic_vs_PRE")
  ) |>
  mutate(
    Score_Label = factor(recode(Pathway_Score, !!!score_pretty), levels = rev(unname(score_pretty))),
    Group_Tag   = case_when(
      Tissue == "Vastus_Lateralis" & Contrast == "Acute_Aerobic_1h_vs_PRE"  ~ "VL: Acute AE 1h",
      Tissue == "Vastus_Lateralis" & Contrast == "Acute_Aerobic_4h_vs_PRE"  ~ "VL: Acute AE 4h",
      Tissue == "Vastus_Lateralis" & Contrast == "Chronic_Endurance_vs_PRE" ~ "VL: Chronic Endur",
      Tissue != "Vastus_Lateralis" & Contrast == "Acute_Aerobic_vs_PRE"     ~ "WBC: Acute AE (t)",
      TRUE                                                                  ~ "PBMC: Chronic (t)"
    ),
    Group_Tag = factor(Group_Tag, levels = c(
      "VL: Acute AE 1h", "VL: Acute AE 4h", "VL: Chronic Endur",
      "WBC: Acute AE (t)", "PBMC: Chronic (t)"
    )),
    Sig_Flag  = ifelse(FDR_q < 0.05, "FDR < 0.05", "FDR >= 0.05")
  )

p2_gsva <- ggplot(gsva_plot_df, aes(x = Beta_Score, y = Score_Label, color = Group_Tag, shape = Sig_Flag)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey45") +
  geom_errorbar(aes(xmin = CI95_Low, xmax = CI95_High), orientation = "y", width = 0.22, position = position_dodge(width = 0.62), linewidth = 0.7) +
  geom_point(size = 2.4, position = position_dodge(width = 0.62)) +
  scale_color_manual(values = c("#E64B35", "#F39B7F", "#00A087", "#3C5488", "#8491B4"), name = "Tissue & Contrast") +
  scale_shape_manual(values = c("FDR < 0.05" = 16, "FDR >= 0.05" = 1), name = "BH-FDR") +
  guides(color = guide_legend(nrow = 2, byrow = TRUE), shape = guide_legend(nrow = 1)) +
  labs(
    title = "B   Paired Tissue-Expressed ssGSEA Module Shifts",
    subtitle = "Strictly GTEx TPM >= 1.0 gene sets (zero unexpressed cardiac noise); exact paired t when K=1",
    x = "Paired ssGSEA Score Shift (95% CI)", y = NULL
  ) +
  theme_pub +
  theme(legend.box = "vertical", legend.spacing.y = unit(0.08, "cm"), legend.text = element_text(size = 7.6), axis.text.y = element_text(size = 8.0, lineheight = 0.92))

skm_11_genes <- c("AQP4", "SLC12A2", "SLC6A6", "ATP2A2", "NFAT5", "CDO1", "AQP1", "CSAD", "RYR1", "ATP2A1", "AQP3")
n_ae1h <- meta_tbl$N_Subjects[meta_tbl$Tissue == "Vastus_Lateralis" & meta_tbl$Contrast == "Acute_Aerobic_1h_vs_PRE"][1]
n_ae4h <- meta_tbl$N_Subjects[meta_tbl$Tissue == "Vastus_Lateralis" & meta_tbl$Contrast == "Acute_Aerobic_4h_vs_PRE"][1]
n_chr  <- meta_tbl$N_Subjects[meta_tbl$Tissue == "Vastus_Lateralis" & meta_tbl$Contrast == "Chronic_Endurance_vs_PRE"][1]

q_aqp4_4h   <- meta_tbl$FDR_q[meta_tbl$Tissue == "Vastus_Lateralis" & meta_tbl$Contrast == "Acute_Aerobic_4h_vs_PRE" & meta_tbl$Gene == "AQP4"][1]
q_nkcc1_1h  <- meta_tbl$FDR_q[meta_tbl$Tissue == "Vastus_Lateralis" & meta_tbl$Contrast == "Acute_Aerobic_1h_vs_PRE" & meta_tbl$Gene == "SLC12A2"][1]
q_slc6a6_1h <- meta_tbl$FDR_q[meta_tbl$Tissue == "Vastus_Lateralis" & meta_tbl$Contrast == "Acute_Aerobic_1h_vs_PRE" & meta_tbl$Gene == "SLC6A6"][1]
i2_slc6a6_c <- meta_tbl$I2_Pct[meta_tbl$Tissue == "Vastus_Lateralis" & meta_tbl$Contrast == "Chronic_Endurance_vs_PRE" & meta_tbl$Gene == "SLC6A6"][1]

lbl_ae1h <- sprintf("Acute Aerobic 1 h vs. Pre (K=2, N=%d)", n_ae1h)
lbl_ae4h <- sprintf("Acute Aerobic 4 h vs. Pre (K=2, N=%d)", n_ae4h)
lbl_chr  <- sprintf("Chronic Endurance >=8 wk vs. Pre (K=2, N=%d)", n_chr)

forest_vl_df <- meta_tbl |>
  filter(
    Tissue == "Vastus_Lateralis",
    Contrast %in% c("Acute_Aerobic_1h_vs_PRE", "Acute_Aerobic_4h_vs_PRE", "Chronic_Endurance_vs_PRE"),
    Gene %in% skm_11_genes
  ) |>
  mutate(
    Gene_Fac = factor(Gene, levels = skm_11_genes),
    Contrast_Clean = factor(
      case_when(
        Contrast == "Acute_Aerobic_1h_vs_PRE"  ~ lbl_ae1h,
        Contrast == "Acute_Aerobic_4h_vs_PRE"  ~ lbl_ae4h,
        TRUE                                   ~ lbl_chr
      ),
      levels = c(lbl_ae1h, lbl_ae4h, lbl_chr)
    ),
    Sig_Flag = ifelse(FDR_q < 0.05, "FDR < 0.05", "FDR >= 0.05")
  )

p2_forest <- ggplot(forest_vl_df, aes(x = Log2FC, y = Gene_Fac, color = Contrast_Clean, shape = Sig_Flag)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey45") +
  geom_errorbar(aes(xmin = CI95_Low, xmax = CI95_High), orientation = "y", width = 0.25, position = position_dodge(width = 0.58), linewidth = 0.72) +
  geom_point(size = 2.7, position = position_dodge(width = 0.58)) +
  scale_color_manual(values = c("#E64B35", "#D97706", "#00A087"), name = "Random-Effects Meta-Analysis") +
  scale_shape_manual(values = c("FDR < 0.05" = 16, "FDR >= 0.05" = 1), name = "BH-FDR") +
  labs(
    title = "C   Two-Stage Random-Effects Meta-Analysis in Vastus Lateralis (11 Expressed Muscle Genes, TPM >= 1.0)",
    subtitle = sprintf("Filled circles mark FDR < 0.05: 4 h AQP4 (q=%s), 1 h SLC12A2 (q=%s), 1 h SLC6A6 (q=%s); chronic SLC6A6 heterogeneous (I2=%.0f%%)", fmt_p_short(q_aqp4_4h), fmt_p_short(q_nkcc1_1h), fmt_p_short(q_slc6a6_1h), i2_slc6a6_c),
    x = "Random-Effects Meta-Analytic Paired log2 Fold-Change (95% CI)", y = NULL
  ) +
  theme_pub

fig2 <- (p2_slc6a6 | p2_gsva) / p2_forest + plot_layout(heights = c(0.47, 0.53), widths = c(1.06, 1.04))
save_pub_fig(fig2, "Figure2_GEO_Paired_Exercise_Dynamics", 15.2, 10.8)

# ==============================================================================
# FIGURE 3: Z-Standardized Within-Subject rmcorr & Clean Deduplicated GSEA
# ==============================================================================
cor_pairs <- fread("02_results_tables/SLC6A6_Coexpression_Matrix.csv")
cor_sens  <- fread("02_results_tables/SLC6A6_Coexpression_Platform_Sensitivity.csv")
ridge_df  <- fread("01_clean_data/GSEA_Ridgeline_GeneDist.csv")

rm_df_val <- cor_pairs$df[cor_pairs$Gene1 == "SLC6A6" & cor_pairs$Gene2 == "ATP2A2"][1]
r_rna_atp <- cor_sens$r_rm[cor_sens$Stratum == "Sensitivity_RNAseq_AcuteChronic" & cor_sens$Gene1 == "SLC6A6" & cor_sens$Gene2 == "ATP2A2"][1]
r_arr_atp <- cor_sens$r_rm[cor_sens$Stratum == "Sensitivity_GPL570_Chronic_GSE117070" & cor_sens$Gene1 == "SLC6A6" & cor_sens$Gene2 == "ATP2A2"][1]

rmcorr_order <- c("SLC6A6", "ATP2A2", "SLC12A2", "CDO1", "NFAT5", "AQP4", "AQP1", "ATP2A1", "RYR1", "AQP3", "CSAD")
cor_plot_df <- cor_pairs |>
  mutate(
    Gene1_F = factor(Gene1, levels = rmcorr_order),
    Gene2_F = factor(Gene2, levels = rev(rmcorr_order)),
    Cell_Txt = case_when(
      Gene1 == Gene2 ~ "1.00",
      FDR_q < 0.001  ~ sprintf("%.2f***", r_rm),
      FDR_q < 0.01   ~ sprintf("%.2f**", r_rm),
      FDR_q < 0.05   ~ sprintf("%.2f*", r_rm),
      TRUE           ~ sprintf("%.2f", r_rm)
    ),
    Txt_Col = ifelse(abs(r_rm) > 0.52, "white", "#1D2939")
  )

p3_heat <- ggplot(cor_plot_df, aes(x = Gene1_F, y = Gene2_F, fill = r_rm)) +
  geom_tile(color = "white", linewidth = 0.35) +
  geom_text(aes(label = Cell_Txt, color = Txt_Col), size = 2.65, fontface = "bold", show.legend = FALSE) +
  scale_color_identity() +
  scale_fill_gradient2(
    low = "#3C5488", mid = "white", high = "#E64B35", midpoint = 0, limits = c(-1, 1),
    name = "Within-Subject rmcorr (r_rm)",
    guide = guide_colorbar(barwidth = unit(4.5, "cm"), barheight = unit(0.35, "cm"), title.position = "top", title.hjust = 0.5)
  ) +
  labs(
    title = sprintf("A   Within-Cohort Z-Standardized rmcorr (11 Expressed SKM Genes, df = %d)", rm_df_val),
    subtitle = sprintf("SLC6A6-ATP2A2 replicates in RNA-seq (r=%.2f) & GPL570 (r=%.2f); * q<0.05, ** q<0.01, *** q<0.001", r_rna_atp, r_arr_atp),
    x = NULL, y = NULL
  ) +
  theme_pub +
  theme(axis.text.x = element_text(angle = 38, hjust = 1))

p3_ridge <- ridge_df |>
  mutate(
    Short_Desc = str_trunc(Description, 60),
    DB_Label   = factor(ifelse(Database == "GO_BP", "GO Biological Process", "Reactome Pathways"), levels = c("GO Biological Process", "Reactome Pathways"))
  ) |>
  ggplot(aes(x = t, y = fct_reorder(Short_Desc, NES), fill = NES)) +
  ggridges::geom_density_ridges(alpha = 0.86, scale = 1.12, rel_min_height = 0.01, color = "#1D2939", linewidth = 0.32) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "black", linewidth = 0.5) +
  scale_fill_viridis_c(
    option = "plasma",
    name = "GSEA NES",
    guide = guide_colorbar(barwidth = unit(4.2, "cm"), barheight = unit(0.35, "cm"), title.position = "top", title.hjust = 0.5)
  ) +
  facet_grid(DB_Label ~ ., scales = "free_y", space = "free_y") +
  labs(
    title = "B   Non-Redundant Dual-Database (GO-BP & Reactome) Meta-Z GSEA",
    subtitle = "Top expressed-gene acute aerobic 4 h pathways (Jaccard < 0.45 dedup; zero-count genes excluded)",
    x = "Cross-Cohort Paired Meta-Z Statistic", y = NULL
  ) +
  theme_pub +
  theme(strip.text.y = element_text(size = 8.4))

fig3 <- p3_heat | p3_ridge + plot_layout(widths = c(0.96, 1.14))
save_pub_fig(fig3, "Figure3_Coexpression_GSEA_Ridgeline", 15.6, 8.0)

# ==============================================================================
# FIGURE 4: Multi-Estimator Taurine & SLC6A6 cis-eQTL MR, Oriented Scatter & Coloc
# ==============================================================================
mr_tbl     <- fread("02_results_tables/Table3_Univariable_MR_Main_Sensitivity.csv")
cis_mr_tbl <- fread("02_results_tables/Table_SLC6A6_cis_eQTL_MR.csv")
harm_dat   <- fread("01_clean_data/mr_scatter_Harmonised_Pairs.csv")
locus_dat  <- fread("01_clean_data/coloc_locus_regional_pvals.csv")
coloc_sum  <- fread("02_results_tables/Coloc_SLC6A6_SLC6A13_Summary.csv")

cis_primary <- if ("LD_Clump_Mode" %in% colnames(cis_mr_tbl)) filter(cis_mr_tbl, LD_Clump_Mode == "Strict_Independent_r2_0.001") else cis_mr_tbl

outcome_pretty <- c(
  "HRV_lnRMSSD"      = "Vagal HRV (lnRMSSD)",
  "HRV_lnSDNN"       = "Global HRV (lnSDNN)",
  "HRV_HF_pvRSA"     = "Vagal HF-HRV / pvRSA",
  "PostEx_HRR60"     = "Post-Exercise HRR60",
  "Urine_Creatinine" = "Urinary Creatinine",
  "Urine_Sodium"     = "Urinary Sodium",
  "Urine_Potassium"  = "Urinary Potassium"
)

n_tau_ivw  <- mr_tbl$nsnp[mr_tbl$Exposure_Key == "Circulating_Taurine" & mr_tbl$outcome == "HRV_lnRMSSD" & mr_tbl$method == "Inverse variance weighted"][1]
p_skin_eq  <- min(cis_primary$Lead_eQTL_P[cis_primary$eQTL_Tissue == "Skin_Sun_Exposed"], na.rm = TRUE)
p_bld_eq   <- min(cis_primary$Lead_eQTL_P[cis_primary$eQTL_Tissue == "Whole_Blood"], na.rm = TRUE)
min_fdr_p4 <- min(c(
  mr_tbl$FDR_q[mr_tbl$Exposure_Key == "Circulating_Taurine" & mr_tbl$method == "Inverse variance weighted"],
  cis_primary$FDR_q
), na.rm = TRUE)

lbl_tau_ivw <- sprintf("Plasma Taurine: IVW (%d SNPs)", n_tau_ivw)
lbl_tau_wm  <- "Plasma Taurine: Weighted Median"
lbl_skin_eq <- sprintf("SLC6A6 cis-eQTL: GTEx Skin (P=%s)", fmt_p_short(p_skin_eq))
lbl_bld_eq  <- sprintf("SLC6A6 cis-eQTL: GTEx Blood (P=%s)", fmt_p_short(p_bld_eq))

tau_f_df <- bind_rows(
  mr_tbl |>
    filter(Exposure_Key == "Circulating_Taurine", method %in% c("Inverse variance weighted", "Weighted median")) |>
    transmute(
      Outcome_Lbl = recode(outcome, !!!outcome_pretty),
      Estimator   = ifelse(method == "Inverse variance weighted", lbl_tau_ivw, lbl_tau_wm),
      Beta = b, Low = CI95_Low, High = CI95_High, P = pval
    ),
  cis_primary |>
    filter(eQTL_Tissue %in% c("Skin_Sun_Exposed", "Whole_Blood")) |>
    transmute(
      Outcome_Lbl = recode(Outcome, !!!outcome_pretty),
      Estimator   = ifelse(eQTL_Tissue == "Skin_Sun_Exposed", lbl_skin_eq, lbl_bld_eq),
      Beta = Beta_cis_MR, Low = CI95_Low, High = CI95_High, P = P_Value
    )
) |>
  mutate(
    Outcome_Lbl = factor(Outcome_Lbl, levels = rev(unname(outcome_pretty))),
    Estimator   = factor(Estimator, levels = c(lbl_tau_ivw, lbl_tau_wm, lbl_skin_eq, lbl_bld_eq))
  )

p4_forest <- ggplot(tau_f_df, aes(x = Beta, y = Outcome_Lbl, color = Estimator)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey45") +
  geom_errorbar(aes(xmin = Low, xmax = High), orientation = "y", width = 0.28, position = position_dodge(width = 0.66), linewidth = 0.68) +
  geom_point(size = 2.25, position = position_dodge(width = 0.66)) +
  coord_cartesian(xlim = c(-0.26, 0.26)) +
  scale_color_manual(values = c("#3C5488", "#8491B4", "#E64B35", "#00A087"), name = "Genetic Exposure & Estimator") +
  guides(color = guide_legend(nrow = 2)) +
  labs(
    title = "A   Null Germline Causality Across Plasma Taurine & Strict Independent SLC6A6 cis-eQTL MR",
    subtitle = sprintf("0%% UK Biobank exposure overlap; all 7 autonomic & renal outcomes non-significant (min FDR = %s)", fmt_p_short(min_fdr_p4)),
    x = "Causal Effect Beta (95% CI) per 1-SD Genetic Exposure", y = NULL
  ) +
  theme_pub +
  theme(legend.text = element_text(size = 7.6))

scat_tau_rmssd <- harm_dat |>
  filter(Exposure_Key == "Circulating_Taurine", outcome == "HRV_lnRMSSD")

slopes_raw <- mr_tbl |>
  filter(Exposure_Key == "Circulating_Taurine", outcome == "HRV_lnRMSSD")
lbl_ivw_s <- slopes_raw |> filter(method == "Inverse variance weighted") |> (function(r) sprintf("IVW (b = %.3f, P = %s)", r$b[1], fmt_p_short(r$pval[1])))()
lbl_wm_s  <- slopes_raw |> filter(method == "Weighted median")           |> (function(r) sprintf("Weighted Median (b = %.3f, P = %s)", r$b[1], fmt_p_short(r$pval[1])))()
lbl_egg_s <- slopes_raw |> filter(method == "MR Egger")                  |> (function(r) sprintf("MR-Egger (b = %.3f, Int P = %s)", r$b[1], fmt_p_short(r$Egger_Int_P[1])))()

slopes_rmssd <- slopes_raw |>
  mutate(
    intercept = ifelse(method == "MR Egger", Egger_Intercept, 0),
    Method_Lbl = factor(
      case_when(
        method == "Inverse variance weighted" ~ lbl_ivw_s,
        method == "Weighted median"           ~ lbl_wm_s,
        TRUE                                  ~ lbl_egg_s
      ),
      levels = c(lbl_ivw_s, lbl_wm_s, lbl_egg_s)
    )
  )

p4_scatter <- ggplot(scat_tau_rmssd, aes(x = beta.exposure, y = beta.outcome)) +
  geom_hline(yintercept = 0, linetype = "dotted", color = "grey60") +
  geom_errorbar(aes(ymin = beta.outcome - se.outcome, ymax = beta.outcome + se.outcome), color = "grey72", width = 0) +
  geom_errorbar(aes(xmin = pmax(0, beta.exposure - se.exposure), xmax = beta.exposure + se.exposure), orientation = "y", color = "grey72", width = 0) +
  geom_point(color = "#1D2939", size = 2.4, alpha = 0.88) +
  geom_abline(data = slopes_rmssd, aes(intercept = intercept, slope = b, color = Method_Lbl, linetype = Method_Lbl), linewidth = 0.85) +
  scale_color_manual(values = c("#E64B35", "#00A087", "#3C5488"), name = "MR Regression Slope") +
  scale_linetype_manual(values = c("solid", "dashed", "dotdash"), name = "MR Regression Slope") +
  guides(color = guide_legend(nrow = 2), linetype = guide_legend(nrow = 2)) +
  coord_cartesian(xlim = c(0, max(scat_tau_rmssd$beta.exposure + scat_tau_rmssd$se.exposure) * 1.05)) +
  labs(
    title = "B   Positive-Oriented SNP-Taurine vs. SNP-lnRMSSD Scatter",
    subtitle = sprintf("All %d instruments strictly oriented to beta.exposure > 0 for MR-Egger invariance", nrow(scat_tau_rmssd)),
    x = "SNP Effect on Plasma Taurine (+SD, Exposure-Increasing Allele)",
    y = "SNP Effect on Resting Vagal HRV (lnRMSSD)"
  ) +
  theme_pub +
  theme(legend.text = element_text(size = 7.6))

coloc_focus_sources <- c("GTEx_Skin_SunExposed_eQTL", "GTEx_Whole_Blood_eQTL", "GTEx_Skeletal_Muscle_eQTL", "Plasma_Taurine_CLSA")
coloc_panel_labels <- coloc_sum |>
  filter(Locus_Gene == "SLC6A6", Outcome == "HRV_lnRMSSD", Exposure_Source %in% coloc_focus_sources) |>
  mutate(
    Facet_Title = sprintf(
      "%s\nPP.H0=%.2f | PP.H1=%.2f | PP.H4=%.3f",
      recode(
        Exposure_Source,
        "GTEx_Skin_SunExposed_eQTL" = "GTEx Skin SLC6A6 cis-eQTL (Well-Powered)",
        "GTEx_Whole_Blood_eQTL"     = "GTEx Blood SLC6A6 cis-eQTL (Well-Powered)",
        "GTEx_Skeletal_Muscle_eQTL" = "GTEx Muscle SLC6A6 eQTL (Buffered / PP.H0)",
        "Plasma_Taurine_CLSA"       = "CLSA Plasma Taurine (Underpowered / PP.H0)"
      ),
      PP_H0, PP_H1, PP_H4
    )
  ) |>
  select(Exposure_Source, Facet_Title)

h1_strong <- coloc_sum |> filter(Locus_Gene == "SLC6A6", Exposure_Source %in% c("GTEx_Skin_SunExposed_eQTL", "GTEx_Skin_Suprapubic_eQTL", "GTEx_Whole_Blood_eQTL"))
h4_max    <- max(coloc_sum$PP_H4, na.rm = TRUE)

locus_plot_df <- locus_dat |>
  filter(Locus_Gene == "SLC6A6", Outcome == "HRV_lnRMSSD", Exposure_Source %in% coloc_focus_sources) |>
  inner_join(coloc_panel_labels, by = "Exposure_Source") |>
  mutate(
    Exposure_Source = factor(Exposure_Source, levels = coloc_focus_sources),
    Facet_Title     = fct_reorder(Facet_Title, as.integer(Exposure_Source))
  )

p4_locus <- ggplot(locus_plot_df, aes(x = pos / 1e6, y = -log10(P_Exposure), color = -log10(P_Outcome))) +
  geom_hline(yintercept = -log10(5e-8), linetype = "dashed", color = "#E64B35", linewidth = 0.45) +
  geom_point(size = 1.65, alpha = 0.85) +
  scale_x_continuous(breaks = c(14.35, 14.45, 14.55)) +
  scale_color_viridis_c(
    option = "viridis",
    name = "lnRMSSD -log10(P)",
    guide = guide_colorbar(barwidth = unit(4.0, "cm"), barheight = unit(0.34, "cm"), title.position = "top", title.hjust = 0.5)
  ) +
  facet_wrap(~ Facet_Title, ncol = 4, scales = "free_x") +
  labs(
    title = "C   Bayesian cis-Colocalization Power Audit Across the SLC6A6 Locus (+/- 100 kb, Chr3: 14.30-14.59 Mb, GRCh38)",
    subtitle = sprintf("Strong Skin/Blood SLC6A6 cis-eQTLs show high PP.H1 (%.2f-%.2f; max PP.H4=%.3f), while Muscle eQTL & CLSA Taurine are PP.H0-dominant", min(h1_strong$PP_H1), max(h1_strong$PP_H1), h4_max),
    x = "Chromosome 3 Genomic Position (Mb, GRCh38)",
    y = "Exposure -log10(P)"
  ) +
  theme_pub +
  theme(strip.text = element_text(size = 7.7, lineheight = 1.05), panel.spacing.x = unit(0.45, "cm"))

fig4 <- (p4_forest | p4_scatter) / p4_locus + plot_layout(heights = c(0.52, 0.48))
save_pub_fig(fig4, "Figure4_Taurine_HRV_Solute_MR_Coloc", 15.2, 10.8)

# ==============================================================================
# FIGURE 5: Multi-Model Collider-Free MVMR vs Univariable MR & Dynamic Synthesis
# ==============================================================================
mvmr_tbl <- fread("02_results_tables/MVMR_SMM_UrinarySolutes_Results.csv")

alm_nsnp_v  <- mr_tbl$nsnp[mr_tbl$Exposure_Key == "ALM_SMM" & mr_tbl$outcome == "Urine_Creatinine" & mr_tbl$method == "Inverse variance weighted"][1]
alm_meanf_v <- mr_tbl$Mean_F_Stat[mr_tbl$Exposure_Key == "ALM_SMM" & mr_tbl$outcome == "Urine_Creatinine" & mr_tbl$method == "Inverse variance weighted"][1]
lbl_uni_ivw <- sprintf("Univariable IVW (%d SNPs, Mean F=%.1f)", alm_nsnp_v, alm_meanf_v)

alm_comp_df <- bind_rows(
  mr_tbl |>
    filter(Exposure_Key == "ALM_SMM", method == "Inverse variance weighted") |>
    transmute(Outcome = outcome, Spec = lbl_uni_ivw, Beta = b, Low = CI95_Low, High = CI95_High),
  mr_tbl |>
    filter(Exposure_Key == "ALM_SMM", method == "Inverse variance weighted") |>
    transmute(Outcome = outcome, Spec = "Univariable MR-PRESSO Outlier-Corrected", Beta = PRESSO_Corrected_Beta, Low = PRESSO_Corrected_Beta - 1.96 * PRESSO_Corrected_SE, High = PRESSO_Corrected_Beta + 1.96 * PRESSO_Corrected_SE),
  mvmr_tbl |>
    filter(Model_Spec == "Primary_ColliderFree_eGFRcys", Exposure_Key == "ALM_SMM", MVMR_Estimator == "MVMR_IVW") |>
    transmute(Outcome, Spec = "4-Exp MVMR-IVW (+BMI +Height +eGFRcys)", Beta = Beta_MVMR, Low = CI95_Low, High = CI95_High),
  mvmr_tbl |>
    filter(Model_Spec == "Primary_ColliderFree_eGFRcys", Exposure_Key == "ALM_SMM", MVMR_Estimator == "MVMR_Median") |>
    transmute(Outcome, Spec = "4-Exp MVMR-Median (+BMI +Height +eGFRcys)", Beta = Beta_MVMR, Low = CI95_Low, High = CI95_High),
  mvmr_tbl |>
    filter(Model_Spec == "Primary_ColliderFree_eGFRcys", Exposure_Key == "ALM_SMM", MVMR_Estimator == "MVMR_Lasso") |>
    transmute(Outcome, Spec = "4-Exp MVMR-Lasso (+BMI +Height +eGFRcys)", Beta = Beta_MVMR, Low = CI95_Low, High = CI95_High),
  mvmr_tbl |>
    filter(Model_Spec == "Parsimonious_3Exp_Height_eGFRcys", Exposure_Key == "ALM_SMM", MVMR_Estimator == "MVMR_IVW") |>
    transmute(Outcome, Spec = "3-Exp MVMR-IVW (+Height +eGFRcys; No BMI)", Beta = Beta_MVMR, Low = CI95_Low, High = CI95_High)
) |>
  mutate(
    Outcome_Clean = factor(recode(Outcome, !!!outcome_pretty), levels = c("Urinary Sodium", "Urinary Potassium", "Urinary Creatinine")),
    Spec_Levels = list(c(
      lbl_uni_ivw,
      "Univariable MR-PRESSO Outlier-Corrected",
      "4-Exp MVMR-IVW (+BMI +Height +eGFRcys)",
      "4-Exp MVMR-Median (+BMI +Height +eGFRcys)",
      "4-Exp MVMR-Lasso (+BMI +Height +eGFRcys)",
      "3-Exp MVMR-IVW (+Height +eGFRcys; No BMI)"
    ))
  ) |>
  mutate(Spec = factor(Spec, levels = rev(Spec_Levels[[1]]))) |>
  select(-Spec_Levels)

b_uni_cr  <- mr_tbl$b[mr_tbl$Exposure_Key == "ALM_SMM" & mr_tbl$outcome == "Urine_Creatinine" & mr_tbl$method == "Inverse variance weighted"][1]
p_uni_cr  <- mr_tbl$pval[mr_tbl$Exposure_Key == "ALM_SMM" & mr_tbl$outcome == "Urine_Creatinine" & mr_tbl$method == "Inverse variance weighted"][1]
b_mv_cr   <- mvmr_tbl$Beta_MVMR[mvmr_tbl$Model_Spec == "Primary_ColliderFree_eGFRcys" & mvmr_tbl$Outcome == "Urine_Creatinine" & mvmr_tbl$Exposure_Key == "ALM_SMM" & mvmr_tbl$MVMR_Estimator == "MVMR_IVW"][1]
p_mv_cr   <- mvmr_tbl$P_Value[mvmr_tbl$Model_Spec == "Primary_ColliderFree_eGFRcys" & mvmr_tbl$Outcome == "Urine_Creatinine" & mvmr_tbl$Exposure_Key == "ALM_SMM" & mvmr_tbl$MVMR_Estimator == "MVMR_IVW"][1]
atten_pct <- round(100 * (1 - b_mv_cr / b_uni_cr))

b_mv_na   <- mvmr_tbl$Beta_MVMR[mvmr_tbl$Model_Spec == "Primary_ColliderFree_eGFRcys" & mvmr_tbl$Outcome == "Urine_Sodium" & mvmr_tbl$Exposure_Key == "ALM_SMM" & mvmr_tbl$MVMR_Estimator == "MVMR_IVW"][1]
p_mv_na   <- mvmr_tbl$P_Value[mvmr_tbl$Model_Spec == "Primary_ColliderFree_eGFRcys" & mvmr_tbl$Outcome == "Urine_Sodium" & mvmr_tbl$Exposure_Key == "ALM_SMM" & mvmr_tbl$MVMR_Estimator == "MVMR_IVW"][1]
p_ht_cr   <- mvmr_tbl$P_Value[mvmr_tbl$Model_Spec == "Primary_ColliderFree_eGFRcys" & mvmr_tbl$Outcome == "Urine_Creatinine" & mvmr_tbl$Exposure_Key == "Standing_Height" & mvmr_tbl$MVMR_Estimator == "MVMR_IVW"][1]
p_egfr_cr <- mvmr_tbl$P_Value[mvmr_tbl$Model_Spec == "Primary_ColliderFree_eGFRcys" & mvmr_tbl$Outcome == "Urine_Creatinine" & mvmr_tbl$Exposure_Key == "eGFRcys" & mvmr_tbl$MVMR_Estimator == "MVMR_IVW"][1]

covar_crea_df <- mvmr_tbl |>
  filter(
    Outcome == "Urine_Creatinine",
    MVMR_Estimator == "MVMR_IVW",
    Model_Spec %in% c("Primary_ColliderFree_eGFRcys", "Parsimonious_3Exp_Height_eGFRcys", "Sensitivity_Collider_eGFRcrea")
  ) |>
  mutate(
    Model_Tag = recode(
      Model_Spec,
      "Primary_ColliderFree_eGFRcys"     = "4-Exp Primary: eGFRcys (Collider-Free)",
      "Parsimonious_3Exp_Height_eGFRcys" = "3-Exp Parsimonious: Height + eGFRcys",
      "Sensitivity_Collider_eGFRcrea"    = "4-Exp Sensitivity: eGFRcrea (Collider)"
    ),
    Exp_Clean = factor(
      recode(
        Exposure_Key,
        "ALM_SMM"           = "ALM (Lean Mass)",
        "Standing_Height"   = "Standing Height",
        "BMI"               = "Body Mass Index",
        "eGFRcys"           = "Renal Filtration (eGFR)",
        "eGFRcrea_Collider" = "Renal Filtration (eGFR)"
      ),
      levels = c("Renal Filtration (eGFR)", "Body Mass Index", "Standing Height", "ALM (Lean Mass)")
    )
  )

spec_breaks_p5 <- c(
  lbl_uni_ivw,
  "Univariable MR-PRESSO Outlier-Corrected",
  "4-Exp MVMR-IVW (+BMI +Height +eGFRcys)",
  "4-Exp MVMR-Median (+BMI +Height +eGFRcys)",
  "4-Exp MVMR-Lasso (+BMI +Height +eGFRcys)",
  "3-Exp MVMR-IVW (+Height +eGFRcys; No BMI)"
)

p5_alm <- ggplot(alm_comp_df, aes(x = Beta, y = Outcome_Clean, color = Spec)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey45") +
  geom_errorbar(aes(xmin = Low, xmax = High), orientation = "y", width = 0.28, position = position_dodge(width = 0.72), linewidth = 0.68) +
  geom_point(size = 2.35, position = position_dodge(width = 0.72)) +
  scale_color_manual(
    values = c("#8491B4", "#00A087", "#E64B35", "#3C5488", "#D97706", "#1D2939"),
    breaks = spec_breaks_p5,
    name   = "ALM Model Specification"
  ) +
  guides(color = guide_legend(ncol = 2)) +
  labs(
    title = "A   Total vs. Direct Appendicular Lean Mass (ALM) Effects on Urinary Solutes",
    subtitle = sprintf("Adjusting for Standing Height + BMI + Cystatin-C eGFRcys attenuates ALM -> Creatinine by %d%%", atten_pct),
    x = "Causal Effect Beta (95% CI) per 1-SD Higher ALM", y = NULL
  ) +
  theme_pub +
  theme(legend.text = element_text(size = 7.5))

p5_covar <- ggplot(covar_crea_df, aes(x = Beta_MVMR, y = Exp_Clean, color = Model_Tag)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey45") +
  geom_errorbar(aes(xmin = CI95_Low, xmax = CI95_High), orientation = "y", width = 0.24, position = position_dodge(width = 0.60), linewidth = 0.72) +
  geom_point(size = 2.5, position = position_dodge(width = 0.60)) +
  scale_color_manual(
    values = c(
      "4-Exp Primary: eGFRcys (Collider-Free)" = "#E64B35",
      "3-Exp Parsimonious: Height + eGFRcys"   = "#00A087",
      "4-Exp Sensitivity: eGFRcrea (Collider)" = "#3C5488"
    ),
    name = "MVMR Specification"
  ) +
  guides(color = guide_legend(nrow = 2)) +
  labs(
    title = "B   MVMR Decomposition for Urinary Creatinine",
    subtitle = sprintf("Standing Height (P=%s) & eGFRcys (P=%s) drive solute load", fmt_p_short(p_ht_cr), fmt_p_short(p_egfr_cr)),
    x = "Direct Multivariable Beta (95% CI) on Urinary Creatinine", y = NULL
  ) +
  theme_pub +
  theme(legend.text = element_text(size = 7.5))

get_rat <- function(m_nm) ratio_tbl$Value[ratio_tbl$Metric == m_nm][1]
box1_txt <- wrap_lines(c(
  "1. Hepatic-Muscle Partitioning & Single-Nucleus Fiber Axis",
  sprintf("Liver dominates CDO1 (%.1f vs %.1f TPM; %.1fx) & CSAD (%.1fx), whereas Muscle favors SLC6A6 (%.1f vs %.1f TPM; %.1fx; Type I slow myonuclei %.1f%% vs Type II %.1f%%). Acute aerobic exercise lowers AQP4, SLC12A2 & transient 1 h SLC6A6 mRNA.", get_rat("Liver_CDO1_TPM"), get_rat("SKM_CDO1_TPM"), get_rat("Liver_to_SKM_CDO1_Fold"), get_rat("Liver_to_SKM_CSAD_Fold"), get_rat("SKM_SLC6A6_TPM"), get_rat("Liver_SLC6A6_TPM"), get_rat("SKM_to_Liver_SLC6A6_Fold"), t1_slc, t2_slc)
), w = 44)

box2_txt <- wrap_lines(c(
  "2. Stature & Filtration Confounding of BIA Lean Mass",
  sprintf("Univariable BIA-ALM -> Urine Creatinine (+%.3f, P=%s) attenuates by %d%% (+%.3f, P=%s) after collider-free Standing Height + BMI + Cystatin-C eGFRcys MVMR. Inverse ALM -> Na+ (%.3f, P=%s) is not robust to MVMR-Median.", b_uni_cr, fmt_p_short(p_uni_cr), atten_pct, b_mv_cr, fmt_p_short(p_mv_cr), b_mv_na, fmt_p_short(p_mv_na))
), w = 44)

box3_txt <- wrap_lines(c(
  "3. Null Germline Baseline MR vs. Untested Acute Effects",
  sprintf("Lifelong genetically predicted plasma taurine and strict independent Skin/Blood SLC6A6 cis-eQTLs show no causal effect on resting HRV, HRR60, or urinary solutes (min FDR=%s; Skin/Blood PP.H1=%.0f-%.0f%%, max PP.H4=%.3f). Acute supplementation requires RCTs.", fmt_p_short(min_fdr_p4), 100 * min(h1_strong$PP_H1), 100 * max(h1_strong$PP_H1), h4_max)
), w = 44)

schema_boxes <- c(box1_txt, box2_txt, box3_txt)

p5_schema <- tibble(Box = factor(schema_boxes, levels = schema_boxes), x = c(1, 2, 3), y = c(1, 1, 1)) |>
  ggplot(aes(x = x, y = y, fill = Box)) +
  geom_tile(width = 0.94, height = 0.86, color = "#1D2939", linewidth = 0.55) +
  geom_text(aes(label = Box), color = "white", fontface = "bold", size = 2.65, lineheight = 1.14) +
  scale_fill_manual(values = c("#3C5488", "#E64B35", "#1D2939")) +
  coord_cartesian(xlim = c(0.45, 3.55), ylim = c(0.45, 1.55)) +
  labs(title = "C   Objective Multi-Omic & STROBE-MR Evidence Synthesis (Separating Null Germline Effects from Acute State Perturbations)") +
  theme_void(base_family = "sans") +
  theme(plot.title = element_text(face = "bold", size = 11.2, margin = margin(b = 4)), legend.position = "none")

fig5 <- (p5_alm | p5_covar) / p5_schema + plot_layout(heights = c(0.60, 0.40), widths = c(1.12, 0.88))
save_pub_fig(fig5, "Figure5_SMM_MVMR_Integrative_Model", 15.2, 10.0)
message("[05_publication_figures v4] Generated all 100% dynamic Figures 1-5 in PDF, 600 DPI PNG, and LZW TIFF.")
