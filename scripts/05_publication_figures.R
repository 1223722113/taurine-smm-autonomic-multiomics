# ==============================================================================
# Script: 05_publication_figures.R (v3 Peer-Review Audited)
# Purpose: Stage 5 - Publication-grade vector PDF + 600 DPI PNG/TIFF Figures 1-5
#          100% aligned with v3 Two-Stage Meta-Analysis, 4-Organ Seurat v5 scRNA,
#          rmcorr, Dual-DB GSEA, Positive-Oriented 2SMR, GTEx SLC6A6 cis-eQTL MR,
#          PP.H0..H4 Colocalization Power Audit, and Collider-Free 4-Exposure MVMR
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

theme_pub <- theme_classic(base_size = 10.5, base_family = "sans") +
  theme(
    plot.title       = element_text(face = "bold", size = 11.2, hjust = 0),
    plot.subtitle    = element_text(size = 9.0, color = "#475467"),
    axis.title       = element_text(face = "bold", size = 10.0),
    axis.text        = element_text(color = "black", size = 8.8),
    strip.background = element_rect(fill = "#F2F4F7", color = "#D0D5DD", linewidth = 0.35),
    strip.text       = element_text(face = "bold", size = 8.8),
    legend.position  = "bottom",
    legend.title     = element_text(face = "bold", size = 9.0),
    legend.text      = element_text(size = 8.5)
  )

save_pub_fig <- function(plot_obj, filename_stem, w, h) invisible(list(
  ggsave(file.path("03_figures", paste0(filename_stem, ".pdf")),  plot = plot_obj, width = w, height = h, device = "pdf"),
  ggsave(file.path("03_figures", paste0(filename_stem, ".png")),  plot = plot_obj, width = w, height = h, dpi = 600),
  ggsave(file.path("03_figures", paste0(filename_stem, ".tiff")), plot = plot_obj, width = w, height = h, dpi = 600, compression = "lzw")
))

# ==============================================================================
# FIGURE 1: Architecture + GTEx v8 (incl. Liver) + Genuine 4-Organ Seurat UMAP & DotPlot
# ==============================================================================
gtex_long  <- fread("01_clean_data/gtex_target_panel_tpm.csv")
scrna_dot  <- fread("01_clean_data/scrna_celltype_dotplot_data.csv")
scrna_umap <- fread("01_clean_data/scrna_umap_coordinates.csv")

scrna_qc   <- fread("02_results_tables/Table_scRNA_QC_CellCounts.csv")
n_cells_total <- format(sum(scrna_qc$PostQC_Cells), big.mark = ",")
n_celltypes   <- nrow(distinct(scrna_dot, Organ, Cell_Type))

tier_labels <- c(
  paste0("Tier 1: Multi-Organ Bulk & Single-Cell Atlas\nGTEx v8 (9 Tissues incl. Liver Control), HPA\n& 4-Organ Adult Human Seurat v5 sc/snRNA-seq (", n_cells_total, " Cells)"),
  "Tier 2: Paired Human Exercise Meta-Analysis\n6 Curated GEO Cohorts (VL & Leukocytes/PBMCs)\nWithin-Cohort Paired limma + Random-Effects rma & rmcorr",
  "Tier 3: STROBE-MR & Drug-Target Genetics\nOriented Plasma Taurine 2SMR, GTEx SLC6A6 cis-eQTL MR,\nCollider-Free 4-Exposure MVMR (eGFRcys + Height) & Coloc"
)

p1_banner <- tibble(Step = factor(tier_labels, levels = tier_labels), x = c(1, 2, 3), y = c(1, 1, 1)) |>
  ggplot(aes(x = x, y = y, fill = Step)) +
  geom_tile(width = 0.92, height = 0.78, color = "#1D2939", linewidth = 0.5, alpha = 0.95) +
  geom_text(aes(label = Step), color = "white", fontface = "bold", size = 3.05, lineheight = 1.12) +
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
  theme(axis.text.x = element_text(angle = 32, hjust = 1, size = 8.4), strip.text.y = element_text(size = 8.0, lineheight = 0.95))

organ_pretty <- c(
  "Skeletal_Muscle"    = "Adult Skeletal Muscle (GSE147457 adult/143704)",
  "Skin_Eccrine_Gland" = "Skin & Eccrine Gland (GSE221927/130973)",
  "Kidney"             = "Adult Kidney (GSE131882)",
  "Heart_Myocardium"   = "Adult Myocardium Stroma (GSE109816)"
)

umap_plot_df <- scrna_umap |>
  mutate(Organ_Label = factor(recode(Organ, !!!organ_pretty), levels = unname(organ_pretty)))

umap_centroids <- umap_plot_df |>
  group_by(Organ_Label, Cell_Type) |>
  summarise(UMAP_1 = median(UMAP_1), UMAP_2 = median(UMAP_2), .groups = "drop")

p1_umap <- ggplot(umap_plot_df, aes(x = UMAP_1, y = UMAP_2, color = SLC6A6_Expr)) +
  geom_point(size = 0.45, alpha = 0.72) +
  ggrepel::geom_label_repel(
    data = umap_centroids,
    aes(x = UMAP_1, y = UMAP_2, label = Cell_Type),
    inherit.aes = FALSE,
    size = 2.15,
    fontface = "bold",
    fill = alpha("white", 0.82),
    label.size = 0.15,
    box.padding = 0.18,
    point.padding = 0.1,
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
    title = "C   Multi-Organ Human Single-Cell / Single-Nucleus UMAP & Annotated Lineages",
    x = "UMAP Dimension 1", y = "UMAP Dimension 2"
  ) +
  theme_pub +
  theme(strip.text = element_text(size = 8.0), axis.text = element_text(size = 7.6))

core_dot_genes <- c("SLC6A6", "SLC6A13", "CSAD", "CDO1", "NFAT5", "AQP1", "AQP3", "AQP4", "AQP5", "SLC12A2", "ATP2A1", "ATP2A2", "RYR1")
organ_short2 <- c(
  "Skeletal_Muscle"    = "Sk.Muscle",
  "Skin_Eccrine_Gland" = "Skin/Eccrine",
  "Kidney"             = "Kidney",
  "Heart_Myocardium"   = "Heart"
)

dot_plot_df <- scrna_dot |>
  filter(Gene %in% core_dot_genes) |>
  mutate(
    Organ_Short = factor(recode(Organ, !!!organ_short2), levels = unname(organ_short2)),
    Gene_Fac    = fct_rev(factor(Gene, levels = core_dot_genes)),
    Scaled_Cap  = pmin(pmax(avg.exp.scaled, -1.5), 2.5)
  )

p1_dot <- ggplot(dot_plot_df, aes(x = Cell_Type, y = Gene_Fac, size = pct.exp, color = Scaled_Cap)) +
  geom_point() +
  scale_color_viridis_c(
    option = "magma",
    direction = -1,
    name = "Scaled Mean Expr",
    guide = guide_colorbar(barwidth = unit(3.8, "cm"), barheight = unit(0.34, "cm"), title.position = "top", title.hjust = 0.5)
  ) +
  scale_size_continuous(range = c(0.6, 4.8), breaks = c(5, 25, 50, 75), name = "% Cells Expressing") +
  facet_grid(. ~ Organ_Short, scales = "free_x", space = "free_x") +
  labs(
    title = paste0("D   Single-Cell Lineage Specificity & SLC6A6 / AQP5 / NFAT5 Compartmentalization Across ", n_celltypes, " Annotated Cell Types"),
    x = NULL, y = NULL
  ) +
  theme_pub +
  theme(axis.text.x = element_text(angle = 38, hjust = 1, size = 7.8), strip.text.x = element_text(size = 8.4))

fig1 <- p1_banner / (p1_gtex | p1_umap) / p1_dot + plot_layout(heights = c(0.13, 0.47, 0.40))
save_pub_fig(fig1, "Figure1_CrossTissue_scRNA_Atlas", 14.5, 12.5)

# ==============================================================================
# FIGURE 2: Within-Subject Paired Exercise Trajectories, ssGSEA Modules & Meta Forest
# ==============================================================================
paired_long <- fread("01_clean_data/geo_paired_target_long.csv")
gsva_stats  <- fread("02_results_tables/GSVA_Paired_Scores_Stats.csv")
meta_tbl    <- fread("02_results_tables/Table2_GEO_Paired_Meta_TargetGenes.csv")

contrast_short <- c(
  "Acute_Aerobic_1h_vs_PRE"        = "AE 1h\n(VL)",
  "Acute_Aerobic_4h_vs_PRE"        = "AE 4h\n(VL)",
  "Chronic_Endurance_vs_PRE"       = "Endur >=4wk",
  "Acute_Resistance_1h_vs_PRE"     = "RE 1h\n(VL)",
  "Acute_Resistance_4h_vs_PRE"     = "RE 4h\n(VL)",
  "Chronic_Resistance_12wk_vs_PRE" = "RE 12wk\n(VL)",
  "Acute_Aerobic_vs_PRE"           = "AE Acute\n(WBC)"
)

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
  theme(legend.position = "none", axis.text.x = element_text(size = 8.3, lineheight = 0.92), strip.text = element_text(size = 8.2))

score_pretty <- c(
  "Osmotic_Transcriptional_Score" = "Osmotic Stress & Channel Set",
  "Sarcolemmal_Channel_Set"       = "Sarcolemmal Aquaporin/NKCC1 Set",
  "Endogenous_Taurine_Synth"      = "Endogenous Taurine Synthesis",
  "Ca2_Vagal_Autonomic_Score"     = "SR Ca2+ & Autonomic Handling"
)

gsva_plot_df <- gsva_stats |>
  filter(Contrast %in% c("Acute_Aerobic_1h_vs_PRE", "Acute_Aerobic_4h_vs_PRE", "Chronic_Endurance_vs_PRE", "Acute_Aerobic_vs_PRE")) |>
  mutate(
    Score_Label = factor(recode(Pathway_Score, !!!score_pretty), levels = rev(unname(score_pretty))),
    Group_Tag   = case_when(
      Tissue == "Vastus_Lateralis" & Contrast == "Acute_Aerobic_1h_vs_PRE"  ~ "VL: Acute AE 1h",
      Tissue == "Vastus_Lateralis" & Contrast == "Acute_Aerobic_4h_vs_PRE"  ~ "VL: Acute AE 4h",
      Tissue == "Vastus_Lateralis" & Contrast == "Chronic_Endurance_vs_PRE" ~ "VL: Chronic Endurance",
      Tissue != "Vastus_Lateralis" & Contrast == "Acute_Aerobic_vs_PRE"     ~ "WBC: Acute Endurance",
      TRUE                                                                  ~ "PBMC: Chronic Endurance"
    ),
    Group_Tag = factor(Group_Tag, levels = c("VL: Acute AE 1h", "VL: Acute AE 4h", "VL: Chronic Endurance", "WBC: Acute Endurance", "PBMC: Chronic Endurance"))
  )

p2_gsva <- ggplot(gsva_plot_df, aes(x = Beta_Score, y = Score_Label, color = Group_Tag)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey45") +
  geom_errorbarh(aes(xmin = CI95_Low, xmax = CI95_High), height = 0.24, position = position_dodge(width = 0.62), linewidth = 0.7) +
  geom_point(size = 2.3, position = position_dodge(width = 0.62)) +
  scale_color_manual(
    values = c("#E64B35", "#F39B7F", "#00A087", "#3C5488", "#8491B4"),
    name = "Tissue & Contrast"
  ) +
  guides(color = guide_legend(nrow = 2)) +
  labs(
    title = "B   Paired Meta-Analytic ssGSEA Module Shifts",
    subtitle = "All 4 pre-specified locked-panel functional modules",
    x = "Paired ssGSEA Score Shift (95% CI)", y = NULL
  ) +
  theme_pub +
  theme(legend.text = element_text(size = 7.8))

skm_11_genes <- c("AQP4", "SLC12A2", "SLC6A6", "ATP2A2", "NFAT5", "CDO1", "AQP1", "CSAD", "RYR1", "ATP2A1", "AQP3")
forest_vl_df <- meta_tbl |>
  filter(
    Tissue == "Vastus_Lateralis",
    Contrast %in% c("Acute_Aerobic_1h_vs_PRE", "Acute_Aerobic_4h_vs_PRE", "Chronic_Endurance_vs_PRE"),
    Gene %in% skm_11_genes
  ) |>
  mutate(
    Gene_Fac = factor(Gene, levels = skm_11_genes),
    Contrast_Clean = factor(
      recode(
        Contrast,
        "Acute_Aerobic_1h_vs_PRE"  = "Acute Aerobic 1 h vs. Pre (K=2, N=13)",
        "Acute_Aerobic_4h_vs_PRE"  = "Acute Aerobic 4 h vs. Pre (K=2, N=12)",
        "Chronic_Endurance_vs_PRE" = "Chronic Endurance >=8 wk vs. Pre (K=2, N=48)"
      ),
      levels = c(
        "Acute Aerobic 1 h vs. Pre (K=2, N=13)",
        "Acute Aerobic 4 h vs. Pre (K=2, N=12)",
        "Chronic Endurance >=8 wk vs. Pre (K=2, N=48)"
      )
    ),
    Sig_Flag = ifelse(FDR_q < 0.05, "FDR < 0.05", "FDR >= 0.05")
  )

p2_forest <- ggplot(forest_vl_df, aes(x = Log2FC, y = Gene_Fac, color = Contrast_Clean, shape = Sig_Flag)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey45") +
  geom_errorbarh(aes(xmin = CI95_Low, xmax = CI95_High), height = 0.25, position = position_dodge(width = 0.58), linewidth = 0.72) +
  geom_point(size = 2.7, position = position_dodge(width = 0.58)) +
  scale_color_manual(
    values = c("#E64B35", "#D97706", "#00A087"),
    name = "Random-Effects Meta-Analysis"
  ) +
  scale_shape_manual(values = c("FDR < 0.05" = 16, "FDR >= 0.05" = 1), name = "BH-FDR") +
  labs(
    title = "C   Two-Stage Random-Effects Meta-Analysis in Vastus Lateralis (11 Expressed Muscle Genes, TPM >= 1.0)",
    subtitle = "Large acute AQP4 (q = 2.2e-21) & SLC12A2 (q = 0.0076) shifts and a transient 1 h SLC6A6 decrease (q = 0.0098); chronic SLC6A6 effect heterogeneous (I2 = 68%)",
    x = "Random-Effects Meta-Analytic Paired log2 Fold-Change (95% CI)", y = NULL
  ) +
  theme_pub

fig2 <- (p2_slc6a6 | p2_gsva) / p2_forest + plot_layout(heights = c(0.47, 0.53), widths = c(1.12, 0.98))
save_pub_fig(fig2, "Figure2_GEO_Paired_Exercise_Dynamics", 15.0, 10.6)

# ==============================================================================
# FIGURE 3: Within-Subject rmcorr Heatmap (11 Expressed Genes) & Dual-DB GSEA Ridgeline
# ==============================================================================
cor_pairs <- fread("02_results_tables/SLC6A6_Coexpression_Matrix.csv")
ridge_df  <- fread("01_clean_data/GSEA_Ridgeline_GeneDist.csv")

rmcorr_order <- c("SLC6A6", "ATP2A2", "AQP4", "SLC12A2", "NFAT5", "CDO1", "AQP1", "ATP2A1", "RYR1", "AQP3", "CSAD")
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
    title = "A   Within-Subject Repeated-Measures Co-Expression (rmcorr, df = 72)",
    subtitle = "Filtered to 11 muscle-expressed genes (TPM >= 1.0); * q<0.05, ** q<0.01, *** q<0.001",
    x = NULL, y = NULL
  ) +
  theme_pub +
  theme(axis.text.x = element_text(angle = 38, hjust = 1))

p3_ridge <- ridge_df |>
  mutate(
    Short_Desc = str_trunc(Description, 46),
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
    title = "B   Dual-Database (GO-BP & Reactome) Meta-Z GSEA Ridgeline",
    subtitle = "Top unbiased acute aerobic 4 h pathways (Stouffer meta-Z across paired cohorts)",
    x = "Cross-Cohort Paired Meta-Z Statistic", y = NULL
  ) +
  theme_pub +
  theme(strip.text.y = element_text(size = 8.4))

fig3 <- p3_heat | p3_ridge + plot_layout(widths = c(0.98, 1.12))
save_pub_fig(fig3, "Figure3_Coexpression_GSEA_Ridgeline", 15.4, 7.8)

# ==============================================================================
# FIGURE 4: Multi-Estimator Taurine & SLC6A6 cis-eQTL MR, Oriented Scatter & Coloc Power
# ==============================================================================
mr_tbl     <- fread("02_results_tables/Table3_Univariable_MR_Main_Sensitivity.csv")
cis_mr_tbl <- fread("02_results_tables/Table_SLC6A6_cis_eQTL_MR.csv")
harm_dat   <- fread("01_clean_data/mr_scatter_Harmonised_Pairs.csv")
locus_dat  <- fread("01_clean_data/coloc_locus_regional_pvals.csv")
coloc_sum  <- fread("02_results_tables/Coloc_SLC6A6_SLC6A13_Summary.csv")

outcome_pretty <- c(
  "HRV_lnRMSSD"      = "Vagal HRV (lnRMSSD)",
  "HRV_lnSDNN"       = "Global HRV (lnSDNN)",
  "HRV_HF_pvRSA"     = "Vagal HF-HRV / pvRSA",
  "PostEx_HRR60"     = "Post-Exercise HRR60",
  "Urine_Creatinine" = "Urinary Creatinine",
  "Urine_Sodium"     = "Urinary Sodium",
  "Urine_Potassium"  = "Urinary Potassium"
)

tau_f_df <- bind_rows(
  mr_tbl |>
    filter(Exposure_Key == "Circulating_Taurine", method %in% c("Inverse variance weighted", "Weighted median")) |>
    transmute(
      Outcome_Lbl = recode(outcome, !!!outcome_pretty),
      Estimator   = ifelse(method == "Inverse variance weighted", "Plasma Taurine: IVW (16 SNPs)", "Plasma Taurine: Weighted Median"),
      Beta = b, Low = CI95_Low, High = CI95_High, P = pval
    ),
  cis_mr_tbl |>
    filter(eQTL_Tissue %in% c("Skin_Sun_Exposed", "Whole_Blood")) |>
    transmute(
      Outcome_Lbl = recode(Outcome, !!!outcome_pretty),
      Estimator   = ifelse(eQTL_Tissue == "Skin_Sun_Exposed", "SLC6A6 cis-eQTL: GTEx Skin (GW P=2.1e-9)", "SLC6A6 cis-eQTL: GTEx Blood (P=1.1e-7)"),
      Beta = Beta_cis_MR, Low = CI95_Low, High = CI95_High, P = P_Value
    )
) |>
  mutate(
    Outcome_Lbl = factor(Outcome_Lbl, levels = rev(unname(outcome_pretty))),
    Estimator   = factor(Estimator, levels = c(
      "Plasma Taurine: IVW (16 SNPs)",
      "Plasma Taurine: Weighted Median",
      "SLC6A6 cis-eQTL: GTEx Skin (GW P=2.1e-9)",
      "SLC6A6 cis-eQTL: GTEx Blood (P=1.1e-7)"
    ))
  )

p4_forest <- ggplot(tau_f_df, aes(x = Beta, y = Outcome_Lbl, color = Estimator)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey45") +
  geom_errorbarh(aes(xmin = Low, xmax = High), height = 0.28, position = position_dodge(width = 0.66), linewidth = 0.68) +
  geom_point(size = 2.25, position = position_dodge(width = 0.66)) +
  coord_cartesian(xlim = c(-0.26, 0.26)) +
  scale_color_manual(values = c("#3C5488", "#8491B4", "#E64B35", "#00A087"), name = "Genetic Exposure & Estimator") +
  guides(color = guide_legend(nrow = 2)) +
  labs(
    title = "A   Null Germline Causality Across Plasma Taurine & SLC6A6 cis-eQTL MR",
    subtitle = "0% UK Biobank exposure overlap; all 7 autonomic & renal outcomes FDR >= 0.53",
    x = "Causal Effect Beta (95% CI) per 1-SD Genetic Exposure", y = NULL
  ) +
  theme_pub +
  theme(legend.text = element_text(size = 7.7))

scat_tau_rmssd <- harm_dat |>
  filter(Exposure_Key == "Circulating_Taurine", outcome == "HRV_lnRMSSD")

slopes_rmssd <- mr_tbl |>
  filter(Exposure_Key == "Circulating_Taurine", outcome == "HRV_lnRMSSD") |>
  mutate(
    intercept = ifelse(method == "MR Egger", Egger_Intercept, 0),
    Method_Lbl = factor(
      recode(
        method,
        "Inverse variance weighted" = "IVW (b = -0.016, P = 0.25)",
        "Weighted median"           = "Weighted Median (b = -0.005, P = 0.76)",
        "MR Egger"                  = "MR-Egger (b = -0.046, Int P = 0.25)"
      ),
      levels = c("IVW (b = -0.016, P = 0.25)", "Weighted Median (b = -0.005, P = 0.76)", "MR-Egger (b = -0.046, Int P = 0.25)")
    )
  )

p4_scatter <- ggplot(scat_tau_rmssd, aes(x = beta.exposure, y = beta.outcome)) +
  geom_hline(yintercept = 0, linetype = "dotted", color = "grey60") +
  geom_errorbar(aes(ymin = beta.outcome - se.outcome, ymax = beta.outcome + se.outcome), color = "grey72", width = 0) +
  geom_errorbarh(aes(xmin = pmax(0, beta.exposure - se.exposure), xmax = beta.exposure + se.exposure), color = "grey72", height = 0) +
  geom_point(color = "#1D2939", size = 2.4, alpha = 0.88) +
  geom_abline(data = slopes_rmssd, aes(intercept = intercept, slope = b, color = Method_Lbl, linetype = Method_Lbl), linewidth = 0.85) +
  scale_color_manual(values = c("#E64B35", "#00A087", "#3C5488"), name = "MR Regression Slope") +
  scale_linetype_manual(values = c("solid", "dashed", "dotdash"), name = "MR Regression Slope") +
  guides(color = guide_legend(nrow = 2), linetype = guide_legend(nrow = 2)) +
  coord_cartesian(xlim = c(0, max(scat_tau_rmssd$beta.exposure + scat_tau_rmssd$se.exposure) * 1.05)) +
  labs(
    title = "B   Positive-Oriented SNP-Taurine vs. SNP-lnRMSSD Scatter",
    subtitle = "All 16 instruments strictly oriented to beta.exposure > 0 for MR-Egger invariance",
    x = "SNP Effect on Plasma Taurine (+SD, Exposure-Increasing Allele)",
    y = "SNP Effect on Resting Vagal HRV (lnRMSSD)"
  ) +
  theme_pub +
  theme(legend.text = element_text(size = 7.7))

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
    subtitle = "Strong Skin/Blood SLC6A6 cis-eQTLs yield high PP.H1 (0.83-0.96, proving null outcome colocalization), whereas Muscle & Plasma Taurine are PP.H0-dominant",
    x = "Chromosome 3 Genomic Position (Mb, GRCh38)",
    y = "Exposure -log10(P)"
  ) +
  theme_pub +
  theme(strip.text = element_text(size = 7.8, lineheight = 1.05), panel.spacing.x = unit(0.45, "cm"))

fig4 <- (p4_forest | p4_scatter) / p4_locus + plot_layout(heights = c(0.52, 0.48))
save_pub_fig(fig4, "Figure4_Taurine_HRV_Solute_MR_Coloc", 15.2, 10.8)

# ==============================================================================
# FIGURE 5: Collider-Free 4-Exposure Robust MVMR vs Univariable MR & Spin-Free Synthesis
# ==============================================================================
mvmr_tbl <- fread("02_results_tables/MVMR_SMM_UrinarySolutes_Results.csv")

alm_comp_df <- bind_rows(
  mr_tbl |>
    filter(Exposure_Key == "ALM_SMM", method == "Inverse variance weighted") |>
    transmute(Outcome = outcome, Spec = "Univariable IVW (651 SNPs, Mean F=98.1)", Beta = b, Low = CI95_Low, High = CI95_High),
  mr_tbl |>
    filter(Exposure_Key == "ALM_SMM", method == "Inverse variance weighted") |>
    transmute(Outcome = outcome, Spec = "Univariable MR-PRESSO Outlier-Corrected", Beta = PRESSO_Corrected_Beta, Low = PRESSO_Corrected_Beta - 1.96 * PRESSO_Corrected_SE, High = PRESSO_Corrected_Beta + 1.96 * PRESSO_Corrected_SE),
  mvmr_tbl |>
    filter(Model_Spec == "Primary_ColliderFree_eGFRcys", Exposure_Key == "ALM_SMM", MVMR_Estimator == "MVMR_IVW") |>
    transmute(Outcome, Spec = "Collider-Free MVMR-IVW (+BMI +Height +eGFRcys)", Beta = Beta_MVMR, Low = CI95_Low, High = CI95_High),
  mvmr_tbl |>
    filter(Model_Spec == "Primary_ColliderFree_eGFRcys", Exposure_Key == "ALM_SMM", MVMR_Estimator == "MVMR_Median") |>
    transmute(Outcome, Spec = "Collider-Free MVMR-Median (+BMI +Height +eGFRcys)", Beta = Beta_MVMR, Low = CI95_Low, High = CI95_High),
  mvmr_tbl |>
    filter(Model_Spec == "Primary_ColliderFree_eGFRcys", Exposure_Key == "ALM_SMM", MVMR_Estimator == "MVMR_Egger") |>
    transmute(Outcome, Spec = "Collider-Free MVMR-Egger (+BMI +Height +eGFRcys)", Beta = Beta_MVMR, Low = CI95_Low, High = CI95_High)
) |>
  mutate(
    Outcome_Clean = factor(recode(Outcome, !!!outcome_pretty), levels = c("Urinary Sodium", "Urinary Potassium", "Urinary Creatinine")),
    Spec = factor(Spec, levels = rev(c(
      "Univariable IVW (651 SNPs, Mean F=98.1)",
      "Univariable MR-PRESSO Outlier-Corrected",
      "Collider-Free MVMR-IVW (+BMI +Height +eGFRcys)",
      "Collider-Free MVMR-Median (+BMI +Height +eGFRcys)",
      "Collider-Free MVMR-Egger (+BMI +Height +eGFRcys)"
    )))
  )

covar_crea_df <- mvmr_tbl |>
  filter(Outcome == "Urine_Creatinine", MVMR_Estimator == "MVMR_IVW") |>
  mutate(
    Model_Tag = ifelse(Model_Spec == "Primary_ColliderFree_eGFRcys", "Primary: eGFRcys (Collider-Free)", "Sensitivity: eGFRcrea (Collider)"),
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

p5_alm <- ggplot(alm_comp_df, aes(x = Beta, y = Outcome_Clean, color = Spec)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey45") +
  geom_errorbarh(aes(xmin = Low, xmax = High), height = 0.30, position = position_dodge(width = 0.68), linewidth = 0.72) +
  geom_point(size = 2.5, position = position_dodge(width = 0.68)) +
  scale_color_manual(
    values = c("#8491B4", "#00A087", "#E64B35", "#3C5488", "#1D2939"),
    breaks = c(
      "Univariable IVW (651 SNPs, Mean F=98.1)",
      "Univariable MR-PRESSO Outlier-Corrected",
      "Collider-Free MVMR-IVW (+BMI +Height +eGFRcys)",
      "Collider-Free MVMR-Median (+BMI +Height +eGFRcys)",
      "Collider-Free MVMR-Egger (+BMI +Height +eGFRcys)"
    ),
    name = "ALM Model Specification"
  ) +
  guides(color = guide_legend(ncol = 2)) +
  labs(
    title = "A   Total vs. Direct Appendicular Lean Mass (ALM) Effects on Urinary Solutes",
    subtitle = "Adjusting for Standing Height + Cystatin-C eGFRcys attenuates ALM -> Creatinine by 57%",
    x = "Causal Effect Beta (95% CI) per 1-SD Higher ALM", y = NULL
  ) +
  theme_pub +
  theme(legend.text = element_text(size = 7.8))

p5_covar <- ggplot(covar_crea_df, aes(x = Beta_MVMR, y = Exp_Clean, color = Model_Tag)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey45") +
  geom_errorbarh(aes(xmin = CI95_Low, xmax = CI95_High), height = 0.24, position = position_dodge(width = 0.55), linewidth = 0.75) +
  geom_point(size = 2.6, position = position_dodge(width = 0.55)) +
  scale_color_manual(values = c("Primary: eGFRcys (Collider-Free)" = "#E64B35", "Sensitivity: eGFRcrea (Collider)" = "#3C5488"), name = "MVMR Renal Index") +
  labs(
    title = "B   4-Exposure MVMR Decomposition for Urinary Creatinine",
    subtitle = "Standing Height (P=0.0038) & eGFRcys (P=8.7e-6) drive solute load",
    x = "Direct Multivariable Beta (95% CI) on Urinary Creatinine", y = NULL
  ) +
  theme_pub +
  theme(legend.text = element_text(size = 8.0))

schema_boxes <- c(
  "1. Hepatic-Muscle Partitioning & Acute Channel Flux\nLiver dominates CDO1 (140.6 vs 4.2 TPM; 33.7x) & CSAD,\nwhereas Muscle favors SLC6A6 (20.1 vs 1.5 TPM; 13.5x).\nAcute exercise remodels AQP4/SLC12A2 and transiently\nlowers SLC6A6 mRNA; chronic training effect is heterogeneous.",
  "2. Stature & Filtration Confounding of BIA Lean Mass\nUnivariable BIA-ALM -> Urine Creatinine (+0.065, P=1e-20)\nattenuates by 57% (+0.028, P=0.072) after collider-free\nStanding Height + BMI + Cystatin-C eGFRcys adjustment;\ninverse ALM -> Na+ (-0.037, P=0.026) is not robust to MVMR-Median.",
  "3. Null Germline Baseline MR vs. Untested Acute Effects\nLifelong genetically predicted plasma taurine and strong\nSkin/Blood SLC6A6 cis-eQTLs show no causal effect on\nresting HRV/HRR60 (PP.H1 = 83-98%, PP.H4 < 0.01);\nacute supplementation effects remain to be tested in RCTs."
)

p5_schema <- tibble(Box = factor(schema_boxes, levels = schema_boxes), x = c(1, 2, 3), y = c(1, 1, 1)) |>
  ggplot(aes(x = x, y = y, fill = Box)) +
  geom_tile(width = 0.92, height = 0.80, color = "#1D2939", linewidth = 0.55) +
  geom_text(aes(label = Box), color = "white", fontface = "bold", size = 2.95, lineheight = 1.13) +
  scale_fill_manual(values = c("#3C5488", "#E64B35", "#1D2939")) +
  coord_cartesian(xlim = c(0.45, 3.55), ylim = c(0.48, 1.52)) +
  labs(title = "C   Objective Multi-Omic & STROBE-MR Evidence Synthesis (Separating Null Germline Effects from Acute State Perturbations)") +
  theme_void(base_family = "sans") +
  theme(plot.title = element_text(face = "bold", size = 11.4, margin = margin(b = 4)), legend.position = "none")

fig5 <- (p5_alm | p5_covar) / p5_schema + plot_layout(heights = c(0.62, 0.38), widths = c(1.12, 0.88))
save_pub_fig(fig5, "Figure5_SMM_MVMR_Integrative_Model", 15.0, 9.6)
message("[05_publication_figures v3] Generated all Figures 1-5 in PDF, 600 DPI PNG, and LZW TIFF.")
