# ==============================================================================
# Script: 05_publication_figures.R (v6 Peer-Review Hardened 7-Figure Suite)
# Purpose: Stage 5 - 7 high-density, Nature/Science-grade multi-panel figures
#          (Figures 1-7; 38 coordinated analytical sub-panels) integrating:
#          - 9-organ GTEx v8 + HPA v24 cross-validation & 21-lineage reference
#          - Full-scale 77,293-cell 4-organ Harmony snRNA/scRNA atlas (no cap,
#            all 3 kidney controls, non-circular cardiac CM QC)
#          - edgeR/limma-voom paired exercise kinetics, finite-sample Hedges' g_z,
#            Mean-Z module scoring, and 66-study MetaMEx external replication
#          - MYH7/MYH2 biopsy fibre-ratio partial-correlation rmcorr, 8,845-gene
#            volcano, and dual-database GO-BP/Reactome GSEA
#          - CLSA taurine 2SMR (HRR50 + 80% power MDE), eQTLGen (N=31,684) +
#            GTEx tiered SLC6A6 cis-eQTL MR, and PP.H0..H4 Bayesian colocalization
#          - Symmetric ALM -> Autonomic (HRR50/HRV) & Urinary Solute MVMR with
#            Sanderson MVMR-Qhet, 0%-UKB covariate sensitivity, overlap-adjusted
#            Conditional F, and per 1-SD standardized eGFRcys
#          - Quantitative integrative model + MetaMEx recovery timeline + MR Power
# Style: Flat linear execution (STRICTLY ZERO curly braces)
# Usage: Rscript scripts/05_publication_figures.R            (render all 1-7)
#        Rscript scripts/05_publication_figures.R 1 4        (render subset)
# ==============================================================================

suppressPackageStartupMessages(library(tidyverse))
suppressPackageStartupMessages(library(data.table))
suppressPackageStartupMessages(library(patchwork))
suppressPackageStartupMessages(library(viridis))
suppressPackageStartupMessages(library(ggridges))
suppressPackageStartupMessages(library(ggrepel))
suppressPackageStartupMessages(library(scales))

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

cli_args  <- commandArgs(trailingOnly = TRUE)
figs_todo <- if (length(cli_args) > 0) as.integer(cli_args) else 1:7

# Curated Nature / NPG / Cell Metabolism Palette
COL_NAVY   <- "#1B365D"
COL_RED    <- "#C83E37"
COL_ORANGE <- "#E18727"
COL_TEAL   <- "#008B8B"
COL_BLUE   <- "#2B6CB0"
COL_PLUM   <- "#6B4C9A"
COL_GREEN  <- "#1E8449"
COL_GRAY   <- "#64748B"
COL_LIGHT  <- "#F1F5F9"
COL_BORDER <- "#CBD5E1"

fmt_p <- function(p) ifelse(is.na(p), "NA", ifelse(p < 0.001, sprintf("%.1e", p), sprintf("%.3f", p)))
wrap_text <- function(vec_lines, w = 44) paste(unlist(lapply(vec_lines, function(s) strsplit(stringr::str_wrap(s, width = w), "\n")[[1]])), collapse = "\n")

theme_nature <- theme_classic(base_size = 9.5, base_family = "sans") +
  theme(
    plot.tag          = element_text(face = "bold", size = 13.0, color = "#0F172A"),
    plot.tag.position = "topleft",
    plot.title        = element_text(face = "bold", size = 9.9, color = "#0F172A", hjust = 0, margin = margin(b = 2)),
    plot.subtitle     = element_text(size = 7.9, color = "#475467", hjust = 0, margin = margin(b = 5)),
    axis.title        = element_text(face = "bold", size = 8.7, color = "#0F172A"),
    axis.text         = element_text(color = "#1E293B", size = 7.7),
    axis.line         = element_line(linewidth = 0.38, color = "#1E293B"),
    axis.ticks        = element_line(linewidth = 0.35, color = "#1E293B"),
    strip.background  = element_rect(fill = "#F1F5F9", color = "#CBD5E1", linewidth = 0.32),
    strip.text        = element_text(face = "bold", size = 7.7, color = "#0F172A"),
    legend.position   = "bottom",
    legend.title      = element_text(face = "bold", size = 7.9, color = "#0F172A"),
    legend.text       = element_text(size = 7.4, color = "#1E293B"),
    legend.key.size   = unit(0.34, "cm"),
    plot.margin       = margin(6, 8, 5, 6)
  )

save_nature_fig <- function(plot_obj, stem, w, h) invisible(list(
  ggsave(file.path("03_figures", paste0(stem, ".pdf")),  plot = plot_obj, width = w, height = h, device = "pdf"),
  ggsave(file.path("03_figures", paste0(stem, ".png")),  plot = plot_obj, width = w, height = h, dpi = 600),
  ggsave(file.path("03_figures", paste0(stem, ".tiff")), plot = plot_obj, width = w, height = h, dpi = 600, compression = "lzw"),
  message("[05_publication_figures v6] Rendered: ", stem, sprintf(" (%.1f x %.1f in)", w, h))
))

# ==============================================================================
# LOAD ALL VERIFIED STAGE 01-04 v6 TABLES ONCE
# ==============================================================================
gtex_long   <- fread("01_clean_data/gtex_target_panel_tpm.csv")
hpa_bulk    <- fread("01_clean_data/hpa_target_panel_ntpm.csv")
hpa_sc      <- fread("01_clean_data/hpa_single_cell_type_ntpm.csv")
hpa_conc    <- fread("02_results_tables/Table1B_GTEx_HPA_Concordance.csv")
ratio_tbl   <- fread("02_results_tables/SKM_Ceiling_Transporter_Synthesis_Ratio.csv")
t1_wide     <- fread("02_results_tables/Table1_CrossTissue_Baseline_Abundance.csv")

scrna_umap  <- fread("01_clean_data/scrna_umap_coordinates.csv")
scrna_dot   <- fread("01_clean_data/scrna_celltype_dotplot_data.csv")
scrna_qc    <- fread("02_results_tables/Table_scRNA_QC_CellCounts.csv")
scrna_co    <- fread("02_results_tables/scRNA_Coexpression_Quantification.csv")
ecc_sens    <- fread("02_results_tables/scRNA_Eccrine_WithinStudy_Sensitivity.csv")

paired_long <- fread("01_clean_data/geo_paired_target_long.csv")
within_tbl  <- fread("02_results_tables/GEO_WithinCohort_Paired_Stats.csv")
meta_tbl    <- fread("02_results_tables/Table2_GEO_Paired_Meta_TargetGenes.csv")
meanz_stats <- fread("02_results_tables/Module_MeanZ_Paired_Stats.csv")
metamex_rep <- fread("02_results_tables/Table_MetaMEx_External_Replication.csv")
metamex_tl  <- fread("01_clean_data/metamex_acute_timeline_11genes.csv")
skm_expr    <- fread("01_clean_data/skm_expressed_genes_gt1tpm.csv")

rm_mat      <- fread("02_results_tables/SLC6A6_Coexpression_Matrix.csv")
rm_sens     <- fread("02_results_tables/SLC6A6_Coexpression_Platform_Sensitivity.csv")
rm_fibre    <- fread("02_results_tables/SLC6A6_Coexpression_FibreRatio_Sensitivity.csv")
volc_4h     <- fread("01_clean_data/meta_acute4h_volcano_genes.csv")
gsea_all    <- fread("02_results_tables/GSEA_GO_Reactome_Enrichment.csv")
gsea_targ   <- fread("02_results_tables/GSEA_Osmotic_Ion_Ca2_TargetedAudit.csv")
ridge_df    <- fread("01_clean_data/GSEA_Ridgeline_GeneDist.csv")

mr_tbl      <- fread("02_results_tables/Table3_Univariable_MR_Main_Sensitivity.csv")
mr_ivs      <- fread("02_results_tables/TableS_Taurine_Instrument_SNPs.csv")
mr_scat     <- fread("01_clean_data/mr_scatter_Harmonised_Pairs.csv")
mr_ovlp     <- fread("02_results_tables/MR_Sample_Overlap_Bias_Audit.csv")
cis_inv     <- fread("02_results_tables/Table_SLC6A6_cis_eQTL_Inventory.csv")
cis_mr      <- fread("02_results_tables/Table_SLC6A6_cis_eQTL_MR.csv")
coloc_sum   <- fread("02_results_tables/Coloc_SLC6A6_SLC6A13_Summary.csv")
coloc_reg   <- fread("01_clean_data/coloc_locus_regional_pvals.csv")
mvmr_tbl    <- fread("02_results_tables/MVMR_SMM_UrinarySolutes_Results.csv")

pick_val    <- function(df, col_key, key_val, col_out) df[[col_out]][df[[col_key]] == key_val][1]
n_cells_tot <- format(sum(scrna_qc$PostQC_Cells), big.mark = ",")
n_lineages  <- nrow(scrna_co)

# ==============================================================================
# FIGURE 1: Study Architecture + Systemic Liver-to-Muscle Bulk Atlas & HPA v24
# ==============================================================================
if (1L %in% figs_todo) local(expr = list(
  build = function() list(
    f1_a = local(expr = tibble(
      x = c(1.0, 2.25, 3.5, 4.75),
      y = 1.0,
      Fill = factor(c("Sports Paradoxes", "Tier 1: Organ & Cell Atlas", "Tier 2: Exercise Dynamics", "Tier 3: Human Genetics"),
                    levels = c("Sports Paradoxes", "Tier 1: Organ & Cell Atlas", "Tier 2: Exercise Dynamics", "Tier 3: Human Genetics")),
      Header = c(
        "Three Sports-Science Paradoxes",
        "Tier 1: Bulk & snRNA/scRNA Atlas",
        "Tier 2: Exercise Meta-Transcriptomics",
        "Tier 3: Mendelian Randomization & Coloc"
      ),
      Body = c(
        "1. Oral taurine loading ceiling\n   (7-d 5 g/d fails to load muscle)\n2. Heat sweating & vagal HRR50\n3. Muscular athlete USG/Cr & HRR50",
        sprintf("GTEx v8 (9 organs + Liver ctrl)\nHPA v24 bulk & 21 cell types\n4-organ Harmony snRNA/scRNA\n(%s cells/nuclei; %d lineages)", n_cells_tot, n_lineages),
        "6 paired GEO cohorts (edgeR/voom)\nFinite-sample t Hedges' g_z & Mean-Z\nMetaMEx 66-study external replication\nMYH7/MYH2-adj rmcorr & Dual GSEA",
        "Symmetric Taurine & ALM 2SMR (7 traits)\neQTLGen (N=31,684) + GTEx SLC6A6 cis-MR\nMVMR-Qhet, 0%-UKB & 1-SD eGFRcys\n5-posterior Coloc (PP.H0-PP.H4) & MDE"
      )
    ) |>
      ggplot(aes(x = x, y = y)) +
      geom_segment(data = tibble(x = c(1.56, 2.81, 4.06), xend = c(1.69, 2.94, 4.19), y = 1.0, yend = 1.0),
                   aes(x = x, xend = xend, y = y, yend = yend),
                   arrow = arrow(length = unit(0.18, "cm"), type = "closed"), linewidth = 0.7, color = "#334155") +
      geom_tile(aes(fill = Fill), width = 1.12, height = 0.86, color = "#0F172A", linewidth = 0.45, alpha = 0.96) +
      geom_text(aes(y = 1.29, label = Header), color = "white", fontface = "bold", size = 2.9) +
      geom_text(aes(y = 0.87, label = Body), color = "#F8FAFC", size = 2.4, lineheight = 1.13) +
      scale_fill_manual(values = c("#1B365D", "#008B8B", "#C83E37", "#6B4C9A")) +
      coord_cartesian(xlim = c(0.40, 5.35), ylim = c(0.50, 1.48), clip = "off") +
      labs(tag = "a", title = "Integrative Sports-Physiology x Multi-Omics & Human Genetics Study Architecture") +
      theme_void(base_family = "sans") +
      theme(
        plot.tag = element_text(face = "bold", size = 13.0, color = "#0F172A"),
        plot.tag.position = c(0.005, 0.99),
        plot.title = element_text(face = "bold", size = 10.4, color = "#0F172A", margin = margin(l = 18, b = 3)),
        legend.position = "none"
      )),

    f1_b = local(expr = c(
      "Muscle - Skeletal"                   = "Sk. Muscle",
      "Liver"                               = "Liver (Ctrl)",
      "Heart - Left Ventricle"              = "Heart LV",
      "Heart - Atrial Appendage"            = "Heart Atria",
      "Kidney - Cortex"                     = "Kidney Ctx",
      "Kidney - Medulla"                    = "Kidney Med",
      "Skin - Sun Exposed (Lower leg)"      = "Skin (Sun)",
      "Skin - Not Sun Exposed (Suprapubic)" = "Skin (Non-S)",
      "Whole Blood"                         = "Whole Blood"
    ) |> (function(tmap) local(expr = gtex_long |>
      mutate(
        Tissue_S = factor(recode(Tissue, !!!tmap), levels = unname(tmap)),
        Mod_S = factor(case_when(
          Module == "Taurine_Transport_Synthesis"     ~ "Taurine\nAxis",
          Module == "Osmosensing_Water_Ion_Transport" ~ "Osmolyte &\nChannels",
          TRUE                                        ~ "SR Ca2+ &\nAutonomic"
        ), levels = c("Taurine\nAxis", "Osmolyte &\nChannels", "SR Ca2+ &\nAutonomic")),
        Gene_F = fct_rev(factor(Gene, levels = unique(gtex_long$Gene))),
        Tile_Lbl = ifelse(Median_TPM >= 100, sprintf("%.0f", Median_TPM), ifelse(Median_TPM >= 10, sprintf("%.1f", Median_TPM), ""))
      ) |>
      ggplot(aes(x = Tissue_S, y = Gene_F, fill = Log2_TPM)) +
      geom_tile(color = "white", linewidth = 0.25) +
      geom_text(aes(label = Tile_Lbl, color = Log2_TPM > 5.2), size = 2.05, fontface = "bold", show.legend = FALSE) +
      scale_color_manual(values = c("FALSE" = "#0F172A", "TRUE" = "white")) +
      scale_fill_viridis_c(option = "mako", direction = -1, name = "GTEx log2(TPM+1)",
                           guide = guide_colorbar(barwidth = unit(3.8, "cm"), barheight = unit(0.28, "cm"), title.position = "top", title.hjust = 0.5)) +
      facet_grid(Mod_S ~ ., scales = "free_y", space = "free_y") +
      labs(tag = "b", title = "GTEx v8 Multi-Organ Abundance (9 Tissues incl. Liver)",
           subtitle = "Numeric labels mark high-expression transcripts (>= 10 TPM)", x = NULL, y = NULL) +
      theme_nature +
      theme(axis.text.x = element_text(angle = 40, hjust = 1, size = 7.4),
            axis.text.y = element_text(face = "italic", size = 7.6),
            strip.text.y = element_text(size = 7.2))))()),

    f1_c = local(expr = t1_wide |>
      mutate(
        Mod_S = factor(case_when(
          Module == "Taurine_Transport_Synthesis"     ~ "Taurine\nAxis",
          Module == "Osmosensing_Water_Ion_Transport" ~ "Osmolyte &\nChannels",
          TRUE                                        ~ "SR Ca2+ &\nAutonomic"
        ), levels = c("Taurine\nAxis", "Osmolyte &\nChannels", "SR Ca2+ &\nAutonomic")),
        Gene_F = fct_rev(factor(Gene, levels = unique(gtex_long$Gene)))
      ) |>
      ggplot(aes(x = Tau_Specificity_AllTissues, y = Gene_F, color = Mod_S)) +
      geom_segment(aes(x = 0, xend = Tau_Specificity_AllTissues, y = Gene_F, yend = Gene_F), linewidth = 0.55, alpha = 0.7) +
      geom_point(size = 2.2) +
      geom_text(aes(label = sprintf("%.2f", Tau_Specificity_AllTissues)), hjust = -0.25, size = 2.15, color = "#1E293B") +
      facet_grid(Mod_S ~ ., scales = "free_y", space = "free_y") +
      scale_color_manual(values = c(COL_RED, COL_TEAL, COL_NAVY), guide = "none") +
      scale_x_continuous(limits = c(0, 1.18), breaks = c(0, 0.5, 1.0)) +
      labs(tag = "c", title = "54-Tissue Specificity", subtitle = "Yanai Tau (0 = broad, 1 = specific)", x = "Tau Index", y = NULL) +
      theme_nature +
      theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(), strip.text.y = element_blank(), strip.background = element_blank())),

    f1_d = local(expr = bind_rows(
      t1_wide |>
        transmute(Gene, Atlas = "GTEx v8 (TPM)", Log2_Ratio = log2((`Muscle - Skeletal` + 0.1) / (Liver + 0.1))),
      hpa_bulk |>
        filter(Tissue %in% c("skeletal muscle", "liver")) |>
        select(Gene, Tissue, nTPM) |>
        pivot_wider(names_from = Tissue, values_from = nTPM) |>
        transmute(Gene, Atlas = "HPA v24 (nTPM)", Log2_Ratio = log2((`skeletal muscle` + 0.1) / (liver + 0.1)))
    ) |>
      filter(Gene %in% c("SLC6A6", "SLC6A13", "CSAD", "CDO1", "FMO1", "AQP4", "AQP3", "AQP1", "SLC12A2", "NFAT5", "ATP2A1", "ATP2A2", "RYR1")) |>
      group_by(Gene) |>
      mutate(Mean_R = mean(Log2_Ratio, na.rm = TRUE)) |>
      ungroup() |>
      mutate(Gene = fct_reorder(Gene, Mean_R)) |>
      ggplot(aes(x = Log2_Ratio, y = Gene)) +
      geom_vline(xintercept = 0, linetype = "dashed", color = "#334155", linewidth = 0.45) +
      geom_line(aes(group = Gene), color = "#94A3B8", linewidth = 0.8) +
      geom_point(aes(color = Atlas, shape = Atlas), size = 2.7) +
      annotate("text", x = -0.6, y = 13.5, label = "<- Hepatic Synthesis", size = 2.45, fontface = "bold", color = COL_ORANGE, hjust = 1) +
      annotate("text", x = 0.6, y = 13.5, label = "Muscle Uptake/Ca2+ ->", size = 2.45, fontface = "bold", color = COL_TEAL, hjust = 0) +
      coord_cartesian(xlim = c(-7.2, 12.2), ylim = c(0.5, 14.0), clip = "off") +
      scale_color_manual(values = c("GTEx v8 (TPM)" = COL_NAVY, "HPA v24 (nTPM)" = COL_RED), name = "Atlas") +
      scale_shape_manual(values = c("GTEx v8 (TPM)" = 16, "HPA v24 (nTPM)" = 17), name = "Atlas") +
      labs(tag = "d", title = "Metabolic Partitioning: Muscle vs. Liver",
           subtitle = sprintf("SLC6A6 %.1fx (HPA %.1fx) in muscle; CDO1 %.1fx & CSAD %.1fx in liver",
                              pick_val(ratio_tbl, "Metric", "SKM_to_Liver_SLC6A6_Fold", "Value"),
                              pick_val(ratio_tbl, "Metric", "HPA_SKM_to_Liver_SLC6A6_Fold", "Value"),
                              pick_val(ratio_tbl, "Metric", "Liver_to_SKM_CDO1_Fold", "Value"),
                              pick_val(ratio_tbl, "Metric", "Liver_to_SKM_CSAD_Fold", "Value")),
           x = "log2[(Muscle + 0.1) / (Liver + 0.1)]", y = NULL) +
      theme_nature +
      theme(axis.text.y = element_text(face = "italic", size = 7.9))),

    f1_e = local(expr = c(
      "Muscle - Skeletal"              = "skeletal muscle",
      "Liver"                          = "liver",
      "Heart - Left Ventricle"         = "heart muscle",
      "Kidney - Cortex"                = "kidney",
      "Skin - Sun Exposed (Lower leg)" = "skin"
    ) |> (function(omap) local(expr = gtex_long |>
      filter(Tissue %in% names(omap)) |>
      mutate(HPA_Tissue = recode(Tissue, !!!omap)) |>
      inner_join(hpa_bulk |> select(Gene, HPA_Tissue = Tissue, HPA_Log2 = Log2_nTPM), by = c("Gene", "HPA_Tissue")) |>
      left_join(hpa_conc, by = "HPA_Tissue") |>
      mutate(
        Org_Short = recode(HPA_Tissue, "heart muscle" = "Heart", "kidney" = "Kidney", "liver" = "Liver", "skeletal muscle" = "Sk. Muscle", "skin" = "Skin (Sun)"),
        Facet_Lbl = sprintf("%s (rho=%.3f)", Org_Short, Spearman_Rho),
        Lbl_Gene  = ifelse(Gene %in% c("SLC6A6", "CDO1", "CSAD", "AQP4", "SLC12A2", "ATP2A2", "SLC6A13"), Gene, "")
      ) |>
      ggplot(aes(x = Log2_TPM, y = HPA_Log2)) +
      geom_abline(slope = 1, intercept = 0, linetype = "dotted", color = "#94A3B8", linewidth = 0.4) +
      geom_smooth(method = "lm", se = TRUE, color = COL_BLUE, fill = "#BFDBFE", linewidth = 0.55, alpha = 0.35) +
      geom_point(aes(color = Module), size = 1.9, alpha = 0.9) +
      geom_text_repel(aes(label = Lbl_Gene), size = 2.05, fontface = "italic", max.overlaps = 15, box.padding = 0.16, segment.size = 0.2, color = "#0F172A") +
      facet_wrap(~ Facet_Lbl, nrow = 1) +
      scale_color_manual(
        values = c("Taurine_Transport_Synthesis" = COL_RED, "Osmosensing_Water_Ion_Transport" = COL_TEAL, "Ca2_Handling_Vagal_Autonomic" = COL_NAVY),
        labels = c("Ca2+ / Autonomic", "Osmolyte / Channels", "Taurine Transp / Synth"), name = "Module"
      ) +
      labs(tag = "e", title = "Cross-Atlas Replication: GTEx v8 vs. Human Protein Atlas v24 (5 Shared Organs)",
           subtitle = sprintf("All five organs show strong monotonic concordance (Spearman rho = %.3f to %.3f, all P <= %s)",
                              min(hpa_conc$Spearman_Rho), max(hpa_conc$Spearman_Rho), fmt_p(max(hpa_conc$Spearman_P))),
           x = "GTEx v8 log2(TPM + 1)", y = "HPA v24 log2(nTPM + 1)") +
      theme_nature +
      theme(strip.text = element_text(size = 7.4))))()),

    f1_f = local(expr = hpa_sc |>
      filter(
        Gene %in% c("SLC6A6", "SLC6A13", "CDO1", "CSAD", "NFAT5", "AQP4", "AQP5", "SLC12A2", "ATP2A2", "RYR2"),
        Cell_Type %in% c("myonuclei", "myosatellite cells", "cardiomyocytes", "hepatocytes", "proximal tubule cells",
                         "podocytes", "renal collecting duct principal cells", "basal keratinocytes", "monocytes", "t-cells", "neutrophils")
      ) |>
      mutate(
        CT_Clean = recode(Cell_Type,
          "myonuclei" = "Myonuclei", "myosatellite cells" = "MuSC", "cardiomyocytes" = "Cardiomyocyte",
          "hepatocytes" = "Hepatocyte", "proximal tubule cells" = "Prox. Tubule", "podocytes" = "Podocyte",
          "renal collecting duct principal cells" = "Coll. Duct", "basal keratinocytes" = "Keratinocyte",
          "monocytes" = "Monocyte", "t-cells" = "T-cell", "neutrophils" = "Neutrophil"
        ),
        CT_Clean = factor(CT_Clean, levels = c("Myonuclei", "MuSC", "Cardiomyocyte", "Hepatocyte", "Prox. Tubule",
                                               "Podocyte", "Coll. Duct", "Keratinocyte", "Monocyte", "T-cell", "Neutrophil")),
        Gene_F = fct_rev(factor(Gene, levels = c("SLC6A6", "SLC6A13", "CDO1", "CSAD", "NFAT5", "AQP4", "AQP5", "SLC12A2", "ATP2A2", "RYR2")))
      ) |>
      ggplot(aes(x = CT_Clean, y = Gene_F, fill = Log2_nTPM)) +
      geom_tile(color = "white", linewidth = 0.25) +
      scale_fill_viridis_c(option = "rocket", direction = -1, name = "HPA sc log2(nTPM+1)",
                           guide = guide_colorbar(barwidth = unit(3.4, "cm"), barheight = unit(0.28, "cm"), title.position = "top", title.hjust = 0.5)) +
      labs(tag = "f", title = "HPA v24 Single-Cell Consensus Reference",
           subtitle = "Independent confirmation: myonuclei & CM SLC6A6, hepatocyte CDO1, PT SLC6A13", x = NULL, y = NULL) +
      theme_nature +
      theme(axis.text.x = element_text(angle = 38, hjust = 1, size = 7.3),
            axis.text.y = element_text(face = "italic", size = 7.5)))
  ) |> (function(p) ((p$f1_a) / ((p$f1_b | p$f1_c | p$f1_d) + plot_layout(widths = c(1.62, 0.56, 1.25))) / ((p$f1_e | p$f1_f) + plot_layout(widths = c(1.68, 1.12))) + plot_layout(heights = c(0.62, 1.78, 1.22))) |>
    save_nature_fig("Figure1_StudyDesign_BulkAtlas_CrossValidation", 14.2, 11.6))()
)$build())

# ==============================================================================
# FIGURE 2: Full-Scale 77,293-Cell 4-Organ Harmony snRNA/scRNA Microanatomy
# ==============================================================================
if (2L %in% figs_todo) local(expr = list(
  build = function() list(
    f2_a = local(expr = c(
      "Skeletal_Muscle"    = sprintf("Young Vastus Lateralis snRNA\n(GSE167186; 6 donors; %s nuclei)", format(pick_val(scrna_qc, "Organ", "Skeletal_Muscle", "PostQC_Cells"), big.mark = ",")),
      "Skin_Eccrine_Gland" = sprintf("Harmony Skin & Eccrine scRNA\n(GSE221927+130973; %s cells)", format(pick_val(scrna_qc, "Organ", "Skin_Eccrine_Gland", "PostQC_Cells"), big.mark = ",")),
      "Kidney"             = sprintf("Adult Kidney snRNA (All 3 Ctrls)\n(GSE131882; %s nuclei)", format(pick_val(scrna_qc, "Organ", "Kidney", "PostQC_Cells"), big.mark = ",")),
      "Heart_Myocardium"   = sprintf("Adult Heart scRNA (Non-Circular)\n(GSE109816; %s cells; %s CMs)", format(pick_val(scrna_qc, "Organ", "Heart_Myocardium", "PostQC_Cells"), big.mark = ","), format(pick_val(scrna_co, "Cell_Type", "Cardiomyocyte", "N_Cells"), big.mark = ","))
    ) |> (function(om) local(expr = scrna_umap |>
      mutate(Organ_Lbl = factor(recode(Organ, !!!om), levels = unname(om))) |>
      arrange(SLC6A6_Expr) |>
      (function(ud) local(expr = ud |>
        group_by(Organ_Lbl, Cell_Type) |>
        summarise(UMAP_1 = median(UMAP_1), UMAP_2 = median(UMAP_2), .groups = "drop") |>
        (function(cent) ggplot(ud, aes(x = UMAP_1, y = UMAP_2, color = SLC6A6_Expr)) +
          geom_point(size = 0.26, alpha = 0.80) +
          geom_label_repel(data = cent, aes(label = Cell_Type), color = "#0F172A", fill = alpha("white", 0.88),
                           size = 2.0, fontface = "bold", label.padding = unit(0.11, "lines"), label.size = 0.16,
                           box.padding = 0.22, max.overlaps = 25, segment.size = 0.2, inherit.aes = TRUE) +
          facet_wrap(~ Organ_Lbl, scales = "free", nrow = 1) +
          scale_color_viridis_c(option = "magma", direction = -1, name = "Normalized SLC6A6",
                                guide = guide_colorbar(barwidth = unit(4.0, "cm"), barheight = unit(0.28, "cm"), title.position = "top", title.hjust = 0.5)) +
          labs(tag = "a", title = sprintf("Full-Scale Harmony-Integrated Adult Human snRNA/scRNA Atlas (%s Post-QC Cells/Nuclei; Zero Downsampling)", n_cells_tot),
               x = "Harmony UMAP 1", y = "Harmony UMAP 2") +
          theme_nature +
          theme(strip.text = element_text(size = 7.3)))()))()))()),

    f2_b = local(expr = scrna_umap |>
      filter(Organ == "Skin_Eccrine_Gland", Cell_Type %in% c("Eccrine Secretory Clear/Dark", "Eccrine Ductal", "Eccrine Myoepithelial")) |>
      pivot_longer(cols = c(AQP5_Expr, NFAT5_Expr, SLC6A6_Expr), names_to = "Marker", values_to = "Expr") |>
      mutate(
        Marker = factor(recode(Marker, "AQP5_Expr" = "AQP5 (Secretory)", "NFAT5_Expr" = "NFAT5 (Broad/Ductal)", "SLC6A6_Expr" = "SLC6A6 (Broad/Ductal)"),
                        levels = c("AQP5 (Secretory)", "NFAT5 (Broad/Ductal)", "SLC6A6 (Broad/Ductal)"))
      ) |>
      arrange(Expr) |>
      (function(ed) local(expr = ed |>
        group_by(Marker, Cell_Type) |>
        summarise(UMAP_1 = median(UMAP_1), UMAP_2 = median(UMAP_2), .groups = "drop") |>
        mutate(Short_CT = recode(Cell_Type, "Eccrine Secretory Clear/Dark" = "Secretory", "Eccrine Ductal" = "Ductal", "Eccrine Myoepithelial" = "Myoep.")) |>
        (function(ec) ggplot(ed, aes(x = UMAP_1, y = UMAP_2, color = Expr)) +
          geom_point(size = 0.62, alpha = 0.88) +
          geom_label_repel(data = ec, aes(label = Short_CT), color = "#0F172A", fill = alpha("white", 0.86),
                           size = 2.0, fontface = "bold", label.padding = unit(0.1, "lines"), label.size = 0.15, max.overlaps = 10) +
          facet_wrap(~ Marker, nrow = 1) +
          scale_color_viridis_c(option = "inferno", direction = -1, name = "Normalized Expr",
                                guide = guide_colorbar(barwidth = unit(3.0, "cm"), barheight = unit(0.25, "cm"), title.position = "top", title.hjust = 0.5)) +
          labs(tag = "b", title = "Harmony Eccrine Gland Partitioning (Zoom)",
               subtitle = sprintf("Secretory AQP5 %.1f%% vs SLC6A6 %.1f%% (GSE221927-only %.1f%%; Triple+ %.2f%%)",
                                  pick_val(scrna_co, "Cell_Type", "Eccrine Secretory Clear/Dark", "Pct_AQP5_Pos"),
                                  pick_val(scrna_co, "Cell_Type", "Eccrine Secretory Clear/Dark", "Pct_SLC6A6_Pos"),
                                  pick_val(ecc_sens, "Cell_Type", "Eccrine Secretory Clear/Dark", "Pct_SLC6A6_Pos"),
                                  pick_val(scrna_co, "Cell_Type", "Eccrine Secretory Clear/Dark", "Pct_SLC6A6_AQP5_NFAT5")),
               x = "Harmony UMAP 1", y = "Harmony UMAP 2") +
          theme_nature +
          theme(strip.text = element_text(size = 7.3)))()))()),

    f2_c = local(expr = scrna_co |>
      filter(Cell_Type %in% c("Type I Myonuclei (Slow)", "Type II Myonuclei (Fast)", "Cardiomyocyte")) |>
      transmute(
        Lineage = factor(recode(Cell_Type,
          "Type I Myonuclei (Slow)"  = sprintf("Type I Slow\n(n = %s)", format(N_Cells, big.mark = ",", trim = TRUE)),
          "Type II Myonuclei (Fast)" = sprintf("Type II Fast\n(n = %s)", format(N_Cells, big.mark = ",", trim = TRUE)),
          "Cardiomyocyte"            = sprintf("Cardiomyocyte\n(n = %s)", format(N_Cells, big.mark = ",", trim = TRUE))
        ), levels = c(
          sprintf("Type I Slow\n(n = %s)", format(pick_val(scrna_co, "Cell_Type", "Type I Myonuclei (Slow)", "N_Cells"), big.mark = ",", trim = TRUE)),
          sprintf("Type II Fast\n(n = %s)", format(pick_val(scrna_co, "Cell_Type", "Type II Myonuclei (Fast)", "N_Cells"), big.mark = ",", trim = TRUE)),
          sprintf("Cardiomyocyte\n(n = %s)", format(pick_val(scrna_co, "Cell_Type", "Cardiomyocyte", "N_Cells"), big.mark = ",", trim = TRUE))
        )),
        SLC6A6 = Pct_SLC6A6_Pos, `SLC6A6+ATP2A2` = Pct_SLC6A6_and_ATP2A2, `SLC6A6+NFAT5` = Pct_SLC6A6_and_NFAT5,
        SLC12A2 = Pct_SLC12A2_Pos, ATP2A2 = Pct_ATP2A2_Pos
      ) |>
      pivot_longer(-Lineage, names_to = "Metric", values_to = "Pct") |>
      mutate(Metric = factor(Metric, levels = c("SLC6A6", "SLC6A6+ATP2A2", "SLC6A6+NFAT5", "SLC12A2", "ATP2A2"))) |>
      ggplot(aes(x = Metric, y = Pct, fill = Lineage)) +
      geom_col(position = position_dodge(width = 0.84), width = 0.72, color = "#0F172A", linewidth = 0.25) +
      geom_text(aes(label = sprintf("%.1f%%", Pct)), position = position_dodge(width = 0.84), vjust = -0.35, size = 1.92, fontface = "bold") +
      scale_fill_manual(values = c(COL_TEAL, COL_BLUE, COL_RED), name = NULL) +
      scale_y_continuous(limits = c(0, 114), breaks = seq(0, 100, 25)) +
      labs(tag = "c", title = "Striated Muscle Specialization (Full-Scale)",
           subtitle = sprintf("Type I slow fibres show %.1fx higher SLC6A6+ vs Type II fast (%.1f%% vs %.1f%%)",
                              pick_val(scrna_co, "Cell_Type", "Type I Myonuclei (Slow)", "Pct_SLC6A6_Pos") /
                              pick_val(scrna_co, "Cell_Type", "Type II Myonuclei (Fast)", "Pct_SLC6A6_Pos"),
                              pick_val(scrna_co, "Cell_Type", "Type I Myonuclei (Slow)", "Pct_SLC6A6_Pos"),
                              pick_val(scrna_co, "Cell_Type", "Type II Myonuclei (Fast)", "Pct_SLC6A6_Pos")),
           x = NULL, y = "% Cells / Nuclei Positive") +
      theme_nature +
      theme(axis.text.x = element_text(angle = 20, hjust = 1, size = 7.6), legend.text = element_text(size = 7.0))),

    f2_d = local(expr = scrna_co |>
      filter(Cell_Type %in% c("Eccrine Secretory Clear/Dark", "Eccrine Ductal", "Eccrine Myoepithelial",
                              "Proximal Tubule (PT)", "Podocyte / Glomerular", "Collecting Duct (PC/IC)")) |>
      transmute(
        Lineage = factor(recode(Cell_Type,
          "Eccrine Secretory Clear/Dark" = "Eccrine Secretory",
          "Eccrine Ductal"               = "Eccrine Ductal",
          "Eccrine Myoepithelial"        = "Eccrine Myoep.",
          "Proximal Tubule (PT)"         = "Kidney Prox. Tubule",
          "Podocyte / Glomerular"        = "Kidney Podocyte",
          "Collecting Duct (PC/IC)"      = "Kidney Coll. Duct"
        ), levels = c("Eccrine Secretory", "Eccrine Ductal", "Eccrine Myoep.", "Kidney Prox. Tubule", "Kidney Podocyte", "Kidney Coll. Duct")),
        SLC6A6 = Pct_SLC6A6_Pos, SLC6A13 = Pct_SLC6A13_Pos, NFAT5 = Pct_NFAT5_Pos,
        AQP5 = Pct_AQP5_Pos, SLC12A2 = Pct_SLC12A2_Pos, `Triple+` = Pct_SLC6A6_AQP5_NFAT5
      ) |>
      pivot_longer(-Lineage, names_to = "Marker", values_to = "Pct") |>
      mutate(Marker = factor(Marker, levels = c("SLC6A6", "SLC6A13", "NFAT5", "AQP5", "SLC12A2", "Triple+"))) |>
      ggplot(aes(x = Lineage, y = Pct, fill = Marker)) +
      geom_col(position = position_dodge(width = 0.82), width = 0.74, color = "#0F172A", linewidth = 0.2) +
      scale_fill_manual(values = c(COL_RED, COL_PLUM, COL_ORANGE, COL_BLUE, COL_TEAL, "#1E293B"), name = NULL) +
      scale_y_continuous(limits = c(0, 92), breaks = seq(0, 80, 20)) +
      labs(tag = "d", title = "Eccrine Gland & 3-Control Nephron Zonation",
           subtitle = "Secretory AQP5/NKCC1 vs broad SLC6A6; kidney Podocyte SLC6A6 & PT SLC6A13",
           x = NULL, y = "% Cells / Nuclei Positive") +
      theme_nature +
      theme(axis.text.x = element_text(angle = 26, hjust = 1, size = 7.4), legend.text = element_text(size = 7.3))),

    f2_e = local(expr = scrna_dot |>
      filter(Gene %in% c("SLC6A6", "SLC6A13", "CSAD", "CDO1", "NFAT5", "AQP1", "AQP3", "AQP4", "AQP5", "SLC12A2", "ATP2A1", "ATP2A2", "RYR1", "RYR2")) |>
      mutate(
        Gene = fct_rev(factor(Gene, levels = c("SLC6A6", "SLC6A13", "CSAD", "CDO1", "NFAT5", "AQP1", "AQP3", "AQP4", "AQP5", "SLC12A2", "ATP2A1", "ATP2A2", "RYR1", "RYR2"))),
        Organ_F = factor(recode(Organ,
          "Skeletal_Muscle"    = "Vastus Lateralis (snRNA)",
          "Skin_Eccrine_Gland" = "Harmony Skin & Eccrine (scRNA)",
          "Kidney"             = "3-Control Kidney (snRNA)",
          "Heart_Myocardium"   = "Heart Non-Circular QC (scRNA)"
        ), levels = c("Vastus Lateralis (snRNA)", "Harmony Skin & Eccrine (scRNA)", "3-Control Kidney (snRNA)", "Heart Non-Circular QC (scRNA)")),
        Scaled_C = pmax(-1.5, pmin(2.5, avg.exp.scaled))
      ) |>
      ggplot(aes(x = Cell_Type, y = Gene, size = pct.exp, color = Scaled_C)) +
      geom_point(alpha = 0.94) +
      facet_grid(. ~ Organ_F, scales = "free_x", space = "free_x") +
      scale_size_continuous(range = c(0.6, 5.2), breaks = c(5, 25, 50, 75), name = "% Expressing") +
      scale_color_viridis_c(option = "magma", direction = -1, name = "Scaled Mean Expr",
                            guide = guide_colorbar(barwidth = unit(3.2, "cm"), barheight = unit(0.28, "cm"), title.position = "top", title.hjust = 0.5)) +
      labs(tag = "e", title = sprintf("Cellular Specificity Matrix Across All %d Annotated Adult Human Lineages", n_lineages),
           subtitle = "Displays 14 expressed/marker genes from locked 21-gene panel (7 near-zero autonomic/hepatic/renal-only genes omitted for clarity)",
           x = NULL, y = NULL) +
      theme_nature +
      theme(axis.text.x = element_text(angle = 38, hjust = 1, size = 7.3),
            axis.text.y = element_text(face = "italic", size = 7.8)))
  ) |> (function(p) ((p$f2_a) / ((p$f2_b | p$f2_c | p$f2_d) + plot_layout(widths = c(1.25, 1.05, 1.15))) / (p$f2_e) + plot_layout(heights = c(1.02, 1.08, 1.28))) |>
    save_nature_fig("Figure2_MultiOrgan_snRNA_CellularCompartmentalization", 14.4, 11.8))()
)$build())

# ==============================================================================
# FIGURE 3: Paired Exercise Kinetics, MetaMEx 66-Study Replication & Mean-Z Modules
# ==============================================================================
if (3L %in% figs_todo) local(expr = list(
  build = function() list(
    f3_a = local(expr = paired_long |>
      filter(Gene == "SLC6A6", Role == "POST", !is.na(Delta_From_Pre)) |>
      mutate(
        Group_Panel = factor(case_when(
          Tissue == "Vastus_Lateralis" & Modality_Class == "Aerobic_Endurance" ~ "Vastus Lateralis (Aerobic)",
          Tissue == "Vastus_Lateralis" & Modality_Class == "Resistance_Comparator" ~ "Vastus Lateralis (Resistance)",
          TRUE ~ "Circulating WBC / PBMC"
        ), levels = c("Vastus Lateralis (Aerobic)", "Vastus Lateralis (Resistance)", "Circulating WBC / PBMC")),
        Time_S = factor(recode(Contrast,
          "Acute_Aerobic_1h_vs_PRE"        = "1h Post",
          "Acute_Aerobic_4h_vs_PRE"        = "4h Post",
          "Chronic_Endurance_vs_PRE"       = "8-20wk",
          "Acute_Resistance_1h_vs_PRE"     = "1h Post",
          "Acute_Resistance_4h_vs_PRE"     = "4h Post",
          "Chronic_Resistance_12wk_vs_PRE" = "12wk",
          "Acute_Aerobic_vs_PRE"           = "Acute"
        ), levels = c("1h Post", "4h Post", "Acute", "8-20wk", "12wk")),
        Subj_Key = paste(GSE_ID, Subject_ID, sep = "_")
      ) |>
      ggplot(aes(x = Time_S, y = Delta_From_Pre, fill = Group_Panel)) +
      geom_hline(yintercept = 0, linetype = "dashed", color = "#334155", linewidth = 0.4) +
      geom_line(aes(group = Subj_Key), color = "#94A3B8", alpha = 0.35, linewidth = 0.35) +
      geom_boxplot(width = 0.50, outlier.shape = NA, alpha = 0.72, color = "#0F172A", linewidth = 0.35) +
      geom_point(aes(color = GSE_ID), position = position_jitter(width = 0.11, seed = 42), size = 1.45, alpha = 0.85) +
      facet_grid(. ~ Group_Panel, scales = "free_x", space = "free_x") +
      scale_fill_manual(values = c("#CCFBF1", "#FEE2E2", "#DBEAFE"), guide = "none") +
      scale_color_manual(values = c("GSE107934" = COL_RED, "GSE120862" = COL_ORANGE, "GSE117070" = COL_TEAL,
                                    "GSE28422" = COL_PLUM, "GSE28498" = COL_NAVY, "GSE111552" = COL_BLUE), name = "GEO Cohort") +
      labs(tag = "a", title = "Participant-Level 1:1 Paired SLC6A6 Trajectories (6 Audited Cohorts)",
           subtitle = "Lines track repeated biopsies within subjects; platform-native edgeR/voom & limma-trend",
           x = NULL, y = "Paired Delta log2 Expr (Post - Pre)") +
      theme_nature +
      theme(legend.text = element_text(size = 7.1))),

    f3_b = local(expr = bind_rows(
      tibble(Gene = c("AQP4", "SLC12A2", "SLC6A6", "AQP3"), Time_X = 0, Hedges_g = 0, Hedges_g_Low = 0, Hedges_g_High = 0, FDR_q = 1),
      meta_tbl |>
        filter(Tissue == "Vastus_Lateralis", Gene %in% c("AQP4", "SLC12A2", "SLC6A6", "AQP3"),
               Contrast %in% c("Acute_Aerobic_1h_vs_PRE", "Acute_Aerobic_4h_vs_PRE", "Chronic_Endurance_vs_PRE")) |>
        mutate(Time_X = recode(Contrast, "Acute_Aerobic_1h_vs_PRE" = 1, "Acute_Aerobic_4h_vs_PRE" = 2, "Chronic_Endurance_vs_PRE" = 3)) |>
        select(Gene, Time_X, Hedges_g, Hedges_g_Low, Hedges_g_High, FDR_q)
    ) |>
      mutate(Gene_F = factor(Gene, levels = c("AQP3", "SLC6A6", "SLC12A2", "AQP4")),
             Sig = ifelse(FDR_q < 0.05 & Time_X > 0, "FDR < 0.05", "NS")) |>
      ggplot(aes(x = Time_X, y = Hedges_g, color = Gene_F, fill = Gene_F, group = Gene_F)) +
      geom_hline(yintercept = 0, linetype = "dashed", color = "#334155", linewidth = 0.4) +
      geom_ribbon(aes(ymin = Hedges_g_Low, ymax = Hedges_g_High), alpha = 0.13, color = NA) +
      geom_line(linewidth = 0.95) +
      geom_point(aes(shape = Sig), size = 2.8, stroke = 0.85, fill = "white") +
      scale_x_continuous(breaks = 0:3, labels = c("Pre\n(Baseline)", "1 h\nAcute AE", "4 h\nAcute AE", "8-20 wk\nChronic")) +
      scale_color_manual(values = c("AQP3" = COL_ORANGE, "SLC6A6" = COL_NAVY, "SLC12A2" = COL_PLUM, "AQP4" = COL_RED), name = "Gene") +
      scale_fill_manual(values = c("AQP3" = COL_ORANGE, "SLC6A6" = COL_NAVY, "SLC12A2" = COL_PLUM, "AQP4" = COL_RED), guide = "none") +
      scale_shape_manual(values = c("FDR < 0.05" = 16, "NS" = 21), name = "Finite-t FDR") +
      labs(tag = "b", title = "Scale-Invariant Aerobic Kinetics (Hedges' g_z)",
           subtitle = "Transient 1 h SLC6A6 dip vs strong 1-4 h SLC12A2/AQP4 water brake",
           x = NULL, y = "Paired Hedges' g_z (Finite-Sample t 95% CI)") +
      theme_nature +
      theme(legend.box = "vertical", legend.margin = margin(t = -2))),

    f3_c = local(expr = metamex_rep |>
      filter(Subset == "Strictly_Independent_NonOverlap",
             Modality %in% c("MetaMEx_Acute_Aerobic", "MetaMEx_Acute_Resistance", "MetaMEx_Training_Aerobic")) |>
      mutate(
        Strat_Lbl = factor(recode(Modality,
          "MetaMEx_Acute_Aerobic"    = "Acute Aerobic\n(K=31-35, N=244-281)",
          "MetaMEx_Acute_Resistance" = "Acute Resistance\n(K=12-18, N=94-112)",
          "MetaMEx_Training_Aerobic" = "Chronic Aerobic\n(K=20, N=187)"
        ), levels = c("Acute Aerobic\n(K=31-35, N=244-281)", "Acute Resistance\n(K=12-18, N=94-112)", "Chronic Aerobic\n(K=20, N=187)")),
        Sig = ifelse(FDR_q < 0.05, "HKSJ q < 0.05", "NS"),
        Gene_F = fct_rev(factor(Gene, levels = c("AQP3", "SLC6A6", "SLC12A2", "AQP4", "ATP2A2", "CDO1", "NFAT5", "CSAD", "AQP1", "ATP2A1", "RYR1")))
      ) |>
      ggplot(aes(x = Log2FC_HKSJ, y = Gene_F, color = Strat_Lbl, shape = Sig)) +
      geom_vline(xintercept = 0, linetype = "dashed", color = "#334155", linewidth = 0.4) +
      geom_errorbar(aes(xmin = CI95_Low, xmax = CI95_High), orientation = "y", width = 0.25, position = position_dodge(width = 0.68), linewidth = 0.55) +
      geom_point(position = position_dodge(width = 0.68), size = 2.35, fill = "white", stroke = 0.85) +
      scale_color_manual(values = c(COL_RED, COL_PLUM, COL_TEAL), name = NULL) +
      scale_shape_manual(values = c("HKSJ q < 0.05" = 16, "NS" = 21), name = "MetaMEx FDR") +
      labs(tag = "c", title = "Independent External Replication in MetaMEx (66 Studies)",
           subtitle = "Strictly excludes all 4 discovery GEO cohorts; HKSJ t-distribution confirms SLC6A6/AQP4/SLC12A2/AQP3",
           x = "Independent MetaMEx Pooled log2FC (95% HKSJ CI)", y = NULL) +
      theme_nature +
      theme(axis.text.y = element_text(face = "italic", size = 7.8), legend.box = "vertical", legend.margin = margin(t = -2), legend.text = element_text(size = 7.0))),

    f3_d = local(expr = meanz_stats |>
      filter(Contrast %in% c("Acute_Aerobic_1h_vs_PRE", "Acute_Aerobic_4h_vs_PRE", "Chronic_Endurance_vs_PRE", "Acute_Aerobic_vs_PRE")) |>
      mutate(
        Mod_Lbl = factor(recode(Pathway_Score,
          "SKM_Taurine_Homeostasis"    = "SKM: Taurine Homeostasis",
          "SKM_Osmolyte_Channel_Axis"  = "SKM: Osmolyte/Channel Axis",
          "SKM_SR_Ca2_Handling"        = "SKM: SR Ca2+ Handling (Null)",
          "WBC_Taurine_Axis"           = "WBC/PBMC: Taurine Axis",
          "WBC_Osmotic_Aquaporin_Axis" = "WBC/PBMC: Osmotic/AQP"
        ), levels = rev(c("SKM: Taurine Homeostasis", "SKM: Osmolyte/Channel Axis", "SKM: SR Ca2+ Handling (Null)",
                          "WBC/PBMC: Taurine Axis", "WBC/PBMC: Osmotic/AQP"))),
        C_Lbl = factor(case_when(
          Tissue == "Vastus_Lateralis" & Contrast == "Acute_Aerobic_1h_vs_PRE"  ~ "VL Acute 1h",
          Tissue == "Vastus_Lateralis" & Contrast == "Acute_Aerobic_4h_vs_PRE"  ~ "VL Acute 4h",
          Tissue == "Vastus_Lateralis" & Contrast == "Chronic_Endurance_vs_PRE" ~ "VL Chronic",
          Tissue == "Circulating_Leukocytes" & Contrast == "Acute_Aerobic_vs_PRE" ~ "WBC Acute",
          TRUE ~ "PBMC Chronic"
        ), levels = c("VL Acute 1h", "VL Acute 4h", "VL Chronic", "WBC Acute", "PBMC Chronic")),
        Sig = ifelse(FDR_q < 0.05, "q < 0.05", "NS")
      ) |>
      filter(!is.na(Mod_Lbl)) |>
      ggplot(aes(x = Beta_Score, y = Mod_Lbl, color = C_Lbl, shape = Sig)) +
      geom_vline(xintercept = 0, linetype = "dashed", color = "#334155", linewidth = 0.4) +
      geom_errorbar(aes(xmin = CI95_Low, xmax = CI95_High), orientation = "y", width = 0.22, position = position_dodge(width = 0.68), linewidth = 0.58) +
      geom_point(position = position_dodge(width = 0.68), size = 2.5, fill = "white", stroke = 0.85) +
      scale_color_manual(values = c("VL Acute 1h" = COL_RED, "VL Acute 4h" = COL_ORANGE, "VL Chronic" = COL_TEAL,
                                    "WBC Acute" = COL_NAVY, "PBMC Chronic" = COL_BLUE), name = NULL) +
      scale_shape_manual(values = c("q < 0.05" = 16, "NS" = 21), name = "BH-FDR") +
      labs(tag = "d", title = "Within-Cohort Mean Z-Score Module Shifts",
           subtitle = "Replaces small-set ssGSEA; finite-sample t shows acute SKM/WBC dip vs PBMC training rise",
           x = "Paired Mean Z-Score Shift (95% t-CI)", y = NULL) +
      theme_nature +
      theme(legend.box = "vertical", legend.margin = margin(t = -2), legend.text = element_text(size = 7.1))),

    f3_e = local(expr = meta_tbl |>
      filter(Tissue == "Vastus_Lateralis", Gene %in% skm_expr$Gene,
             Contrast %in% c("Acute_Aerobic_1h_vs_PRE", "Acute_Aerobic_4h_vs_PRE", "Chronic_Endurance_vs_PRE")) |>
      mutate(
        C_Lbl = factor(recode(Contrast,
          "Acute_Aerobic_1h_vs_PRE"  = "Acute Aerobic 1 h (K=2, N=13)",
          "Acute_Aerobic_4h_vs_PRE"  = "Acute Aerobic 4 h (K=2, N=12)",
          "Chronic_Endurance_vs_PRE" = "Chronic Endurance 8-20 wk (K=2, N=48)"
        ), levels = c("Acute Aerobic 1 h (K=2, N=13)", "Acute Aerobic 4 h (K=2, N=12)", "Chronic Endurance 8-20 wk (K=2, N=48)")),
        Sig = ifelse(FDR_q < 0.05, "FDR < 0.05", "NS")
      ) |>
      (function(mdf) local(expr = mdf |>
        group_by(Gene) |>
        summarise(ord = mean(Hedges_g, na.rm = TRUE), .groups = "drop") |>
        arrange(ord) |> pull(Gene) |>
        (function(gord) local(expr = within_tbl |>
          filter(Tissue == "Vastus_Lateralis", Gene %in% skm_expr$Gene,
                 Contrast %in% c("Acute_Aerobic_1h_vs_PRE", "Acute_Aerobic_4h_vs_PRE", "Chronic_Endurance_vs_PRE")) |>
          mutate(
            Gene_F = factor(Gene, levels = gord),
            C_Lbl = factor(recode(Contrast,
              "Acute_Aerobic_1h_vs_PRE"  = "Acute Aerobic 1 h (K=2, N=13)",
              "Acute_Aerobic_4h_vs_PRE"  = "Acute Aerobic 4 h (K=2, N=12)",
              "Chronic_Endurance_vs_PRE" = "Chronic Endurance 8-20 wk (K=2, N=48)"
            ), levels = c("Acute Aerobic 1 h (K=2, N=13)", "Acute Aerobic 4 h (K=2, N=12)", "Chronic Endurance 8-20 wk (K=2, N=48)"))
          ) |>
          (function(wsub) ggplot(mutate(mdf, Gene_F = factor(Gene, levels = gord)), aes(x = Hedges_g, y = Gene_F, color = C_Lbl)) +
            geom_vline(xintercept = 0, linetype = "dashed", color = "#334155", linewidth = 0.42) +
            geom_point(data = wsub, aes(x = pmax(-2.6, pmin(2.6, Hedges_g)), y = Gene_F, group = C_Lbl), shape = 18, size = 1.9, alpha = 0.42,
                       position = position_dodge(width = 0.70), show.legend = FALSE) +
            geom_errorbar(aes(xmin = Hedges_g_Low, xmax = Hedges_g_High), orientation = "y", width = 0.24,
                          position = position_dodge(width = 0.70), linewidth = 0.62) +
            geom_point(aes(shape = Sig), position = position_dodge(width = 0.70), size = 2.7, fill = "white", stroke = 0.85) +
            geom_text(data = filter(mutate(mdf, Gene_F = factor(Gene, levels = gord)), FDR_q < 0.05),
                      aes(x = 1.85, label = sprintf("%s: q=%s (I2=%.0f%%)", ifelse(grepl("1 h", C_Lbl), "1h", ifelse(grepl("4 h", C_Lbl), "4h", "Chr")), fmt_p(FDR_q), I2_Pct)),
                      position = position_dodge(width = 0.72), size = 2.05, fontface = "bold", hjust = 0, show.legend = FALSE) +
            scale_color_manual(values = c(COL_RED, COL_ORANGE, COL_TEAL), name = "Finite-Sample t Synthesis") +
            scale_shape_manual(values = c("FDR < 0.05" = 16, "NS" = 21), name = "BH-FDR (11 Expressed)") +
            coord_cartesian(xlim = c(-2.65, 2.85)) +
            labs(tag = "e", title = "Discovery Two-Cohort Finite-Sample Paired Hedges' g_z Synthesis (11 Expressed Muscle Genes)",
                 subtitle = "Scale-invariant Hedges' g_z with conservative t(df = sum N - K) CIs & FDR strictly across 11 expressed genes (diamonds = cohort values)",
                 x = "Paired Standardized Effect Size (Hedges' g_z, 95% t-CI)", y = NULL) +
            theme_nature +
            theme(axis.text.y = element_text(face = "italic", size = 8.1)))()))()))())
  ) |> (function(p) (((p$f3_a | p$f3_b) + plot_layout(widths = c(1.38, 1.0))) / ((p$f3_c | p$f3_d) + plot_layout(widths = c(1.12, 1.18))) / (p$f3_e) + plot_layout(heights = c(0.98, 1.05, 1.28))) |>
    save_nature_fig("Figure3_PairedExercise_Kinetics_Modality_Leukocytes", 14.4, 12.0))()
)$build())

# ==============================================================================
# FIGURE 4: rmcorr, MYH7/MYH2 Fibre-Ratio Sensitivity, 8,845-Gene Volcano & Dual GSEA
# ==============================================================================
if (4L %in% figs_todo) local(expr = list(
  build = function() list(
    f4_a = local(expr = paired_long |>
      filter(Tissue == "Vastus_Lateralis", Modality_Class == "Aerobic_Endurance", Gene %in% c("SLC6A6", "ATP2A2", "SLC12A2")) |>
      distinct(GSE_ID, Subject_ID, Sample_ID, Gene, .keep_all = TRUE) |>
      group_by(GSE_ID, Gene) |>
      mutate(Z_Val = as.numeric(scale(Log2_Expr))) |>
      ungroup() |>
      select(GSE_ID, Subject_ID, Sample_ID, Gene, Z_Val) |>
      pivot_wider(names_from = Gene, values_from = Z_Val) |>
      mutate(Subj = paste(GSE_ID, Subject_ID, sep = "_")) |>
      pivot_longer(cols = c(ATP2A2, SLC12A2), names_to = "Partner", values_to = "Partner_Z") |>
      filter(!is.na(SLC6A6), !is.na(Partner_Z)) |>
      mutate(
        Partner_Lbl = factor(ifelse(Partner == "ATP2A2",
          sprintf("SLC6A6 vs ATP2A2 (SERCA2)\nr_rm = %.3f, fibre-adj = %.3f",
                  rm_fibre$r_rm_Unadjusted[rm_fibre$Gene2 == "ATP2A2"][1], rm_fibre$r_rm_FibreAdj[rm_fibre$Gene2 == "ATP2A2"][1]),
          sprintf("SLC6A6 vs SLC12A2 (NKCC1)\nr_rm = %.3f, fibre-adj = %.3f",
                  rm_fibre$r_rm_Unadjusted[rm_fibre$Gene2 == "SLC12A2"][1], rm_fibre$r_rm_FibreAdj[rm_fibre$Gene2 == "SLC12A2"][1])
        ))
      ) |>
      ggplot(aes(x = SLC6A6, y = Partner_Z, color = GSE_ID)) +
      geom_line(aes(group = Subj), alpha = 0.25, linewidth = 0.35) +
      geom_point(size = 1.65, alpha = 0.85) +
      geom_smooth(method = "lm", se = TRUE, color = "#0F172A", fill = "#CBD5E1", linewidth = 0.75, alpha = 0.30) +
      facet_wrap(~ Partner_Lbl, nrow = 1) +
      scale_color_manual(values = c("GSE107934" = COL_RED, "GSE120862" = COL_ORANGE, "GSE117070" = COL_TEAL), name = "Cohort") +
      labs(tag = "a", title = "Within-Athlete Repeated-Measures Coupling (rmcorr)",
           subtitle = "120 aerobic biopsies (46 subjects); lines link repeated biopsies within athletes",
           x = "Within-Cohort Standardized SLC6A6 (Z-score)", y = "Partner Gene (Z-score)") +
      theme_nature +
      theme(strip.text = element_text(size = 7.3))),

    f4_b = local(expr = rm_mat |>
      mutate(
        G1 = factor(Gene1, levels = c("SLC6A6", "ATP2A2", "SLC12A2", "CDO1", "NFAT5", "AQP4", "AQP1", "AQP3", "CSAD", "ATP2A1", "RYR1")),
        G2 = fct_rev(factor(Gene2, levels = c("SLC6A6", "ATP2A2", "SLC12A2", "CDO1", "NFAT5", "AQP4", "AQP1", "AQP3", "CSAD", "ATP2A1", "RYR1"))),
        Star = case_when(Gene1 == Gene2 ~ "", FDR_q < 0.001 ~ "***", FDR_q < 0.01 ~ "**", FDR_q < 0.05 ~ "*", TRUE ~ "")
      ) |>
      ggplot(aes(x = G1, y = G2, fill = r_rm)) +
      geom_tile(color = "white", linewidth = 0.3) +
      geom_text(aes(label = ifelse(Gene1 == Gene2, "", sprintf("%.2f%s", r_rm, Star))), size = 1.9, fontface = "bold", color = "#0F172A") +
      scale_fill_gradient2(low = COL_BLUE, mid = "white", high = COL_RED, midpoint = 0, limits = c(-0.75, 0.75), name = "rmcorr r",
                           guide = guide_colorbar(barwidth = unit(3.0, "cm"), barheight = unit(0.24, "cm"), title.position = "top", title.hjust = 0.5)) +
      labs(tag = "b", title = "11x11 Expressed Co-Expression Network",
           subtitle = "Strict GTEx >= 1 TPM filter; *q<0.05, **q<0.01, ***q<0.001", x = NULL, y = NULL) +
      theme_nature +
      theme(axis.text.x = element_text(angle = 40, hjust = 1, face = "italic", size = 7.2),
            axis.text.y = element_text(face = "italic", size = 7.2))),

    f4_c = local(expr = rm_fibre |>
      mutate(Gene_F = fct_reorder(Gene2, r_rm_FibreAdj)) |>
      pivot_longer(cols = c(r_rm_Unadjusted, r_rm_FibreAdj), names_to = "Model", values_to = "r_val") |>
      mutate(
        Model_Lbl = factor(recode(Model, "r_rm_Unadjusted" = "Unadjusted rmcorr", "r_rm_FibreAdj" = "MYH7/MYH2 Fibre-Adjusted"),
                           levels = c("Unadjusted rmcorr", "MYH7/MYH2 Fibre-Adjusted")),
        Sig = ifelse(Model == "r_rm_FibreAdj" & FDR_q_FibreAdj < 0.05, "Adj q < 0.05", ifelse(Model == "r_rm_Unadjusted" & q_Unadjusted < 0.05, "Unadj q < 0.05", "NS"))
      ) |>
      ggplot(aes(x = r_val, y = Gene_F)) +
      geom_vline(xintercept = 0, linetype = "dashed", color = "#334155", linewidth = 0.4) +
      geom_line(aes(group = Gene_F), color = "#94A3B8", linewidth = 0.85) +
      geom_point(aes(color = Model_Lbl, shape = Model_Lbl), size = 2.8) +
      geom_text(data = filter(rm_fibre, FDR_q_FibreAdj < 0.05),
                aes(x = r_rm_FibreAdj + 0.035, y = Gene2, label = sprintf("q=%s", fmt_p(FDR_q_FibreAdj))),
                size = 2.05, fontface = "bold", color = COL_RED, hjust = 0, inherit.aes = FALSE) +
      scale_color_manual(values = c("Unadjusted rmcorr" = COL_NAVY, "MYH7/MYH2 Fibre-Adjusted" = COL_RED), name = NULL) +
      scale_shape_manual(values = c("Unadjusted rmcorr" = 16, "MYH7/MYH2 Fibre-Adjusted" = 17), name = NULL) +
      coord_cartesian(xlim = c(-0.20, 0.72)) +
      labs(tag = "c", title = "Biopsy Fibre-Type Sensitivity (MYH7/MYH2)",
           subtitle = "SLC6A6-ATP2A2 (0.467) & SLC12A2 (0.422) survive biopsy fibre adjustment",
           x = "Within-Subject Partial Correlation (r_rm)", y = NULL) +
      theme_nature +
      theme(axis.text.y = element_text(face = "italic", size = 7.8), legend.text = element_text(size = 7.1))),

    f4_d = local(expr = volc_4h |>
      mutate(
        NegLogP = -log10(pmax(P_Meta, 1e-16)),
        Status = case_when(
          SYMBOL %in% c("AQP4", "SLC12A2", "AQP3", "SLC6A6", "NFAT5", "ATP2A2") ~ "Target Panel",
          FDR_Meta < 0.05 & logFC > 0.4  ~ "Up (FDR < 0.05)",
          FDR_Meta < 0.05 & logFC < -0.4 ~ "Down (FDR < 0.05)",
          TRUE                           ~ "Background"
        ),
        Lbl = ifelse(SYMBOL %in% c("AQP4", "SLC12A2", "AQP3", "SLC6A6", "PPARGC1A", "NR4A3", "NR4A1", "PDK4", "VEGFA", "MYC", "FOS"), SYMBOL, "")
      ) |>
      ggplot(aes(x = logFC, y = NegLogP, color = Status)) +
      geom_vline(xintercept = c(-0.4, 0.4), linetype = "dotted", color = "#94A3B8", linewidth = 0.35) +
      geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "#475467", linewidth = 0.35) +
      geom_point(aes(size = Status == "Target Panel", alpha = Status != "Background")) +
      geom_text_repel(aes(label = Lbl), size = 2.25, fontface = "bold.italic", max.overlaps = Inf, box.padding = 0.25, color = "#0F172A", show.legend = FALSE) +
      scale_color_manual(values = c("Target Panel" = "#0F172A", "Up (FDR < 0.05)" = COL_RED, "Down (FDR < 0.05)" = COL_BLUE, "Background" = "#CBD5E1"), name = NULL) +
      scale_size_manual(values = c("FALSE" = 0.8, "TRUE" = 2.5), guide = "none") +
      scale_alpha_manual(values = c("FALSE" = 0.35, "TRUE" = 0.88), guide = "none") +
      coord_cartesian(xlim = c(-2.6, 3.8)) +
      labs(tag = "d", title = "Transcriptome-Wide 4 h Aerobic Volcano (limma-voom)",
           subtitle = sprintf("%s shared genes (GSE107934+GSE120862); AQP4 & SLC12A2 among top repressed channels", format(nrow(volc_4h), big.mark = ",")),
           x = "Paired 4 h Aerobic log2FC", y = "-log10(Combined P)") +
      theme_nature +
      theme(legend.text = element_text(size = 7.1))),

    f4_e = local(expr = ridge_df |>
      mutate(
        Term_Clean = stringr::str_trunc(Description, 34),
        Term_F = fct_reorder(Term_Clean, NES),
        DB_Lbl = factor(Database, levels = c("GO_BP", "Reactome"))
      ) |>
      ggplot(aes(x = t, y = Term_F, fill = NES)) +
      geom_vline(xintercept = 0, linetype = "dashed", color = "#334155", linewidth = 0.38) +
      geom_density_ridges(scale = 1.65, rel_min_height = 0.02, color = "#1E293B", linewidth = 0.28, alpha = 0.86) +
      facet_grid(DB_Lbl ~ ., scales = "free_y", space = "free_y") +
      scale_fill_gradient2(low = COL_BLUE, mid = "#F8FAFC", high = COL_RED, midpoint = 0, name = "GSEA NES",
                           guide = guide_colorbar(barwidth = unit(3.0, "cm"), barheight = unit(0.24, "cm"), title.position = "top", title.hjust = 0.5)) +
      coord_cartesian(xlim = c(-6, 7)) +
      labs(tag = "e", title = "Dual-Database GO-BP & Reactome GSEA",
           subtitle = "Non-redundant top pathways from 4 h edgeR/voom ranked transcriptome",
           x = "Gene-Level Combined Moderated t-Statistic", y = NULL) +
      theme_nature +
      theme(axis.text.y = element_text(size = 7.1))),

    f4_f = local(expr = gsea_targ |>
      filter(Description %in% c(
        "cellular response to osmotic stress", "response to osmotic stress", "water transport",
        "aquaporin-mediated transport", "striated muscle contraction", "Muscle contraction",
        "ion transmembrane transport", "wound healing", "angiogenesis",
        "vascular endothelial growth factor production", "Cytokine Signaling in Immune system"
      )) |>
      distinct(Description, .keep_all = TRUE) |>
      mutate(
        Desc_S = stringr::str_trunc(recode(Description,
          "cellular response to osmotic stress"           = "Cellular response to osmotic stress",
          "response to osmotic stress"                    = "Response to osmotic stress",
          "aquaporin-mediated transport"                  = "Aquaporin-mediated transport",
          "striated muscle contraction"                   = "Striated muscle contraction",
          "vascular endothelial growth factor production" = "VEGF production",
          "Cytokine Signaling in Immune system"           = "Cytokine signaling (immune)"
        ), 36),
        Desc_S = fct_reorder(Desc_S, NES),
        Cat = case_when(p.adjust < 0.05 ~ "FDR < 0.05", pvalue < 0.05 ~ "Nominal P < 0.05", TRUE ~ "Null (P >= 0.05)")
      ) |>
      ggplot(aes(x = NES, y = Desc_S, color = Cat)) +
      geom_vline(xintercept = 0, linetype = "dashed", color = "#334155", linewidth = 0.4) +
      geom_segment(aes(x = 0, xend = NES, y = Desc_S, yend = Desc_S), linewidth = 0.7) +
      geom_point(aes(size = -log10(pmax(pvalue, 1e-10)))) +
      scale_color_manual(values = c("FDR < 0.05" = COL_RED, "Nominal P < 0.05" = COL_ORANGE, "Null (P >= 0.05)" = COL_GRAY), name = NULL) +
      scale_size_continuous(range = c(2.0, 4.5), guide = "none") +
      labs(tag = "f", title = "Targeted Physiological Pathway Audit",
           subtitle = "Cytokine/ribosome remodeling vs null bulk osmotic-stress sets",
           x = "Normalized Enrichment Score (NES)", y = NULL) +
      theme_nature +
      theme(axis.text.y = element_text(size = 7.2), legend.text = element_text(size = 7.1)))
  ) |> (function(p) (((p$f4_a | p$f4_b | p$f4_c) + plot_layout(widths = c(1.30, 1.05, 1.05))) / ((p$f4_d | p$f4_e | p$f4_f) + plot_layout(widths = c(1.18, 1.25, 1.0))) + plot_layout(heights = c(1.05, 1.25))) |>
    save_nature_fig("Figure4_Coexpression_Volcano_DualGSEA_PathwayMap", 14.4, 11.4))()
)$build())

# ==============================================================================
# FIGURE 5: Taurine 2SMR (HRR50 + Power MDE), eQTLGen (N=31,684) + GTEx cis-MR & Coloc
# ==============================================================================
if (5L %in% figs_todo) local(expr = list(
  build = function() list(
    f5_a = local(expr = c(
      "HRV_lnRMSSD"      = "Resting lnRMSSD",
      "HRV_lnSDNN"       = "Resting lnSDNN",
      "HRV_HF_pvRSA"     = "HF-HRV / pvRSA",
      "PostEx_HRR50"     = "Post-Ex HRR50",
      "Urine_Creatinine" = "Urine Creatinine",
      "Urine_Sodium"     = "Urine Sodium",
      "Urine_Potassium"  = "Urine Potassium"
    ) |> (function(omap) local(expr = mr_tbl |>
      filter(Exposure_Key == "Circulating_Taurine", method %in% c("Inverse variance weighted", "Weighted median", "MR Egger")) |>
      mutate(
        Outcome = factor(recode(outcome, !!!omap), levels = rev(unname(omap))),
        Method = factor(recode(method, "Inverse variance weighted" = "IVW", "Weighted median" = "Weighted Median", "MR Egger" = "MR-Egger"),
                        levels = c("IVW", "Weighted Median", "MR-Egger"))
      ) |>
      (function(d5a) ggplot(d5a, aes(x = b, y = Outcome, color = Method)) +
        geom_rect(data = filter(d5a, Method == "IVW"),
                  aes(xmin = -MDE_80pct_Native, xmax = MDE_80pct_Native, ymin = as.numeric(Outcome) - 0.38, ymax = as.numeric(Outcome) + 0.38),
                  fill = "#E2E8F0", alpha = 0.55, inherit.aes = FALSE) +
        geom_vline(xintercept = 0, linetype = "dashed", color = "#334155", linewidth = 0.4) +
        geom_errorbar(aes(xmin = CI95_Low, xmax = CI95_High), orientation = "y", width = 0.24, position = position_dodge(width = 0.62), linewidth = 0.52) +
        geom_point(position = position_dodge(width = 0.62), size = 2.2) +
        scale_color_manual(values = c("IVW" = COL_NAVY, "Weighted Median" = COL_TEAL, "MR-Egger" = COL_ORANGE), name = "Estimator") +
        coord_cartesian(xlim = c(-0.34, 0.34)) +
        labs(tag = "a", title = "CLSA Plasma Taurine 2SMR (0% UKB Overlap)",
             subtitle = "Shaded bands = 80% power MDE; HRR50 PRESSO global P=0.021 (1 outlier -> P=0.613)",
             x = "Causal Beta per 1-SD Taurine (95% CI)", y = NULL) +
        theme_nature)()))()),

    f5_b = local(expr = mr_scat |>
      filter(Exposure_Key == "Circulating_Taurine", outcome %in% c("HRV_lnRMSSD", "PostEx_HRR50")) |>
      mutate(
        bx = abs(beta.exposure),
        by = ifelse(beta.exposure < 0, -beta.outcome, beta.outcome),
        Out_Lbl = factor(recode(outcome, "HRV_lnRMSSD" = "Resting lnRMSSD (16 SNPs)", "PostEx_HRR50" = "Post-Ex HRR50 (15 SNPs)"),
                         levels = c("Resting lnRMSSD (16 SNPs)", "Post-Ex HRR50 (15 SNPs)"))
      ) |>
      (function(sd) local(expr = mr_tbl |>
        filter(Exposure_Key == "Circulating_Taurine", outcome %in% c("HRV_lnRMSSD", "PostEx_HRR50"),
               method %in% c("Inverse variance weighted", "Weighted median", "MR Egger")) |>
        mutate(
          Out_Lbl = factor(recode(outcome, "HRV_lnRMSSD" = "Resting lnRMSSD (16 SNPs)", "PostEx_HRR50" = "Post-Ex HRR50 (15 SNPs)"),
                           levels = c("Resting lnRMSSD (16 SNPs)", "Post-Ex HRR50 (15 SNPs)")),
          Method = recode(method, "Inverse variance weighted" = "IVW", "Weighted median" = "Weighted Median", "MR Egger" = "MR-Egger"),
          Int = ifelse(method == "MR Egger", Egger_Intercept, 0)
        ) |>
        (function(sl) ggplot(sd, aes(x = bx, y = by)) +
          geom_hline(yintercept = 0, linetype = "dotted", color = "#94A3B8", linewidth = 0.35) +
          geom_errorbar(aes(ymin = by - se.outcome, ymax = by + se.outcome), color = "#94A3B8", width = 0, linewidth = 0.3) +
          geom_errorbar(aes(xmin = bx - se.exposure, xmax = bx + se.exposure), orientation = "y", color = "#94A3B8", width = 0, linewidth = 0.3) +
          geom_point(size = 2.0, color = COL_NAVY, alpha = 0.88) +
          geom_abline(data = sl, aes(intercept = Int, slope = b, color = Method, linetype = Method), linewidth = 0.72) +
          facet_wrap(~ Out_Lbl, nrow = 1) +
          scale_color_manual(values = c("IVW" = COL_RED, "Weighted Median" = COL_TEAL, "MR-Egger" = COL_ORANGE), name = NULL) +
          scale_linetype_manual(values = c("IVW" = "solid", "Weighted Median" = "dashed", "MR-Egger" = "dotdash"), name = NULL) +
          labs(tag = "b", title = "Positive-Oriented SNP Scatter",
               subtitle = "Flat slopes & null Egger intercepts (P = 0.25 & 0.52)",
               x = "SNP-Taurine Effect (Oriented >= 0)", y = "SNP-Outcome Effect") +
          theme_nature)()))()),

    f5_c = local(expr = mr_scat |>
      filter(Exposure_Key == "Circulating_Taurine", outcome == "HRV_lnRMSSD") |>
      left_join(mr_ivs |> select(SNP, LowFreq_MAF_lt5), by = "SNP") |>
      mutate(
        bx = abs(beta.exposure),
        by = ifelse(beta.exposure < 0, -beta.outcome, beta.outcome),
        Wald = by / bx,
        Wald_SE = se.outcome / bx,
        Lo = Wald - 1.96 * Wald_SE,
        Hi = Wald + 1.96 * Wald_SE,
        SNP_F = fct_reorder(SNP, Wald),
        MAF_Grp = ifelse(LowFreq_MAF_lt5, "Low-Freq (MAF < 5%)", "Common (MAF >= 5%)")
      ) |>
      ggplot(aes(x = Wald, y = SNP_F, color = MAF_Grp)) +
      geom_vline(xintercept = 0, linetype = "dashed", color = "#334155", linewidth = 0.4) +
      geom_vline(xintercept = mr_tbl$b[mr_tbl$Exposure_Key == "Circulating_Taurine" & mr_tbl$outcome == "HRV_lnRMSSD" & mr_tbl$method == "Inverse variance weighted"][1],
                 color = COL_RED, linewidth = 0.55) +
      geom_errorbar(aes(xmin = Lo, xmax = Hi), orientation = "y", width = 0.25, linewidth = 0.45) +
      geom_point(size = 2.1) +
      scale_color_manual(values = c("Common (MAF >= 5%)" = COL_NAVY, "Low-Freq (MAF < 5%)" = COL_ORANGE), name = NULL) +
      labs(tag = "c", title = "Per-SNP Audit (16 CLSA IVs, lnRMSSD)",
           subtitle = "10/16 IVs have MAF < 5% (F=19.5-27.0); no outlier",
           x = "Single-SNP Wald Ratio (95% CI)", y = NULL) +
      theme_nature +
      theme(axis.text.y = element_text(size = 6.9), legend.text = element_text(size = 7.1))),

    f5_d = local(expr = c(
      "HRV_lnRMSSD"      = "lnRMSSD",
      "HRV_lnSDNN"       = "lnSDNN",
      "HRV_HF_pvRSA"     = "HF-HRV",
      "PostEx_HRR50"     = "HRR50",
      "Urine_Creatinine" = "Urine Cr",
      "Urine_Sodium"     = "Urine Na+",
      "Urine_Potassium"  = "Urine K+"
    ) |> (function(om) cis_mr |>
      filter(eQTL_Tissue %in% c("Whole_Blood_eQTLGen", "Skin_Sun_Exposed_LowerLeg", "Whole_Blood_GTEx")) |>
      mutate(
        Out_S = factor(recode(Outcome, !!!om), levels = rev(unname(om))),
        Tis_S = factor(recode(eQTL_Tissue,
          "Whole_Blood_eQTLGen"       = "eQTLGen Blood\n(N=31.7k; F=1,063)",
          "Skin_Sun_Exposed_LowerLeg" = "GTEx Skin (Sun)\n(P=2.1e-9; F=37)",
          "Whole_Blood_GTEx"          = "GTEx Whole Blood\n(P=1.1e-7; F=29)"
        ), levels = c("eQTLGen Blood\n(N=31.7k; F=1,063)", "GTEx Skin (Sun)\n(P=2.1e-9; F=37)", "GTEx Whole Blood\n(P=1.1e-7; F=29)")),
        Mode_S = factor(recode(LD_Clump_Mode,
          "Strict_Independent_r2_0.001" = "Strict Indep. (r2<0.001)",
          "LD_Adjusted_Correl_r2_0.1"   = "1000G EUR LD-Adj (r2<0.1)"
        ))
      ) |>
      ggplot(aes(x = Beta_cis_MR, y = Out_S, color = Mode_S)) +
      geom_vline(xintercept = 0, linetype = "dashed", color = "#334155", linewidth = 0.4) +
      geom_errorbar(aes(xmin = CI95_Low, xmax = CI95_High), orientation = "y", width = 0.25, position = position_dodge(width = 0.55), linewidth = 0.52) +
      geom_point(position = position_dodge(width = 0.55), size = 2.0) +
      facet_wrap(~ Tis_S, nrow = 1) +
      scale_color_manual(values = c("Strict Indep. (r2<0.001)" = COL_NAVY, "1000G EUR LD-Adj (r2<0.1)" = COL_PLUM), name = NULL) +
      scale_x_continuous(breaks = c(-0.15, 0, 0.15)) +
      coord_cartesian(xlim = c(-0.22, 0.24)) +
      labs(tag = "d", title = "Primary Strong SLC6A6 cis-eQTL Drug-Target MR",
           subtitle = "52 primary tests (P<5e-6) all null (q >= 0.923); eQTLGen LD-adj uses 14 SNPs (F=174.5)",
           x = "cis-eQTL Causal Beta (95% CI)", y = NULL) +
      theme_nature +
      theme(strip.text = element_text(size = 6.9), panel.spacing = unit(0.55, "lines")))()),

    f5_e = local(expr = coloc_sum |>
      mutate(
        Pair_Lbl = paste0(
          recode(Exposure_Source,
            "eQTLGen_Whole_Blood_eQTL"  = "eQTLGen Blood (N=31k)",
            "GTEx_Skin_SunExposed_eQTL" = "GTEx Skin (Sun)",
            "GTEx_Skin_Suprapubic_eQTL" = "GTEx Skin (Non-S)",
            "GTEx_Whole_Blood_eQTL"     = "GTEx Whole Blood",
            "GTEx_Skeletal_Muscle_eQTL" = "GTEx Sk. Muscle",
            "Plasma_Taurine_CLSA"       = "CLSA Taurine"
          ), " [", Locus_Gene, "] -> ", recode(Outcome, "HRV_lnRMSSD" = "lnRMSSD", "PostEx_HRR50" = "HRR50", "Urine_Creatinine" = "Urine Cr")
        )
      ) |>
      mutate(Pair_Lbl = fct_reorder(Pair_Lbl, PP_H1)) |>
      pivot_longer(cols = c(PP_H0, PP_H1, PP_H2, PP_H3, PP_H4), names_to = "Hyp", values_to = "PP") |>
      mutate(Hyp = factor(Hyp, levels = c("PP_H4", "PP_H3", "PP_H2", "PP_H1", "PP_H0"),
                          labels = c("PP.H4 (Shared)", "PP.H3 (Distinct)", "PP.H2 (Out Only)", "PP.H1 (Exp Only Null)", "PP.H0 (Underpowered)"))) |>
      ggplot(aes(x = PP, y = Pair_Lbl, fill = Hyp)) +
      geom_col(width = 0.72, color = "white", linewidth = 0.2) +
      scale_fill_manual(values = c("PP.H4 (Shared)" = COL_RED, "PP.H3 (Distinct)" = COL_ORANGE, "PP.H2 (Out Only)" = COL_BLUE,
                                   "PP.H1 (Exp Only Null)" = COL_TEAL, "PP.H0 (Underpowered)" = "#CBD5E1"), name = NULL) +
      scale_x_continuous(labels = percent_format(accuracy = 1), expand = c(0.01, 0)) +
      labs(tag = "e", title = "Bayesian Coloc Power Audit (15 Pairs)",
           subtitle = "eQTLGen PP.H1=99.2-99.5% & Skin 93-98%; max PP.H4=0.79%",
           x = "Posterior Probability", y = NULL) +
      theme_nature +
      theme(axis.text.y = element_text(size = 6.7), legend.text = element_text(size = 6.8), legend.box = "horizontal") +
      guides(fill = guide_legend(nrow = 2))),

    f5_f = local(expr = coloc_reg |>
      filter(Locus_Gene == "SLC6A6", Outcome == "HRV_lnRMSSD",
             Exposure_Source %in% c("eQTLGen_Whole_Blood_eQTL", "GTEx_Skin_SunExposed_eQTL", "GTEx_Skeletal_Muscle_eQTL", "Plasma_Taurine_CLSA")) |>
      left_join(coloc_sum |> select(Exposure_Source, Locus_Gene, Outcome, PP_H0, PP_H1, PP_H4), by = c("Exposure_Source", "Locus_Gene", "Outcome")) |>
      mutate(
        NegLogP_Cap = pmin(60, -log10(pmax(P_Exposure, 1e-300))),
        Panel_Lbl = factor(sprintf("%s\n(H0=%.2f, H1=%.2f, H4=%.3f)",
          recode(Exposure_Source,
            "eQTLGen_Whole_Blood_eQTL"  = "eQTLGen Blood (cap 60)",
            "GTEx_Skin_SunExposed_eQTL" = "GTEx Skin (Sun) eQTL",
            "GTEx_Skeletal_Muscle_eQTL" = "GTEx Sk. Muscle eQTL",
            "Plasma_Taurine_CLSA"       = "CLSA Plasma Taurine"
          ), PP_H0, PP_H1, PP_H4),
          levels = c(
            sprintf("eQTLGen Blood (cap 60)\n(H0=%.2f, H1=%.2f, H4=%.3f)",
                    coloc_sum$PP_H0[coloc_sum$Exposure_Source == "eQTLGen_Whole_Blood_eQTL" & coloc_sum$Outcome == "HRV_lnRMSSD"][1],
                    coloc_sum$PP_H1[coloc_sum$Exposure_Source == "eQTLGen_Whole_Blood_eQTL" & coloc_sum$Outcome == "HRV_lnRMSSD"][1],
                    coloc_sum$PP_H4[coloc_sum$Exposure_Source == "eQTLGen_Whole_Blood_eQTL" & coloc_sum$Outcome == "HRV_lnRMSSD"][1]),
            sprintf("GTEx Skin (Sun) eQTL\n(H0=%.2f, H1=%.2f, H4=%.3f)",
                    coloc_sum$PP_H0[coloc_sum$Exposure_Source == "GTEx_Skin_SunExposed_eQTL" & coloc_sum$Outcome == "HRV_lnRMSSD"][1],
                    coloc_sum$PP_H1[coloc_sum$Exposure_Source == "GTEx_Skin_SunExposed_eQTL" & coloc_sum$Outcome == "HRV_lnRMSSD"][1],
                    coloc_sum$PP_H4[coloc_sum$Exposure_Source == "GTEx_Skin_SunExposed_eQTL" & coloc_sum$Outcome == "HRV_lnRMSSD"][1]),
            sprintf("GTEx Sk. Muscle eQTL\n(H0=%.2f, H1=%.2f, H4=%.3f)",
                    coloc_sum$PP_H0[coloc_sum$Exposure_Source == "GTEx_Skeletal_Muscle_eQTL" & coloc_sum$Outcome == "HRV_lnRMSSD"][1],
                    coloc_sum$PP_H1[coloc_sum$Exposure_Source == "GTEx_Skeletal_Muscle_eQTL" & coloc_sum$Outcome == "HRV_lnRMSSD"][1],
                    coloc_sum$PP_H4[coloc_sum$Exposure_Source == "GTEx_Skeletal_Muscle_eQTL" & coloc_sum$Outcome == "HRV_lnRMSSD"][1]),
            sprintf("CLSA Plasma Taurine\n(H0=%.2f, H1=%.2f, H4=%.3f)",
                    coloc_sum$PP_H0[coloc_sum$Exposure_Source == "Plasma_Taurine_CLSA" & coloc_sum$Locus_Gene == "SLC6A6" & coloc_sum$Outcome == "HRV_lnRMSSD"][1],
                    coloc_sum$PP_H1[coloc_sum$Exposure_Source == "Plasma_Taurine_CLSA" & coloc_sum$Locus_Gene == "SLC6A6" & coloc_sum$Outcome == "HRV_lnRMSSD"][1],
                    coloc_sum$PP_H4[coloc_sum$Exposure_Source == "Plasma_Taurine_CLSA" & coloc_sum$Locus_Gene == "SLC6A6" & coloc_sum$Outcome == "HRV_lnRMSSD"][1])
          ))
      ) |>
      ggplot(aes(x = pos / 1e6, y = NegLogP_Cap, color = -log10(pmax(P_Outcome, 1e-10)))) +
      annotate("rect", xmin = 14.402564, xmax = 14.489349, ymin = -Inf, ymax = Inf, fill = "#E0F2FE", alpha = 0.60) +
      geom_hline(yintercept = -log10(5e-8), linetype = "dashed", color = COL_RED, linewidth = 0.35) +
      geom_point(size = 0.95, alpha = 0.82) +
      facet_wrap(~ Panel_Lbl, scales = "free_y", ncol = 2) +
      scale_color_viridis_c(option = "inferno", direction = -1, name = "lnRMSSD -log10(P)",
                            guide = guide_colorbar(barwidth = unit(2.8, "cm"), barheight = unit(0.24, "cm"), title.position = "top", title.hjust = 0.5)) +
      labs(tag = "f", title = "LocusZoom: SLC6A6 +/-100 kb (GRCh38)",
           subtitle = "Blue = SLC6A6 (14.40-14.49 Mb); eQTL peaks flat on HRV",
           x = "Chr3 Position (Mb, GRCh38)", y = "Exposure -log10(P)") +
      theme_nature +
      theme(strip.text = element_text(size = 6.7)))
  ) |> (function(p) (((p$f5_a | p$f5_b | p$f5_c) + plot_layout(widths = c(1.14, 1.12, 0.96))) / ((p$f5_d | p$f5_e | p$f5_f) + plot_layout(widths = c(1.22, 1.05, 1.05))) + plot_layout(heights = c(1.02, 1.24))) |>
    save_nature_fig("Figure5_Taurine_cisEQTL_MR_Coloc_Diagnostics", 14.4, 11.6))()
)$build())

# ==============================================================================
# FIGURE 6: Symmetric ALM -> HRR50/HRV & Urinary MVMR, Qhet, 0%-UKB & 1-SD eGFRcys
# ==============================================================================
if (6L %in% figs_todo) local(expr = list(
  build = function() list(
    f6_a = local(expr = tibble(
      Node = c("Standing\nHeight", "BIA-ALM\n(height^2/Z)", "Serum Cr\n(Muscle)", "eGFRcrea\n(COLLIDER)", "True GFR\n(eGFRcys)", "Urine Cr &\nHRR50"),
      x = c(1.0, 2.5, 3.8, 5.1, 3.8, 5.1),
      y = c(2.6, 2.6, 1.6, 1.6, 0.5, 2.6),
      Fill = c(COL_TEAL, COL_ORANGE, "#94A3B8", COL_RED, COL_BLUE, COL_NAVY)
    ) |>
      ggplot() +
      geom_segment(data = tibble(
        x    = c(1.42, 2.95, 2.80, 4.22, 4.22, 4.22, 1.35),
        xend = c(2.05, 4.68, 3.42, 4.65, 4.72, 4.82, 4.68),
        y    = c(2.60, 2.60, 2.35, 1.60, 0.80, 0.72, 2.92),
        yend = c(2.60, 2.60, 1.85, 1.60, 1.32, 2.25, 2.92),
        Lty  = c("solid", "dashed", "solid", "solid", "solid", "solid", "solid"),
        Col  = c(COL_TEAL, COL_GRAY, COL_RED, COL_RED, COL_RED, COL_BLUE, COL_TEAL)
      ), aes(x = x, xend = xend, y = y, yend = yend, linetype = Lty, color = Col),
         arrow = arrow(length = unit(0.15, "cm"), type = "closed"), linewidth = 0.65, show.legend = FALSE) +
      geom_tile(aes(x = x, y = y, fill = Fill), width = 0.90, height = 0.62, color = "#0F172A", linewidth = 0.4, alpha = 0.95) +
      geom_text(aes(x = x, y = y, label = Node), color = "white", fontface = "bold", size = 2.3, lineheight = 1.05) +
      annotate("text", x = 3.0, y = 3.12, label = "Stature drives BIA-ALM, Urine Cr (+0.035) & HRR50 (-0.151)", size = 2.15, fontface = "bold", color = COL_TEAL) +
      annotate("text", x = 3.8, y = 2.74, label = "Direct ALM attenuates 57-68%", size = 2.1, fontface = "italic", color = COL_GRAY) +
      annotate("text", x = 2.55, y = 1.15, label = "eGFRcrea opens collider bias;\nuse per-SD eGFRcys + Qhet", size = 2.15, fontface = "bold", color = COL_RED) +
      scale_fill_identity() + scale_color_identity() + scale_linetype_identity() +
      coord_cartesian(xlim = c(0.45, 5.65), ylim = c(0.10, 3.30)) +
      labs(tag = "a", title = "Causal DAG: BIA Collinearity & Renal Collider") +
      theme_void(base_family = "sans") +
      theme(plot.tag = element_text(face = "bold", size = 13.0, color = "#0F172A"),
            plot.tag.position = c(0.005, 0.99),
            plot.title = element_text(face = "bold", size = 10.0, color = "#0F172A", margin = margin(l = 16, b = 3)))),

    f6_b = local(expr = mvmr_tbl |>
      filter(Outcome == "Urine_Creatinine", MVMR_Estimator == "MVMR_IVW",
             Model_Spec %in% c("Parsimonious_3Exp_BMI_eGFRcys", "Primary_ColliderFree_eGFRcys", "Parsimonious_3Exp_Height_eGFRcys", "Sensitivity_NoUKB_3Exp", "Sensitivity_Collider_eGFRcrea")) |>
      mutate(
        Mod_S = factor(recode(Model_Spec,
          "Parsimonious_3Exp_BMI_eGFRcys"    = "3-Exp\n(+BMI+Cys)",
          "Primary_ColliderFree_eGFRcys"     = "4-Exp Primary\n(Yengo+Stanz.)",
          "Parsimonious_3Exp_Height_eGFRcys" = "3-Exp\n(+Ht+Cys)",
          "Sensitivity_NoUKB_3Exp"           = "3-Exp 0%-UKB\n(Wood+Pattaro)",
          "Sensitivity_Collider_eGFRcrea"    = "4-Exp Collider\n(eGFRcrea)"
        ), levels = c("3-Exp\n(+BMI+Cys)", "4-Exp Primary\n(Yengo+Stanz.)", "3-Exp\n(+Ht+Cys)", "3-Exp 0%-UKB\n(Wood+Pattaro)", "4-Exp Collider\n(eGFRcrea)")),
        Exp_S = recode(Exposure_Key, "ALM_SMM" = "ALM", "Standing_Height" = "Height", "Standing_Height_NoUKB" = "Height",
                       "eGFRcys" = "eGFRcys", "eGFRcys_NoUKB" = "eGFRcys", "eGFRcrea_Collider" = "eGFRcrea")
      ) |>
      ggplot(aes(x = Mod_S, y = Conditional_F_Adj, fill = Exp_S)) +
      geom_hline(yintercept = 10, linetype = "dashed", color = COL_RED, linewidth = 0.5) +
      geom_col(position = position_dodge(width = 0.78), width = 0.68, color = "#0F172A", linewidth = 0.25) +
      geom_text(aes(label = sprintf("%.1f", Conditional_F_Adj)), position = position_dodge(width = 0.78), vjust = -0.35, size = 1.95, fontface = "bold") +
      scale_fill_manual(values = c("ALM" = COL_ORANGE, "BMI" = COL_PLUM, "Height" = COL_TEAL, "eGFRcys" = COL_BLUE, "eGFRcrea" = COL_RED), name = NULL) +
      scale_y_continuous(limits = c(0, 92)) +
      labs(tag = "b", title = "Overlap-Adjusted Conditional F Diagnostics",
           subtitle = "phenocov_mvmr lifts Primary ALM F 9.8->12.8; 0%-UKB Pattaro eGFRcys F=2.8",
           x = NULL, y = "Overlap-Adjusted Conditional F") +
      theme_nature +
      theme(axis.text.x = element_text(size = 6.8), legend.text = element_text(size = 7.1))),

    f6_c = local(expr = c(
      "HRV_lnRMSSD"      = "lnRMSSD",
      "HRV_lnSDNN"       = "lnSDNN",
      "HRV_HF_pvRSA"     = "HF-HRV",
      "PostEx_HRR50"     = "Post-Ex HRR50",
      "Urine_Creatinine" = "Urine Cr",
      "Urine_Potassium"  = "Urine K+",
      "Urine_Sodium"     = "Urine Na+"
    ) |> (function(om) bind_rows(
      mr_tbl |>
        filter(Exposure_Key == "ALM_SMM", method == "Inverse variance weighted") |>
        transmute(Outcome = factor(recode(outcome, !!!om), levels = rev(unname(om))),
                  Model = "2SMR (Total)", Beta = b, Lo = CI95_Low, Hi = CI95_High, P = pval),
      mvmr_tbl |>
        filter(Model_Spec == "Primary_ColliderFree_eGFRcys", Exposure_Key == "ALM_SMM", MVMR_Estimator == "MVMR_IVW") |>
        transmute(Outcome = factor(recode(Outcome, !!!om), levels = rev(unname(om))),
                  Model = "MVMR-IVW", Beta = Beta_MVMR, Lo = CI95_Low, Hi = CI95_High, P = P_Value),
      mvmr_tbl |>
        filter(Model_Spec == "Primary_ColliderFree_eGFRcys", Exposure_Key == "ALM_SMM", MVMR_Estimator == "MVMR_Qhet") |>
        transmute(Outcome = factor(recode(Outcome, !!!om), levels = rev(unname(om))),
                  Model = "MVMR-Qhet", Beta = Beta_MVMR, Lo = CI95_Low, Hi = CI95_High, P = P_Value)
    ) |>
      mutate(Model = factor(Model, levels = c("2SMR (Total)", "MVMR-IVW", "MVMR-Qhet")),
             Sig = ifelse(P < 0.05, "P < 0.05", "NS")) |>
      ggplot(aes(x = Beta, y = Outcome, color = Model, shape = Sig)) +
      geom_vline(xintercept = 0, linetype = "dashed", color = "#334155", linewidth = 0.4) +
      geom_errorbar(aes(xmin = Lo, xmax = Hi), orientation = "y", width = 0.24, position = position_dodge(width = 0.65), linewidth = 0.52) +
      geom_point(position = position_dodge(width = 0.65), size = 2.25, fill = "white", stroke = 0.85) +
      scale_color_manual(values = c("2SMR (Total)" = COL_ORANGE, "MVMR-IVW" = COL_NAVY, "MVMR-Qhet" = COL_RED), name = NULL) +
      scale_shape_manual(values = c("P < 0.05" = 16, "NS" = 21), guide = "none") +
      labs(tag = "c", title = "Symmetric ALM Matrix: All 7 Outcomes",
           subtitle = "HRR50 (-0.191->-0.061) & Urine Cr attenuate; Na+ persists (-0.041)",
           x = "Causal Beta per 1-SD ALM (95% CI)", y = NULL) +
      theme_nature +
      theme(legend.text = element_text(size = 6.9)))()),

    f6_d = local(expr = bind_rows(
      mr_tbl |>
        filter(Exposure_Key == "ALM_SMM", outcome %in% c("Urine_Creatinine", "Urine_Potassium", "Urine_Sodium"), method == "Inverse variance weighted") |>
        transmute(Outcome = outcome, Model = "1. Univariable IVW", Estimator = "IVW", Beta = b, Lo = CI95_Low, Hi = CI95_High, P = pval),
      mvmr_tbl |>
        filter(Exposure_Key == "ALM_SMM", Outcome %in% c("Urine_Creatinine", "Urine_Potassium", "Urine_Sodium"),
               Model_Spec %in% c("Parsimonious_3Exp_BMI_eGFRcys", "Primary_ColliderFree_eGFRcys", "Parsimonious_3Exp_Height_eGFRcys", "Sensitivity_NoUKB_3Exp", "Sensitivity_Collider_eGFRcrea"),
               MVMR_Estimator %in% c("MVMR_IVW", "MVMR_Median", "MVMR_Egger", "MVMR_Lasso", "MVMR_Qhet")) |>
        transmute(
          Outcome = Outcome,
          Model = recode(Model_Spec,
            "Parsimonious_3Exp_BMI_eGFRcys"    = "2. 3-Exp (+BMI+Cys)",
            "Primary_ColliderFree_eGFRcys"     = "3. 4-Exp Primary (Yengo)",
            "Parsimonious_3Exp_Height_eGFRcys" = "4. 3-Exp (+Ht+Cys)",
            "Sensitivity_NoUKB_3Exp"           = "5. 3-Exp 0%-UKB (Wood)",
            "Sensitivity_Collider_eGFRcrea"    = "6. 4-Exp Collider (crea)"
          ),
          Estimator = recode(MVMR_Estimator, "MVMR_IVW" = "IVW", "MVMR_Median" = "Median", "MVMR_Egger" = "Egger", "MVMR_Lasso" = "Lasso", "MVMR_Qhet" = "Qhet"),
          Beta = Beta_MVMR, Lo = CI95_Low, Hi = CI95_High, P = P_Value
        )
    ) |>
      mutate(
        Out_Lbl = factor(recode(Outcome, "Urine_Creatinine" = "Urinary Creatinine", "Urine_Potassium" = "Urinary Potassium", "Urine_Sodium" = "Urinary Sodium"),
                         levels = c("Urinary Creatinine", "Urinary Potassium", "Urinary Sodium")),
        Model_F = factor(Model, levels = rev(c("1. Univariable IVW", "2. 3-Exp (+BMI+Cys)", "3. 4-Exp Primary (Yengo)",
                                               "4. 3-Exp (+Ht+Cys)", "5. 3-Exp 0%-UKB (Wood)", "6. 4-Exp Collider (crea)"))),
        Est_F = factor(Estimator, levels = c("IVW", "Median", "Egger", "Lasso", "Qhet")),
        Sig = ifelse(P < 0.05, "P < 0.05", "NS")
      ) |>
      ggplot(aes(x = Beta, y = Model_F, color = Est_F, shape = Sig)) +
      geom_vline(xintercept = 0, linetype = "dashed", color = "#334155", linewidth = 0.42) +
      geom_errorbar(aes(xmin = Lo, xmax = Hi), orientation = "y", width = 0.22, position = position_dodge(width = 0.72), linewidth = 0.48) +
      geom_point(position = position_dodge(width = 0.72), size = 2.05, fill = "white", stroke = 0.8) +
      facet_wrap(~ Out_Lbl, nrow = 1, scales = "free_x") +
      scale_color_manual(values = c("IVW" = COL_NAVY, "Median" = COL_TEAL, "Egger" = COL_ORANGE, "Lasso" = COL_PLUM, "Qhet" = COL_RED), name = "Estimator") +
      scale_shape_manual(values = c("P < 0.05" = 16, "NS" = 21), name = "Sig.") +
      scale_x_continuous(n.breaks = 4) +
      labs(tag = "d", title = "Specification Sensitivity: Direct ALM Effect Across 6 Models x 5 Estimators (incl. Qhet & 0%-UKB)",
           subtitle = "Attenuates with high-precision Yengo 2022 Height; re-emerges under lower-precision 0%-UKB Wood/Pattaro (eGFRcys F=2.8) — showing collinearity sensitivity",
           x = "Causal Beta per 1-SD ALM (95% CI)", y = NULL) +
      theme_nature +
      theme(axis.text.y = element_text(size = 7.2), panel.spacing = unit(0.6, "lines"), legend.text = element_text(size = 7.0))),

    f6_e = local(expr = mvmr_tbl |>
      filter(Model_Spec == "Primary_ColliderFree_eGFRcys",
             Outcome %in% c("Urine_Creatinine", "Urine_Potassium", "Urine_Sodium", "PostEx_HRR50"),
             MVMR_Estimator %in% c("MVMR_IVW", "MVMR_Qhet")) |>
      mutate(
        Out_S = factor(recode(Outcome, "Urine_Creatinine" = "Urine Cr", "Urine_Potassium" = "Urine K+", "Urine_Sodium" = "Urine Na+", "PostEx_HRR50" = "Post-Ex HRR50"),
                       levels = c("Urine Cr", "Urine K+", "Urine Na+", "Post-Ex HRR50")),
        Exp_S = factor(recode(Exposure_Key, "ALM_SMM" = "ALM (1-SD)", "Standing_Height" = "Height (1-SD)", "BMI" = "BMI (1-SD)", "eGFRcys" = "eGFRcys (1-SD)"),
                       levels = c("eGFRcys (1-SD)", "BMI (1-SD)", "ALM (1-SD)", "Height (1-SD)")),
        Est_S = recode(MVMR_Estimator, "MVMR_IVW" = "MVMR-IVW", "MVMR_Qhet" = "MVMR-Qhet (Weak-IV Robust)"),
        Sig = ifelse(P_Value < 0.05, "P < 0.05", "NS")
      ) |>
      ggplot(aes(x = Beta_MVMR_PerSD, y = Exp_S, color = Est_S, shape = Sig)) +
      geom_vline(xintercept = 0, linetype = "dashed", color = "#334155", linewidth = 0.4) +
      geom_errorbar(aes(xmin = CI95_Low_PerSD, xmax = CI95_High_PerSD), orientation = "y", width = 0.24, position = position_dodge(width = 0.56), linewidth = 0.55) +
      geom_point(position = position_dodge(width = 0.56), size = 2.25, fill = "white", stroke = 0.85) +
      facet_wrap(~ Out_S, nrow = 1, scales = "free_x") +
      scale_color_manual(values = c("MVMR-IVW" = COL_NAVY, "MVMR-Qhet (Weak-IV Robust)" = COL_RED), name = NULL) +
      scale_shape_manual(values = c("P < 0.05" = 16, "NS" = 21), guide = "none") +
      scale_x_continuous(n.breaks = 4) +
      labs(tag = "e", title = "Harmonized Per 1-SD Covariate Decomposition (Primary 4-Exp Model)",
           subtitle = "eGFRcys scaled to 1-SD (0.228 ln units): Height drives both Urine Cr (+0.035) & HRR50 (-0.152); eGFRcys drives Urine Cr (-0.082)",
           x = "Direct Multivariable Beta per 1-SD Exposure (95% CI)", y = NULL) +
      theme_nature +
      theme(legend.text = element_text(size = 7.2), panel.spacing = unit(0.55, "lines")))
  ) |> (function(p) (((p$f6_a | p$f6_b | p$f6_c) + plot_layout(widths = c(1.18, 1.04, 1.04))) / (p$f6_d) / (p$f6_e) + plot_layout(heights = c(1.02, 1.18, 0.96))) |>
    save_nature_fig("Figure6_MVMR_StatureCollinearity_RenalCollider_Dissection", 14.4, 12.2))()
)$build())

# ==============================================================================
# FIGURE 7: Quantitative Multi-Organ Model, Scorecard, MetaMEx Timeline & MR Power
# (Replaces text cards with quantitative MetaMEx kinetics + Brion 80% Power MDE!)
# ==============================================================================
if (7L %in% figs_todo) local(expr = list(
  build = function() list(
    f7_a = local(expr = tibble(
      x = c(1.0, 2.55, 4.10, 5.65),
      y = 1.0,
      Fill = c("#B45309", "#0F766E", "#1D4ED8", "#7C3AED"),
      Title = c(
        "1. LIVER (Biosynthesis Hub)",
        "2. SKELETAL MUSCLE (Type I Sink)",
        "3. ECCRINE SWEAT GLAND (Zonated)",
        "4. HEART, KIDNEY & GENETICS"
      ),
      Body = c(
        wrap_text(c(
          sprintf("Canonical taurine synthesis: CDO1 %.1fx (HPA %.1fx) & CSAD %.1fx above muscle.",
                  pick_val(ratio_tbl, "Metric", "Liver_to_SKM_CDO1_Fold", "Value"),
                  pick_val(ratio_tbl, "Metric", "HPA_Liver_to_SKM_CDO1_Fold", "Value"),
                  pick_val(ratio_tbl, "Metric", "Liver_to_SKM_CSAD_Fold", "Value")),
          "Hepatocytes express CDO1 at 232.7 nTPM, supplying circulating taurine to peripheral organs."
        ), 36),
        wrap_text(c(
          sprintf("28,401 young nuclei: SLC6A6 %.1fx higher in Type I slow (%.1f%%) vs Type II fast (%.1f%%) myonuclei.",
                  pick_val(scrna_co, "Cell_Type", "Type I Myonuclei (Slow)", "Pct_SLC6A6_Pos") /
                  pick_val(scrna_co, "Cell_Type", "Type II Myonuclei (Fast)", "Pct_SLC6A6_Pos"),
                  pick_val(scrna_co, "Cell_Type", "Type I Myonuclei (Slow)", "Pct_SLC6A6_Pos"),
                  pick_val(scrna_co, "Cell_Type", "Type II Myonuclei (Fast)", "Pct_SLC6A6_Pos")),
          sprintf("SLC6A6-ATP2A2 rmcorr survives MYH7/MYH2 adjustment (r=%.3f, q=%s).",
                  rm_fibre$r_rm_FibreAdj[rm_fibre$Gene2 == "ATP2A2"][1], fmt_p(rm_fibre$FDR_q_FibreAdj[rm_fibre$Gene2 == "ATP2A2"][1])),
          "MetaMEx (K=35): transient 0-3 h SLC6A6 dip (-0.39) & AQP4/NKCC1 water brake."
        ), 36),
        wrap_text(c(
          sprintf("Harmony 25,718 cells: secretory AQP5 %.1f%% vs SLC6A6 %.1f%% (GSE221927-only %.1f%%; Triple+ %.2f%%).",
                  pick_val(scrna_co, "Cell_Type", "Eccrine Secretory Clear/Dark", "Pct_AQP5_Pos"),
                  pick_val(scrna_co, "Cell_Type", "Eccrine Secretory Clear/Dark", "Pct_SLC6A6_Pos"),
                  pick_val(ecc_sens, "Cell_Type", "Eccrine Secretory Clear/Dark", "Pct_SLC6A6_Pos"),
                  pick_val(scrna_co, "Cell_Type", "Eccrine Secretory Clear/Dark", "Pct_SLC6A6_AQP5_NFAT5")),
          sprintf("Ductal SLC6A6 (%.1f%%) & NFAT5 (%.1f%%) partition away from secretory AQP5.",
                  pick_val(scrna_co, "Cell_Type", "Eccrine Ductal", "Pct_SLC6A6_Pos"),
                  pick_val(scrna_co, "Cell_Type", "Eccrine Ductal", "Pct_NFAT5_Pos"))
        ), 36),
        wrap_text(c(
          sprintf("Heart: 4,822 non-circular CMs; 3-ctrl Kidney: 14,880 nuclei (Podocyte SLC6A6 %.1f%%).",
                  pick_val(scrna_co, "Cell_Type", "Podocyte / Glomerular", "Pct_SLC6A6_Pos")),
          "eQTLGen (N=31,684; PP.H1=99.2-99.5%) & CLSA 2SMR null on resting HRV/HRR50/urine.",
          "Stature drives both HRR50 (-0.152) & Urine Cr (+0.035) in primary MVMR-Qhet."
        ), 36)
      )
    ) |>
      ggplot(aes(x = x, y = y)) +
      geom_segment(data = tibble(x = c(1.70, 3.25, 4.80), xend = c(1.85, 3.40, 4.95), y = 1.0, yend = 1.0),
                   aes(x = x, xend = xend, y = y, yend = yend),
                   arrow = arrow(length = unit(0.18, "cm"), type = "closed"), linewidth = 0.7, color = "#334155") +
      geom_tile(aes(fill = Fill), width = 1.38, height = 0.88, color = "#0F172A", linewidth = 0.45, alpha = 0.94) +
      geom_text(aes(y = 1.33, label = Title), color = "white", fontface = "bold", size = 2.8) +
      geom_text(aes(y = 0.87, label = Body), color = "#F8FAFC", size = 2.22, lineheight = 1.13) +
      scale_fill_identity() +
      coord_cartesian(xlim = c(0.25, 6.40), ylim = c(0.50, 1.48), clip = "off") +
      labs(tag = "a", title = "Integrative Multi-Organ Human Exercise-Taurine-Hydration Physiological Circuit") +
      theme_void(base_family = "sans") +
      theme(plot.tag = element_text(face = "bold", size = 13.0, color = "#0F172A"),
            plot.tag.position = c(0.005, 0.99),
            plot.title = element_text(face = "bold", size = 10.5, color = "#0F172A", margin = margin(l = 16, b = 3)))),

    f7_b = local(expr = tibble(
      Hypothesis = factor(c(
        "H1. Hepatic synthesis -> Type I muscle SLC6A6",
        "H2. SLC6A6-ATP2A2 coupling (MYH7/MYH2-adj)",
        "H3. Acute SLC6A6 dip + AQP4/NKCC1 water brake",
        "H4. Sweat secretory SLC6A6+AQP5 co-localization",
        "H5. Germline taurine / eQTLGen SLC6A6 -> HRV/HRR50",
        "H6. BIA-ALM -> Urine Cr & HRR50 (vs Stature/eGFRcys)"
      ), levels = rev(c(
        "H1. Hepatic synthesis -> Type I muscle SLC6A6",
        "H2. SLC6A6-ATP2A2 coupling (MYH7/MYH2-adj)",
        "H3. Acute SLC6A6 dip + AQP4/NKCC1 water brake",
        "H4. Sweat secretory SLC6A6+AQP5 co-localization",
        "H5. Germline taurine / eQTLGen SLC6A6 -> HRV/HRR50",
        "H6. BIA-ALM -> Urine Cr & HRR50 (vs Stature/eGFRcys)"
      ))),
      Bulk_Atlas     = c("Confirmed", "Confirmed", "N/A",       "Refined",  "N/A",             "N/A"),
      snRNA_scRNA    = c("Confirmed", "Confirmed", "N/A",       "Refuted",  "Refined",         "N/A"),
      Exercise_Meta  = c("N/A",       "Confirmed", "Replicated","N/A",      "N/A",             "N/A"),
      Human_Genetics = c("N/A",       "N/A",       "N/A",       "N/A",      "Null (Power Cal.)", "Collinear / Sens.")
    ) |>
      pivot_longer(cols = c(Bulk_Atlas, snRNA_scRNA, Exercise_Meta, Human_Genetics), names_to = "Tier", values_to = "Status") |>
      mutate(Tier_Lbl = factor(recode(Tier, "Bulk_Atlas" = "Bulk\nAtlas", "snRNA_scRNA" = "Harmony\nsn/scRNA", "Exercise_Meta" = "GEO +\nMetaMEx", "Human_Genetics" = "MR /\nColoc"),
                               levels = c("Bulk\nAtlas", "Harmony\nsn/scRNA", "GEO +\nMetaMEx", "MR /\nColoc"))) |>
      ggplot(aes(x = Tier_Lbl, y = Hypothesis, fill = Status)) +
      geom_tile(color = "white", linewidth = 0.7) +
      geom_text(aes(label = ifelse(Status == "N/A", "-", Status)), size = 2.25, fontface = "bold", color = "#0F172A") +
      scale_fill_manual(values = c("Confirmed" = "#86EFAC", "Replicated" = "#4ADE80", "Refined" = "#FDE68A", "Refuted" = "#FCA5A5",
                                   "Null (Power Cal.)" = "#CBD5E1", "Collinear / Sens." = "#FDBA74", "N/A" = "#F8FAFC"), name = NULL) +
      labs(tag = "b", title = "Cross-Tier Evidence Synthesis Scorecard",
           subtitle = "Transparent grading across 4 orthogonal analytical tiers",
           x = NULL, y = NULL) +
      theme_nature +
      theme(axis.text.y = element_text(size = 7.3, face = "bold"), legend.text = element_text(size = 6.7)) +
      guides(fill = guide_legend(nrow = 2))),

    f7_c = local(expr = bind_rows(
      tibble(Gene = c("SLC6A6", "AQP4", "SLC12A2", "AQP3"), Time_X = 0, LFC = 0, Lo = 0, Hi = 0, P = 1),
      metamex_tl |>
        filter(SYMBOL %in% c("SLC6A6", "AQP4", "SLC12A2", "AQP3")) |>
        transmute(Gene = SYMBOL, Time_X = 1, LFC = TTest.0_1.logFC, Lo = TTest.0_1.logFC - 1.96 * SEM.0_1h, Hi = TTest.0_1.logFC + 1.96 * SEM.0_1h, P = TTest.0_1.P.Value),
      metamex_tl |>
        filter(SYMBOL %in% c("SLC6A6", "AQP4", "SLC12A2", "AQP3")) |>
        transmute(Gene = SYMBOL, Time_X = 2, LFC = TTest.2_3.logFC, Lo = TTest.2_3.logFC - 1.96 * SEM.2_3h, Hi = TTest.2_3.logFC + 1.96 * SEM.2_3h, P = TTest.2_3.P.Value),
      metamex_tl |>
        filter(SYMBOL %in% c("SLC6A6", "AQP4", "SLC12A2", "AQP3")) |>
        transmute(Gene = SYMBOL, Time_X = 3, LFC = TTest.4_6.logFC, Lo = TTest.4_6.logFC - 1.96 * SEM.4_6h, Hi = TTest.4_6.logFC + 1.96 * SEM.4_6h, P = TTest.4_6.P.Value),
      metamex_rep |>
        filter(Subset == "Strictly_Independent_NonOverlap", Modality == "MetaMEx_Training_Aerobic", Gene %in% c("SLC6A6", "AQP4", "SLC12A2", "AQP3")) |>
        transmute(Gene, Time_X = 4, LFC = Log2FC_HKSJ, Lo = CI95_Low, Hi = CI95_High, P = P_HKSJ)
    ) |>
      mutate(Gene_F = factor(Gene, levels = c("AQP3", "SLC6A6", "SLC12A2", "AQP4")),
             Sig = ifelse(P < 0.05 & Time_X > 0, "P < 0.05", "NS")) |>
      ggplot(aes(x = Time_X, y = LFC, color = Gene_F, fill = Gene_F, group = Gene_F)) +
      geom_hline(yintercept = 0, linetype = "dashed", color = "#334155", linewidth = 0.4) +
      geom_ribbon(aes(ymin = Lo, ymax = Hi), alpha = 0.13, color = NA) +
      geom_line(linewidth = 0.9) +
      geom_point(aes(shape = Sig), size = 2.6, fill = "white", stroke = 0.85) +
      scale_x_continuous(breaks = 0:4, labels = c("Pre", "0-1 h", "2-3 h", "4-6 h", "Chronic")) +
      scale_color_manual(values = c("AQP3" = COL_ORANGE, "SLC6A6" = COL_NAVY, "SLC12A2" = COL_PLUM, "AQP4" = COL_RED), name = NULL) +
      scale_fill_manual(values = c("AQP3" = COL_ORANGE, "SLC6A6" = COL_NAVY, "SLC12A2" = COL_PLUM, "AQP4" = COL_RED), guide = "none") +
      scale_shape_manual(values = c("P < 0.05" = 16, "NS" = 21), guide = "none") +
      labs(tag = "c", title = "MetaMEx 66-Study Recovery Timeline",
           subtitle = "SLC6A6 dips 0-3 h (-0.39) & fully resets by 4-6 h (+0.035) & chronic (-0.017)",
           x = "Post-Aerobic Exercise Window", y = "MetaMEx Pooled log2FC (95% CI)") +
      theme_nature +
      theme(legend.text = element_text(size = 7.2))),

    f7_d = local(expr = c(
      "HRV_lnRMSSD"      = "lnRMSSD",
      "HRV_lnSDNN"       = "lnSDNN",
      "HRV_HF_pvRSA"     = "HF-HRV",
      "PostEx_HRR50"     = "HRR50",
      "Urine_Creatinine" = "Urine Cr",
      "Urine_Sodium"     = "Urine Na+",
      "Urine_Potassium"  = "Urine K+"
    ) |> (function(om) bind_rows(
      mr_tbl |>
        filter(Exposure_Key == "Circulating_Taurine", method == "Inverse variance weighted") |>
        transmute(Outcome = factor(recode(outcome, !!!om), levels = rev(unname(om))),
                  Instrument = "CLSA Plasma Taurine (16 SNPs)", MDE_SD = MDE_80pct_SD),
      cis_mr |>
        filter(LD_Clump_Mode == "LD_Adjusted_Correl_r2_0.1", eQTL_Tissue == "Whole_Blood_eQTLGen") |>
        transmute(Outcome = factor(recode(Outcome, !!!om), levels = rev(unname(om))),
                  Instrument = "eQTLGen SLC6A6 LD-Adj (14 SNPs)", MDE_SD = MDE_80pct_SD),
      cis_mr |>
        filter(LD_Clump_Mode == "Strict_Independent_r2_0.001", eQTL_Tissue == "Skin_Sun_Exposed_LowerLeg") |>
        transmute(Outcome = factor(recode(Outcome, !!!om), levels = rev(unname(om))),
                  Instrument = "GTEx Skin SLC6A6 (Lead SNP)", MDE_SD = MDE_80pct_SD),
      mr_tbl |>
        filter(Exposure_Key == "ALM_SMM", method == "Inverse variance weighted") |>
        transmute(Outcome = factor(recode(outcome, !!!om), levels = rev(unname(om))),
                  Instrument = "UKB ALM_SMM (578-651 SNPs)", MDE_SD = MDE_80pct_SD)
    ) |>
      mutate(Instrument = factor(Instrument, levels = c("CLSA Plasma Taurine (16 SNPs)", "eQTLGen SLC6A6 LD-Adj (14 SNPs)", "GTEx Skin SLC6A6 (Lead SNP)", "UKB ALM_SMM (578-651 SNPs)"))) |>
      ggplot(aes(x = MDE_SD, y = Outcome, color = Instrument, shape = Instrument)) +
      geom_vline(xintercept = c(0.05, 0.10), linetype = "dotted", color = "#94A3B8", linewidth = 0.4) +
      geom_linerange(aes(xmin = 0, xmax = MDE_SD), orientation = "y", position = position_dodge(width = 0.62), linewidth = 0.52, alpha = 0.65) +
      geom_point(position = position_dodge(width = 0.62), size = 2.4) +
      scale_color_manual(values = c(COL_ORANGE, COL_RED, COL_PLUM, COL_TEAL), name = NULL) +
      scale_shape_manual(values = c(16, 17, 15, 18), name = NULL) +
      labs(tag = "d", title = "80% Statistical Power MDE Calibration",
           subtitle = "Brion (2013) 80% power |Beta|; <0.03 SD for urine/HRR50",
           x = "80% Power MDE (SD Outcome per SD Exposure)", y = NULL) +
      theme_nature +
      theme(legend.text = element_text(size = 6.7)) +
      guides(color = guide_legend(nrow = 2), shape = guide_legend(nrow = 2)))())
  ) |> (function(p) (free(p$f7_a) / ((p$f7_b | p$f7_c | p$f7_d) + plot_layout(widths = c(1.18, 0.96, 1.02))) + plot_layout(heights = c(0.86, 1.32))) |>
    save_nature_fig("Figure7_Integrative_SportsPhysiology_TranslationalModel", 14.6, 10.6))()
)$build())

message("[05_publication_figures v6] Completed Nature/Science 7-Figure suite for indices: ", paste(figs_todo, collapse = ","))
