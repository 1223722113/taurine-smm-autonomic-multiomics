# ==============================================================================
# Script: 01_gtex_hpa_baseline.R (v3 Peer-Review Audited)
# Purpose: Stage 1A - Cross-tissue baseline atlas (GTEx v8 & HPA + Liver positive
#          control + HPA Single-Cell Type reference) of SLC6A6, taurine synthesis,
#          osmosensing/AQPs, and cardiac vagal/Ca2+ panel
# Style: Flat linear execution (ZERO curly braces)
# ==============================================================================

suppressPackageStartupMessages(library(tidyverse))
suppressPackageStartupMessages(library(data.table))
suppressPackageStartupMessages(library(R.utils))

# 1. Lock the 21-gene functional panel along the Muscle-Liver-Skin/Kidney-Heart axis
gene_panel <- tibble(
  Gene = c(
    "SLC6A6", "SLC6A13", "CSAD", "CDO1", "FMO1",
    "NFAT5", "AQP1", "AQP2", "AQP3", "AQP4", "AQP5", "SLC12A1", "SLC12A2",
    "ATP2A1", "ATP2A2", "RYR1", "RYR2", "CHRM2", "ADRB1", "KCNJ3", "KCNJ5"
  ),
  Module = c(
    rep("Taurine_Transport_Synthesis", 5),
    rep("Osmosensing_Water_Ion_Transport", 8),
    rep("Ca2_Handling_Vagal_Autonomic", 8)
  )
)
fwrite(gene_panel, "01_clean_data/locked_21gene_panel.csv")

# 2. Download GTEx v8 median tissue TPM, HPA consensus tissue nTPM & HPA Single-Cell Type nTPM
gtex_url  <- "https://storage.googleapis.com/adult-gtex/bulk-gex/v8/rna-seq/GTEx_Analysis_2017-06-05_v8_RNASeQCv1.1.9_gene_median_tpm.gct.gz"
gtex_dest <- "00_raw_data/gtex_hpa/GTEx_v8_gene_median_tpm.gct.gz"
if (!file.exists(gtex_dest) || file.info(gtex_dest)$size < 1e5) tryCatch(download.file(gtex_url, gtex_dest, mode = "wb"), error = function(e) stop("GTEx download failed: ", conditionMessage(e)))

hpa_url   <- "https://www.proteinatlas.org/download/tsv/rna_tissue_consensus.tsv.zip"
hpa_zip   <- "00_raw_data/gtex_hpa/rna_tissue_consensus.tsv.zip"
hpa_tsv   <- "00_raw_data/gtex_hpa/rna_tissue_consensus.tsv"
if (!file.exists(hpa_zip) || file.info(hpa_zip)$size < 1e4) tryCatch(download.file(hpa_url, hpa_zip, mode = "wb"), error = function(e) stop("HPA download failed: ", conditionMessage(e)))
if (!file.exists(hpa_tsv)) unzip(hpa_zip, exdir = "00_raw_data/gtex_hpa")

hpa_sc_url <- "https://www.proteinatlas.org/download/tsv/rna_single_cell_type.tsv.zip"
hpa_sc_zip <- "00_raw_data/gtex_hpa/rna_single_cell_type.tsv.zip"
hpa_sc_tsv <- "00_raw_data/gtex_hpa/rna_single_cell_type.tsv"
if (!file.exists(hpa_sc_zip) || file.info(hpa_sc_zip)$size < 1e4) tryCatch(download.file(hpa_sc_url, hpa_sc_zip, mode = "wb"), error = function(e) message("HPA single-cell zip warning: ", conditionMessage(e)))
if (file.exists(hpa_sc_zip) && !file.exists(hpa_sc_tsv)) unzip(hpa_sc_zip, exdir = "00_raw_data/gtex_hpa")

# 3. Parse GTEx v8 GCT matrix (including Liver as canonical taurine-synthesis positive control)
gtex_raw <- fread(gtex_dest, skip = 2)
colnames(gtex_raw)[1:2] <- c("Ensembl_ID", "Gene")
tissue_cols_all <- setdiff(colnames(gtex_raw), c("Ensembl_ID", "Gene"))

calc_tau_row <- function(x) ifelse(max(log2(as.numeric(x) + 1), na.rm = TRUE) <= 0, NA_real_, sum(1 - (log2(as.numeric(x) + 1) / max(log2(as.numeric(x) + 1), na.rm = TRUE)), na.rm = TRUE) / (sum(!is.na(x)) - 1))

gtex_panel <- gtex_raw |>
  filter(Gene %in% gene_panel$Gene) |>
  group_by(Gene) |>
  summarise(across(all_of(tissue_cols_all), function(v) max(as.numeric(v), na.rm = TRUE)), .groups = "drop")

gtex_panel$Tau_Specificity_AllTissues <- apply(as.matrix(gtex_panel[, tissue_cols_all]), 1, calc_tau_row)

target_gtex_tissues <- c(
  "Muscle - Skeletal",
  "Liver",
  "Heart - Left Ventricle",
  "Heart - Atrial Appendage",
  "Kidney - Cortex",
  "Kidney - Medulla",
  "Skin - Not Sun Exposed (Suprapubic)",
  "Skin - Sun Exposed (Lower leg)",
  "Whole Blood"
)
avail_gtex_tissues <- intersect(target_gtex_tissues, colnames(gtex_panel))

gtex_long <- gtex_panel |>
  select(Gene, Tau_Specificity_AllTissues, all_of(avail_gtex_tissues)) |>
  pivot_longer(cols = all_of(avail_gtex_tissues), names_to = "Tissue", values_to = "Median_TPM") |>
  mutate(Log2_TPM = log2(Median_TPM + 1)) |>
  left_join(gene_panel, by = "Gene")

fwrite(gtex_long, "01_clean_data/gtex_target_panel_tpm.csv")

# Export list of skeletal-muscle expressed panel genes (Median_TPM >= 1.0) to filter out unexpressed background noise in Stage 03 rmcorr
skm_expressed <- gtex_long |>
  filter(Tissue == "Muscle - Skeletal", Median_TPM >= 1.0) |>
  select(Gene, Module, Median_TPM) |>
  arrange(desc(Median_TPM))
fwrite(skm_expressed, "01_clean_data/skm_expressed_genes_gt1tpm.csv")

# 4. Parse HPA consensus tissue nTPM across matching target organs (including Liver positive control)
hpa_files_found <- list.files("00_raw_data/gtex_hpa", pattern = "rna_tissue_consensus.*\\.tsv$", full.names = TRUE)
hpa_raw <- fread(hpa_files_found[1])
colnames(hpa_raw)[1:4] <- c("Ensembl_ID", "Gene", "Tissue", "nTPM")
target_hpa_tissues <- c("skeletal muscle", "liver", "heart muscle", "kidney", "skin", "total pbmc")

hpa_long <- hpa_raw |>
  filter(Gene %in% gene_panel$Gene, tolower(Tissue) %in% target_hpa_tissues) |>
  group_by(Gene, Tissue) |>
  summarise(nTPM = max(as.numeric(nTPM), na.rm = TRUE), .groups = "drop") |>
  mutate(Log2_nTPM = log2(nTPM + 1)) |>
  left_join(gene_panel, by = "Gene")

fwrite(hpa_long, "01_clean_data/hpa_target_panel_ntpm.csv")

# Parse HPA Single-Cell Type consensus nTPM for orthogonal cell-type cross-validation
hpa_sc_found <- list.files("00_raw_data/gtex_hpa", pattern = "rna_single_cell_type.*\\.tsv$", full.names = TRUE)
hpa_sc_long <- if (length(hpa_sc_found) == 0) tibble() else fread(hpa_sc_found[1]) |>
  (function(dt) setNames(dt[, 1:4], c("Ensembl_ID", "Gene", "Cell_Type", "nTPM")))() |>
  filter(Gene %in% gene_panel$Gene, tolower(Cell_Type) %in% c(
    "skeletal myocytes", "cardiomyocytes", "proximal tubular cells", "collecting duct cells",
    "distal tubular cells", "hepatocytes", "exocrine glandular cells", "basal keratinocytes",
    "suprabasal keratinocytes", "fibroblasts", "endothelial cells", "smooth muscle cells", "macrophages"
  )) |>
  group_by(Gene, Cell_Type) |>
  summarise(nTPM = max(as.numeric(nTPM), na.rm = TRUE), .groups = "drop") |>
  mutate(Log2_nTPM = log2(nTPM + 1)) |>
  left_join(gene_panel, by = "Gene")
if (nrow(hpa_sc_long) > 0) fwrite(hpa_sc_long, "01_clean_data/hpa_single_cell_type_ntpm.csv")

# 5. Export Table 1 & Skeletal Muscle vs Hepatic Positive-Control Biosynthesis Comparison
table1_summary <- gtex_long |>
  select(Module, Gene, Tau_Specificity_AllTissues, Tissue, Median_TPM) |>
  pivot_wider(names_from = Tissue, values_from = Median_TPM) |>
  arrange(match(Gene, gene_panel$Gene))

get_gtex_val <- function(g_nm, t_nm) gtex_long$Median_TPM[gtex_long$Gene == g_nm & gtex_long$Tissue == t_nm][1]

slc6a6_skm <- get_gtex_val("SLC6A6",  "Muscle - Skeletal")
slc6a13_skm <- get_gtex_val("SLC6A13", "Muscle - Skeletal")
csad_skm   <- get_gtex_val("CSAD",    "Muscle - Skeletal")
cdo1_skm   <- get_gtex_val("CDO1",    "Muscle - Skeletal")
fmo1_skm   <- get_gtex_val("FMO1",    "Muscle - Skeletal")

slc6a6_liv <- get_gtex_val("SLC6A6",  "Liver")
slc6a13_liv <- get_gtex_val("SLC6A13", "Liver")
csad_liv   <- get_gtex_val("CSAD",    "Liver")
cdo1_liv   <- get_gtex_val("CDO1",    "Liver")
fmo1_liv   <- get_gtex_val("FMO1",    "Liver")

ratio_note <- tibble(
  Metric = c(
    "SKM_SLC6A6_TPM", "SKM_SLC6A13_TPM", "SKM_CSAD_TPM", "SKM_CDO1_TPM", "SKM_FMO1_TPM",
    "Liver_SLC6A6_TPM", "Liver_SLC6A13_TPM", "Liver_CSAD_TPM", "Liver_CDO1_TPM", "Liver_FMO1_TPM",
    "SLC6A6_to_CSAD_Fold", "SLC6A6_to_CDO1_Fold",
    "Liver_to_SKM_CDO1_Fold", "Liver_to_SKM_FMO1_Fold", "Liver_to_SKM_SLC6A13_Fold"
  ),
  Value = c(
    slc6a6_skm, slc6a13_skm, csad_skm, cdo1_skm, fmo1_skm,
    slc6a6_liv, slc6a13_liv, csad_liv, cdo1_liv, fmo1_liv,
    slc6a6_skm / pmax(csad_skm, 0.01), slc6a6_skm / pmax(cdo1_skm, 0.01),
    cdo1_liv / pmax(cdo1_skm, 0.01), fmo1_liv / pmax(fmo1_skm, 0.01), slc6a13_liv / pmax(slc6a13_skm, 0.01)
  )
)

fwrite(table1_summary, "02_results_tables/Table1_CrossTissue_Baseline_Abundance.csv")
fwrite(ratio_note,     "02_results_tables/SKM_Ceiling_Transporter_Synthesis_Ratio.csv")
message("[01_gtex_hpa_baseline v3] Completed GTEx v8 (with Liver control) & HPA tissue/single-cell baseline extraction.")
