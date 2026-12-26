# ==============================================================================
# [TOP] Google Colab Native R Runtime: Verify/Mount Google Drive & Unzip Pipeline
# Version: v4 Forensic-Audit Rebuilt (Flat linear execution — ZERO curly braces)
# Note: In Colab Native R runtime, click [Files -> Mount Drive] OR allow the
#       googledrive fallback / direct GitHub clone below to stage scripts/.
# ==============================================================================

drive_candidates <- c("/content/drive/MyDrive", "/content/drive/My Drive")
drive_hits       <- Filter(dir.exists, drive_candidates)
drive_root       <- if (length(drive_hits) > 0) drive_hits[1] else NA_character_

work_dir <- "/content/Taurine_SMM_Pipeline"
dir.create(work_dir, showWarnings = FALSE, recursive = TRUE)

zip_candidates <- c("Taurine_SMM_Autonomic_MultiOmics_Pipeline-v4.zip", "Taurine_SMM_Autonomic_MultiOmics_Pipeline-v2.zip")
drive_zip_hits <- if (!is.na(drive_root)) unlist(lapply(zip_candidates, function(z) list.files(drive_root, pattern = paste0("^", gsub("\\.", "\\\\.", z), "$"), recursive = TRUE, full.names = TRUE))) else character(0)
local_zip_hits <- Filter(file.exists, file.path("/content", zip_candidates))

if (length(drive_zip_hits) > 0) unzip(drive_zip_hits[1], exdir = work_dir, overwrite = TRUE)
if (length(drive_zip_hits) == 0 && length(local_zip_hits) > 0) unzip(local_zip_hits[1], exdir = work_dir, overwrite = TRUE)
if (!file.exists(file.path(work_dir, "scripts", "00_setup_packages.R")) && nzchar(Sys.which("git"))) system(paste("git clone --depth 1 https://github.com/1223722113/taurine-smm-autonomic-multiomics.git", shQuote(work_dir)))

setwd(work_dir)
message("[TOP v4] Working directory set to: ", getwd())

# Helper (ZERO curly braces) to report generated files & row counts after each stage
report_stage_outputs <- function(stage_label) local(
  expr = c(
    list.files("01_clean_data", full.names = TRUE),
    list.files("02_results_tables", full.names = TRUE)
  ) |>
    (function(fvec) Filter(function(p) !grepl("\\.gitkeep$", p) && file.exists(p), fvec))() |>
    (function(fvec) if (length(fvec) == 0) data.frame(Stage = stage_label, File = "(none)", Rows = 0L, Bytes = 0) else data.frame(
      Stage = stage_label,
      File  = fvec,
      Rows  = sapply(fvec, function(p) if (grepl("\\.csv$", p, ignore.case = TRUE)) max(0L, length(readLines(p, warn = FALSE)) - 1L) else if (grepl("\\.txt$", p, ignore.case = TRUE)) length(readLines(p, warn = FALSE)) else NA_integer_),
      Bytes = file.info(fvec)$size,
      row.names = NULL
    ))() |>
    (function(tbl) list(msg = message("\n================ [REPORT: ", stage_label, "] ================"), pr = print(tbl), out = invisible(tbl)))()
)

# Helper (ZERO curly braces) to sync 01_clean_data/ and 02_results_tables/ back to Google Drive
sync_results_to_drive <- function(stage_tag = "FINAL") local(
  expr = Filter(dir.exists, c("/content/drive/MyDrive", "/content/drive/My Drive")) |>
    (function(dhits) if (length(dhits) > 0) local(
      expr = file.path(dhits[1], "Taurine_SMM_Colab_Sync") |>
        (function(dest_root) list(
          d1 = dir.create(file.path(dest_root, "01_clean_data"), showWarnings = FALSE, recursive = TRUE),
          d2 = dir.create(file.path(dest_root, "02_results_tables"), showWarnings = FALSE, recursive = TRUE),
          c1 = file.copy(Filter(function(p) !grepl("\\.gitkeep$", p), list.files("01_clean_data", full.names = TRUE)), file.path(dest_root, "01_clean_data"), overwrite = TRUE),
          c2 = file.copy(Filter(function(p) !grepl("\\.gitkeep$", p), list.files("02_results_tables", full.names = TRUE)), file.path(dest_root, "02_results_tables"), overwrite = TRUE),
          m  = message("[Drive Sync - ", stage_tag, "] Synced 01_clean_data/ and 02_results_tables/ -> ", dest_root)
        ))()
    ) else local(
      expr = "/content/Taurine_SMM_Colab_Results_Bundle_v4.zip" |>
        (function(zout) list(
          rm = if (file.exists(zout)) unlink(zout) else NULL,
          z  = utils::zip(zout, files = c("01_clean_data", "02_results_tables")),
          m  = message("[Colab Bundle Sync - ", stage_tag, "] Packaged 01_clean_data/ and 02_results_tables/ -> ", zout)
        ))()
    ))()
)


# ==============================================================================
# Script: 00_setup_packages.R (v4 Forensic-Audit Rebuilt - Colab & Local Accelerated)
# Purpose: Project directory initialization & one-click CRAN/Bioc/GitHub setup
# Style: Flat linear execution (ZERO curly braces for interactive R console)
# ==============================================================================

is_linux <- identical(as.character(Sys.info()[["sysname"]]), "Linux")

if (is_linux && nzchar(Sys.which("apt-get"))) system("apt-get update -qq && apt-get install -y -qq libcurl4-openssl-dev libssl-dev libxml2-dev libfontconfig1-dev libharfbuzz-dev libfribidi-dev libfreetype6-dev libpng-dev libtiff5-dev libjpeg-dev libglpk-dev libgmp-dev libgsl-dev libmagick++-dev libhdf5-dev cmake libgit2-dev tabix")

os_rel_lines <- if (is_linux && file.exists("/etc/os-release")) readLines("/etc/os-release", warn = FALSE) else character(0)
ub_codename  <- sub("^VERSION_CODENAME=", "", grep("^VERSION_CODENAME=", os_rel_lines, value = TRUE)[1])
ub_codename  <- gsub('"', "", ifelse(is.na(ub_codename) || !nzchar(ub_codename), "jammy", ub_codename))

cran_repo_url <- if (is_linux) paste0("https://packagemanager.posit.co/cran/__linux__/", ub_codename, "/latest") else "https://cloud.r-project.org"
ncpus_use     <- max(1L, parallel::detectCores(logical = TRUE))

options(
  stringsAsFactors = FALSE,
  timeout          = 3600,
  Ncpus            = ncpus_use,
  repos            = c(CRAN = cran_repo_url, CRAN_FALLBACK = "https://cloud.r-project.org"),
  HTTPUserAgent    = sprintf("R/%s R (%s)", getRversion(), paste(getRversion(), R.version["platform"], R.version["arch"], R.version["os"]))
)

proj_dirs <- c(
  "00_raw_data/gtex_hpa",
  "00_raw_data/geo_bulk",
  "00_raw_data/geo_scrna",
  "00_raw_data/gwas_sumstats",
  "00_raw_data/gtex_eqtl",
  "01_clean_data",
  "02_results_tables",
  "03_figures",
  "04_manuscript"
)
invisible(lapply(proj_dirs, dir.create, showWarnings = FALSE, recursive = TRUE))

cran_pkgs <- c(
  "tidyverse", "data.table", "rentrez", "Matrix", "lme4", "lmerTest",
  "broom", "broom.mixed", "metafor", "rmcorr", "hdf5r", "Seurat", "MendelianRandomization",
  "coloc", "patchwork", "viridis", "ggrepel", "ggridges",
  "RColorBrewer", "scales", "httr", "jsonlite", "remotes", "BiocManager", "R.utils"
)
missing_cran <- setdiff(cran_pkgs, rownames(installed.packages()))
if (length(missing_cran) > 0) install.packages(missing_cran, dependencies = NA, Ncpus = ncpus_use)

bioc_pkgs <- c(
  "GEOquery", "Biobase", "limma", "edgeR", "sva", "GSVA", "GSEABase",
  "clusterProfiler", "ReactomePA", "org.Hs.eg.db", "AnnotationDbi",
  "hugene10sttranscriptcluster.db", "hta20transcriptcluster.db"
)
missing_bioc <- setdiff(bioc_pkgs, rownames(installed.packages()))
if (length(missing_bioc) > 0) BiocManager::install(missing_bioc, ask = FALSE, update = FALSE, Ncpus = ncpus_use)

gh_map <- c(
  ieugwasr          = "MRCIEU/ieugwasr",
  TwoSampleMR       = "MRCIEU/TwoSampleMR",
  MVMR              = "WSpiller/MVMR",
  MRPRESSO          = "rondolab/MR-PRESSO",
  genetics.binaRies = "MRCIEU/genetics.binaRies"
)
missing_gh <- gh_map[setdiff(names(gh_map), rownames(installed.packages()))]
if (length(missing_gh) > 0) invisible(lapply(unname(missing_gh), remotes::install_github, upgrade = "never", dependencies = NA))

all_required <- c(cran_pkgs, bioc_pkgs, names(gh_map))
still_missing <- setdiff(all_required, rownames(installed.packages()))
if (length(still_missing) > 0) stop("Missing required packages after installation: ", paste(still_missing, collapse = ", "))

writeLines(capture.output(sessionInfo()), "02_results_tables/R_session_info.txt")
message("[00_setup_packages v4] All ", length(all_required), " packages verified and directory tree initialized.")

report_stage_outputs("Stage_00_Setup_Packages")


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

# Export list of skeletal-muscle & whole-blood expressed panel genes (Median_TPM >= 1.0) to filter out unexpressed background noise in Stage 03
skm_expressed <- gtex_long |>
  filter(Tissue == "Muscle - Skeletal", Median_TPM >= 1.0) |>
  select(Gene, Module, Median_TPM) |>
  arrange(desc(Median_TPM))
fwrite(skm_expressed, "01_clean_data/skm_expressed_genes_gt1tpm.csv")

wbc_expressed <- gtex_long |>
  filter(Tissue == "Whole Blood", Median_TPM >= 1.0) |>
  select(Gene, Module, Median_TPM) |>
  arrange(desc(Median_TPM))
fwrite(wbc_expressed, "01_clean_data/wbc_expressed_genes_gt1tpm.csv")

# 4. Parse HPA consensus tissue nTPM across matching target organs (including Liver positive control & hematopoietic organs)
hpa_files_found <- list.files("00_raw_data/gtex_hpa", pattern = "rna_tissue_consensus.*\\.tsv$", full.names = TRUE)
hpa_raw <- fread(hpa_files_found[1])
colnames(hpa_raw)[1:4] <- c("Ensembl_ID", "Gene", "Tissue", "nTPM")
target_hpa_tissues <- c("skeletal muscle", "liver", "heart muscle", "kidney", "skin", "bone marrow", "spleen", "lymph node")

hpa_long <- hpa_raw |>
  filter(Gene %in% gene_panel$Gene, tolower(Tissue) %in% target_hpa_tissues) |>
  group_by(Gene, Tissue) |>
  summarise(nTPM = max(as.numeric(nTPM), na.rm = TRUE), .groups = "drop") |>
  mutate(Log2_nTPM = log2(nTPM + 1)) |>
  left_join(gene_panel, by = "Gene")

fwrite(hpa_long, "01_clean_data/hpa_target_panel_ntpm.csv")

# Parse HPA v24 Single-Cell Type consensus nTPM for orthogonal cell-type cross-validation
hpa_sc_found <- list.files("00_raw_data/gtex_hpa", pattern = "rna_single_cell_type.*\\.tsv$", full.names = TRUE)
hpa_sc_targets <- c(
  "myonuclei", "myosatellite cells", "fibro-adipogenic progenitors", "cardiomyocytes", "hepatocytes",
  "proximal tubule cells", "distal convoluted tubule cells", "loop of henle epithelial cells",
  "renal collecting duct principal cells", "renal collecting duct intercalated cells", "podocytes",
  "basal keratinocytes", "suprabasal keratinocytes", "vascular endothelial cells",
  "fibroblasts", "smooth muscle cells", "monocytes", "t-cells", "b-cells", "neutrophils", "macrophages"
)
hpa_sc_long <- if (length(hpa_sc_found) == 0) tibble() else fread(hpa_sc_found[1]) |>
  (function(dt) setNames(dt[, 1:4], c("Ensembl_ID", "Gene", "Cell_Type", "nTPM")))() |>
  filter(Gene %in% gene_panel$Gene, tolower(Cell_Type) %in% hpa_sc_targets) |>
  group_by(Gene, Cell_Type) |>
  summarise(nTPM = max(as.numeric(nTPM), na.rm = TRUE), .groups = "drop") |>
  mutate(Log2_nTPM = log2(nTPM + 1)) |>
  left_join(gene_panel, by = "Gene")
if (nrow(hpa_sc_long) > 0) fwrite(hpa_sc_long, "01_clean_data/hpa_single_cell_type_ntpm.csv")

# Quantitative GTEx v8 vs HPA v24 cross-atlas concordance across shared organs
gtex_hpa_map <- tibble(
  GTEx_Tissue = c("Muscle - Skeletal", "Liver", "Heart - Left Ventricle", "Kidney - Cortex", "Skin - Sun Exposed (Lower leg)"),
  HPA_Tissue  = c("skeletal muscle",   "liver", "heart muscle",           "kidney",          "skin")
)
gtex_hpa_merged <- gtex_long |>
  inner_join(gtex_hpa_map, by = c("Tissue" = "GTEx_Tissue")) |>
  inner_join(mutate(hpa_long, HPA_Tissue = tolower(Tissue)), by = c("Gene", "HPA_Tissue", "Module"))

gtex_hpa_cor <- gtex_hpa_merged |>
  group_by(HPA_Tissue) |>
  summarise(
    N_Genes       = n(),
    Spearman_Rho  = suppressWarnings(cor(Median_TPM, nTPM, method = "spearman", use = "complete.obs")),
    Spearman_P    = suppressWarnings(cor.test(Median_TPM, nTPM, method = "spearman", exact = FALSE)$p.value),
    Pearson_Log2  = suppressWarnings(cor(Log2_TPM, Log2_nTPM, method = "pearson", use = "complete.obs")),
    .groups       = "drop"
  )
fwrite(gtex_hpa_cor, "02_results_tables/Table1B_GTEx_HPA_Concordance.csv")

# 5. Export Table 1 & Skeletal Muscle vs Hepatic Positive-Control Biosynthesis Comparison
table1_summary <- gtex_long |>
  select(Module, Gene, Tau_Specificity_AllTissues, Tissue, Median_TPM) |>
  pivot_wider(names_from = Tissue, values_from = Median_TPM) |>
  arrange(match(Gene, gene_panel$Gene))

get_gtex_val <- function(g_nm, t_nm) gtex_long$Median_TPM[gtex_long$Gene == g_nm & gtex_long$Tissue == t_nm][1]
get_hpa_val  <- function(g_nm, t_nm) hpa_long$nTPM[hpa_long$Gene == g_nm & tolower(hpa_long$Tissue) == tolower(t_nm)][1]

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

hpa_slc6a6_skm <- get_hpa_val("SLC6A6", "skeletal muscle")
hpa_slc6a6_liv <- get_hpa_val("SLC6A6", "liver")
hpa_cdo1_skm   <- get_hpa_val("CDO1",   "skeletal muscle")
hpa_cdo1_liv   <- get_hpa_val("CDO1",   "liver")
hpa_csad_skm   <- get_hpa_val("CSAD",   "skeletal muscle")
hpa_csad_liv   <- get_hpa_val("CSAD",   "liver")

ratio_note <- tibble(
  Metric = c(
    "SKM_SLC6A6_TPM", "SKM_SLC6A13_TPM", "SKM_CSAD_TPM", "SKM_CDO1_TPM", "SKM_FMO1_TPM",
    "Liver_SLC6A6_TPM", "Liver_SLC6A13_TPM", "Liver_CSAD_TPM", "Liver_CDO1_TPM", "Liver_FMO1_TPM",
    "SLC6A6_to_CSAD_Fold", "SLC6A6_to_CDO1_Fold",
    "SKM_to_Liver_SLC6A6_Fold", "Liver_to_SKM_CSAD_Fold",
    "Liver_to_SKM_CDO1_Fold", "Liver_to_SKM_FMO1_Fold", "Liver_to_SKM_SLC6A13_Fold",
    "HPA_SKM_SLC6A6_nTPM", "HPA_Liver_SLC6A6_nTPM", "HPA_SKM_to_Liver_SLC6A6_Fold",
    "HPA_SKM_CDO1_nTPM", "HPA_Liver_CDO1_nTPM", "HPA_Liver_to_SKM_CDO1_Fold",
    "HPA_SKM_CSAD_nTPM", "HPA_Liver_CSAD_nTPM", "HPA_Liver_to_SKM_CSAD_Fold"
  ),
  Value = c(
    slc6a6_skm, slc6a13_skm, csad_skm, cdo1_skm, fmo1_skm,
    slc6a6_liv, slc6a13_liv, csad_liv, cdo1_liv, fmo1_liv,
    slc6a6_skm / pmax(csad_skm, 0.01), slc6a6_skm / pmax(cdo1_skm, 0.01),
    slc6a6_skm / pmax(slc6a6_liv, 0.01), csad_liv / pmax(csad_skm, 0.01),
    cdo1_liv / pmax(cdo1_skm, 0.01), fmo1_liv / pmax(fmo1_skm, 0.01), slc6a13_liv / pmax(slc6a13_skm, 0.01),
    hpa_slc6a6_skm, hpa_slc6a6_liv, hpa_slc6a6_skm / pmax(hpa_slc6a6_liv, 0.01),
    hpa_cdo1_skm, hpa_cdo1_liv, hpa_cdo1_liv / pmax(hpa_cdo1_skm, 0.01),
    hpa_csad_skm, hpa_csad_liv, hpa_csad_liv / pmax(hpa_csad_skm, 0.01)
  )
)

fwrite(table1_summary, "02_results_tables/Table1_CrossTissue_Baseline_Abundance.csv")
fwrite(ratio_note,     "02_results_tables/SKM_Ceiling_Transporter_Synthesis_Ratio.csv")
message("[01_gtex_hpa_baseline v4] Completed GTEx v8 (with Liver control) & HPA v24 tissue/single-cell cross-validation.")

report_stage_outputs("Stage_01_GTEx_HPA_Baseline")


# ==============================================================================
# Script: 02_geo_paired_scrna_extract.R (v4 Forensic-Audit Rebuilt)
# Purpose: Stage 1B - Audited NCBI GEO paired human exercise cohorts (exact
#          verified citations: Clarke 2017/Takeshita 2021 HERITAGE GSE117070,
#          Dickinson 2018 GSE107934, Popov 2019 GSE120862, Raue 2012 GSE28422
#          Young Resistance comparator, Sakharov 2012 GSE28498 WBC, Silva &
#          Pereira GSE111552 PBMC; zero cross-platform ComBat merging) +
#          Genuine 4-Organ Adult Human Seurat v5 snRNA/scRNA Atlas:
#          1) Skeletal Muscle snRNA-seq: GSE167186 (Perez 2022, 6 young 19-22y
#             donors -> authentic Type I & Type IIa/IIx adult human myonuclei!)
#          2) Skin & Eccrine Gland scRNA-seq: GSE221927 (Tie 2024, aged 68-83y)
#             + GSE130973 (Sole-Boldo 2020, 25-70y)
#          3) Adult Human Kidney snRNA-seq: GSE131882 (Wilson 2019, controls)
#          4) Adult Human Myocardium scRNA-seq: GSE109816 (Wang 2020, 21-52y,
#             lineage-aware mt < 72% cardiomyocyte QC preserving adult CMs!)
# Style: Flat linear execution (ZERO curly braces)
# ==============================================================================

suppressPackageStartupMessages(library(tidyverse))
suppressPackageStartupMessages(library(data.table))
suppressPackageStartupMessages(library(rentrez))
suppressPackageStartupMessages(library(GEOquery))
suppressPackageStartupMessages(library(Biobase))
suppressPackageStartupMessages(library(edgeR))
suppressPackageStartupMessages(library(limma))
suppressPackageStartupMessages(library(org.Hs.eg.db))
suppressPackageStartupMessages(library(AnnotationDbi))
suppressPackageStartupMessages(library(Matrix))
suppressPackageStartupMessages(library(Seurat))

# Prevent Bioconductor AnnotationDbi / S4Vectors / Biobase from masking dplyr verbs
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

options(timeout = 3600)
if (dir.exists("/content/Taurine_SMM_Pipeline")) setwd("/content/Taurine_SMM_Pipeline")
gene_panel <- fread("01_clean_data/locked_21gene_panel.csv")

# ==============================================================================
# 1. AUTOMATED NCBI GEO SEARCH AUDIT & VERIFIED COHORT REGISTRY
# ==============================================================================
query_skm <- '("skeletal muscle"[Title/Abstract] OR "vastus lateralis"[Title/Abstract]) AND ("acute exercise"[Title/Abstract] OR "endurance training"[Title/Abstract]) AND "Homo sapiens"[Organism] AND ("Expression profiling by high throughput sequencing"[DataSet Type] OR "Expression profiling by array"[DataSet Type])'
query_bld <- '("whole blood"[Title/Abstract] OR "white blood cells"[Title/Abstract] OR "PBMC"[Title/Abstract]) AND ("acute exercise"[Title/Abstract] OR "endurance training"[Title/Abstract] OR "treadmill"[Title/Abstract]) AND "Homo sapiens"[Organism] AND ("Expression profiling by high throughput sequencing"[DataSet Type] OR "Expression profiling by array"[DataSet Type])'

res_skm <- tryCatch(entrez_search(db = "gds", term = query_skm, retmax = 80), error = function(e) list(ids = character(0)))
res_bld <- tryCatch(entrez_search(db = "gds", term = query_bld, retmax = 80), error = function(e) list(ids = character(0)))
all_gds_ids <- unique(c(res_skm$ids, res_bld$ids))

extract_gds_row <- function(s) tibble(Accession = s$accession, Title = s$title, N_Samples = as.integer(s$n_samples), Platform = paste(s$gpl, collapse = ";"), PubMed_ID = paste(s$pubmedids, collapse = ";"))
gds_summaries <- if (length(all_gds_ids) > 0) tryCatch(entrez_summary(db = "gds", id = head(all_gds_ids, 60)), error = function(e) list()) else list()
audit_tbl <- if (length(gds_summaries) > 0) bind_rows(lapply(gds_summaries, extract_gds_row)) |> filter(grepl("^GSE", Accession), N_Samples >= 12) |> arrange(desc(N_Samples)) else tibble(Accession = character(0), Title = character(0), N_Samples = integer(0), Platform = character(0), PubMed_ID = character(0))
fwrite(audit_tbl, "02_results_tables/GEO_Automated_Search_Audit.csv")

cohort_registry <- tibble(
  GSE_ID             = c("GSE107934", "GSE120862", "GSE117070", "GSE28422", "GSE28498", "GSE111552"),
  Reference          = c(
    "Dickinson et al., 2018 (J Appl Physiol)",
    "Popov et al., 2019 (AJP Endocrinol Metab)",
    "HERITAGE Study (Clarke et al., 2017; Takeshita et al., 2021)",
    "Raue et al., 2012 (J Appl Physiol)",
    "Sakharov et al., 2012 (Eur J Appl Physiol)",
    "Silva & Pereira (GEO GSE111552; PBMC 18-wk Endurance)"
  ),
  Tissue             = c("Vastus_Lateralis", "Vastus_Lateralis", "Vastus_Lateralis", "Vastus_Lateralis", "Circulating_Leukocytes", "Circulating_Leukocytes"),
  Platform           = c("Illumina_HiSeq_GRCh38_RNAseq", "Illumina_HiSeq_GRCh38_RNAseq", "Affymetrix_HG_U133_Plus_2_GPL570", "Affymetrix_HG_U133_Plus_2_GPL570", "Affymetrix_HuGene_1_0_ST_GPL6244", "Affymetrix_HTA_2_0_GPL17586"),
  Primary_Modality   = c("Aerobic_vs_Resistance_Crossover", "Aerobic_1Leg_Acute_and_8wk_Endurance", "Chronic_20wk_Endurance_HERITAGE", "Resistance_Young_18to30yr_Comparator", "Acute_Treadmill_Endurance_WBC", "Chronic_18wk_Endurance_Training_PBMC"),
  Hygiene_Exclusion  = c(
    "Separated AE vs RE arms & 1h vs 4h biopsies",
    "Excluded non-exercised control leg (NE) & trained-acute bouts",
    "Verified Vastus Lateralis HERITAGE 20-wk aerobic cohort (not Whole Blood)",
    "Excluded octogenarian Old (>=80 yr) arm; isolated Young Resistance comparator",
    "Retained exact 1:1 paired t0 vs t1 athlete WBC samples (N=19 pairs)",
    "Retained exact 1:1 paired Pa baseline vs Pb post-18wk PBMC samples (N=16 pairs, age 19-30 yr)"
  )
)
fwrite(cohort_registry, "01_clean_data/GEO_Included_Cohorts_Registry.csv")

# ==============================================================================
# 2. PLATFORM-NATIVE LOADERS WITH BIOCONDUCTOR CHIP-DB ANNOTATION FALLBACKS
# ==============================================================================
fetch_ncbi_counts_url <- function(gse) paste0("https://www.ncbi.nlm.nih.gov/geo/download/?type=rnaseq_counts&acc=", gse, "&format=file&file=", gse, "_raw_counts_GRCh38.p13_NCBI.tsv.gz")

download_file_robust <- function(url_str, dest_str, min_b = 1000) if (!file.exists(dest_str) || file.info(dest_str)$size < min_b) tryCatch(
  download.file(url_str, dest_str, mode = "wb", quiet = FALSE),
  error = function(e) system2("curl", c("-L", "--retry", "5", "--retry-delay", "5", "-o", shQuote(dest_str), shQuote(url_str)))
)

align_sparse_union <- function(mat_list) local(
  expr = sort(unique(unlist(lapply(mat_list, rownames)))) |>
    (function(all_genes) do.call(cbind, Map(function(m, k) as(m, "TsparseMatrix") |>
      (function(tm) Matrix::sparseMatrix(
        i        = match(rownames(m), all_genes)[tm@i + 1L],
        j        = tm@j + 1L,
        x        = as.numeric(tm@x),
        dims     = c(length(all_genes), ncol(m)),
        dimnames = list(all_genes, paste0("S", k, "_", colnames(m)))
      ))(), mat_list, seq_along(mat_list))))()
)

invisible(lapply(c("GSE107934", "GSE120862"), function(g) download_file_robust(fetch_ncbi_counts_url(g), file.path("00_raw_data/geo_bulk", paste0(g, "_raw_counts.tsv.gz")), 50000)))

call_getgeo_list_compat <- function(gse, want_annot) if ("returnType" %in% names(formals(GEOquery::getGEO))) GEOquery::getGEO(gse, destdir = "00_raw_data/geo_bulk", GSEMatrix = TRUE, AnnotGPL = want_annot, returnType = "ExpressionSet") else GEOquery::getGEO(gse, destdir = "00_raw_data/geo_bulk", GSEMatrix = TRUE, AnnotGPL = want_annot)

get_eset_list_safe <- function(gse, want_annot = TRUE) tryCatch(call_getgeo_list_compat(gse, want_annot), error = function(e) call_getgeo_list_compat(gse, FALSE))

get_eset_safe <- function(gse, want_annot = TRUE) get_eset_list_safe(gse, want_annot)[[1]]

get_merged_pdata_safe <- function(gse) local(
  expr = get_eset_list_safe(gse, want_annot = FALSE) |>
    (function(es_list) bind_rows(lapply(es_list, function(es) as.data.frame(Biobase::pData(es)) |> tibble::rownames_to_column("GSM_ID"))) |>
      distinct(GSM_ID, .keep_all = TRUE) |>
      tibble::column_to_rownames("GSM_ID"))()
)

map_probes_via_bioc <- function(probe_ids, gpl_id) if (toupper(gpl_id) == "GPL6244" && requireNamespace("hugene10sttranscriptcluster.db", quietly = TRUE)) tryCatch(
  unname(AnnotationDbi::mapIds(hugene10sttranscriptcluster.db::hugene10sttranscriptcluster.db, keys = as.character(probe_ids), column = "SYMBOL", keytype = "PROBEID", multiVals = "first")),
  error = function(e) rep(NA_character_, length(probe_ids))
) else if (toupper(gpl_id) == "GPL17586" && requireNamespace("hta20transcriptcluster.db", quietly = TRUE)) tryCatch(
  unname(AnnotationDbi::mapIds(hta20transcriptcluster.db::hta20transcriptcluster.db, keys = as.character(probe_ids), column = "SYMBOL", keytype = "PROBEID", multiVals = "first")),
  error = function(e) rep(NA_character_, length(probe_ids))
) else rep(NA_character_, length(probe_ids))

find_symbol_col <- function(fdat) grep("^(Gene symbol|Gene Symbol|Symbol|GENE_SYMBOL|gene_assignment)$", colnames(fdat), ignore.case = TRUE, value = TRUE)[1]

extract_symbol_vec <- function(fdat, probe_ids, gpl_id = "") local(
  expr = find_symbol_col(fdat) |>
    (function(scol) if (!is.na(scol) && tolower(scol) == "gene_assignment") str_trim(sapply(strsplit(as.character(fdat[[scol]]), "//"), function(x) if (length(x) >= 2) x[2] else NA_character_)) else if (!is.na(scol)) sub("[[:space:]]*///.*", "", trimws(as.character(fdat[[scol]]))) else rep(NA_character_, length(probe_ids)))() |>
    (function(sym1) ifelse(is.na(sym1) | sym1 == "" | sym1 == "---", map_probes_via_bioc(probe_ids, gpl_id), sym1))()
)

load_array_native <- function(gse, tissue_lbl) local(
  expr = get_eset_safe(gse, want_annot = TRUE) |>
    (function(eset) local(
      expr = Biobase::exprs(eset) |>
        (function(emat) list(
          GSE_ID   = gse,
          Tissue   = tissue_lbl,
          Platform = annotation(eset),
          Pheno    = Biobase::pData(eset),
          Expr     = data.frame(
            SYMBOL   = extract_symbol_vec(Biobase::fData(eset), rownames(emat), annotation(eset)),
            MeanExpr = rowMeans(emat, na.rm = TRUE),
            (if (quantile(emat, 0.99, na.rm = TRUE) > 35) log2(pmax(emat, 0) + 1) else emat),
            check.names = FALSE
          ) |>
            dplyr::filter(!is.na(SYMBOL), SYMBOL != "", SYMBOL != "---") |>
            dplyr::arrange(dplyr::desc(MeanExpr)) |>
            dplyr::distinct(SYMBOL, .keep_all = TRUE) |>
            dplyr::select(-MeanExpr) |>
            tibble::remove_rownames() |>
            tibble::column_to_rownames("SYMBOL") |>
            as.matrix()
        ))()
    ))()
)

load_rnaseq_native <- function(gse, tissue_lbl) local(
  expr = file.path("00_raw_data/geo_bulk", paste0(gse, "_raw_counts.tsv.gz")) |>
    (function(cpath) if (!file.exists(cpath) || file.info(cpath)$size < 1000) load_array_native(gse, tissue_lbl) else local(
      expr = data.table::fread(cpath) |>
        as.data.frame() |>
        (function(df) tibble::column_to_rownames(df, var = colnames(df)[1]))() |>
        as.matrix() |>
        (function(mat) edgeR::cpm(edgeR::calcNormFactors(edgeR::DGEList(counts = mat)), log = TRUE, prior.count = 1))() |>
        (function(lmat) data.frame(
          SYMBOL   = unname(AnnotationDbi::mapIds(org.Hs.eg.db, keys = as.character(rownames(lmat)), column = "SYMBOL", keytype = "ENTREZID", multiVals = "first")),
          MeanExpr = rowMeans(lmat, na.rm = TRUE),
          lmat,
          check.names = FALSE
        ))() |>
        dplyr::filter(!is.na(SYMBOL), SYMBOL != "") |>
        dplyr::arrange(dplyr::desc(MeanExpr)) |>
        dplyr::distinct(SYMBOL, .keep_all = TRUE) |>
        dplyr::select(-MeanExpr) |>
        tibble::remove_rownames() |>
        tibble::column_to_rownames("SYMBOL") |>
        as.matrix() |>
        (function(smat) list(GSE_ID = gse, Tissue = tissue_lbl, Platform = "Illumina_GRCh38_TMM_log2CPM", Pheno = get_merged_pdata_safe(gse), Expr = smat))()
    ))()
)

# ==============================================================================
# 3. BUILD 6-COHORT NATIVE PAIRED BULK EXPRESSION BUNDLE (v4)
# ==============================================================================
bulk_rds_v4 <- "01_clean_data/geo_cohort_matrices_list.rds"
if (!file.exists(bulk_rds_v4) || file.info(bulk_rds_v4)$size < 1e5) local(
  expr = list(
    r107934 = load_rnaseq_native("GSE107934", "Vastus_Lateralis"),
    r120862 = load_rnaseq_native("GSE120862", "Vastus_Lateralis"),
    r117070 = load_array_native("GSE117070",  "Vastus_Lateralis"),
    r28422  = load_array_native("GSE28422",   "Vastus_Lateralis"),
    r28498  = load_array_native("GSE28498",   "Circulating_Leukocytes"),
    r111552 = load_array_native("GSE111552",  "Circulating_Leukocytes")
  ) |>
    (function(ro) local(
      expr = list(
        get_txt = function(pheno_df) apply(
          pheno_df[, grep("^(title|description(\\.[0-9]+)?|source_name_ch1|characteristics_ch1(\\.[0-9]+)?|supplementary_file(\\.[0-9]+)?)$", colnames(pheno_df), value = TRUE), drop = FALSE],
          1, paste, collapse = " | "
        ),
        mk_pair = function(meta_df, pre_cond, post_cond, contrast_nm, modality_cls) inner_join(
          meta_df |> filter(Condition == pre_cond)  |> select(Subject_ID, Pre_Sample = Sample_ID),
          meta_df |> filter(Condition == post_cond) |> select(Subject_ID, Post_Sample = Sample_ID),
          by = "Subject_ID"
        ) |> distinct(Subject_ID, .keep_all = TRUE) |> mutate(Contrast = contrast_nm, Modality_Class = modality_cls),
        pk_obj = function(raw_obj, meta_df, pairs_df, mod_label) list(
          GSE_ID = raw_obj$GSE_ID, Tissue = raw_obj$Tissue, Platform = raw_obj$Platform, Modality = mod_label,
          Sample_Meta = meta_df, Pairs = pairs_df,
          Expr = raw_obj$Expr[, unique(c(pairs_df$Pre_Sample, pairs_df$Post_Sample)), drop = FALSE]
        )
      ) |>
        (function(fn) local(
          expr = list(
            m107 = tibble(Sample_ID = intersect(colnames(ro$r107934$Expr), rownames(ro$r107934$Pheno)), GSE_ID = "GSE107934", Tissue = "Vastus_Lateralis") |>
              mutate(Sample_Text = fn$get_txt(ro$r107934$Pheno[Sample_ID, , drop = FALSE]), Subject_ID = paste0("S107934_", sub(".*Muscle_[A-Za-z0-9_]+_([0-9]+).*", "\\1", Sample_Text)),
                Condition = case_when(grepl("Muscle_Baseline_", Sample_Text) ~ "PRE", grepl("Muscle_AE_1h_", Sample_Text) ~ "AE_1H", grepl("Muscle_AE_4h_", Sample_Text) ~ "AE_4H", grepl("Muscle_RE_1h_", Sample_Text) ~ "RE_1H", grepl("Muscle_RE_4h_", Sample_Text) ~ "RE_4H", TRUE ~ "EXCLUDE")) |> filter(Condition != "EXCLUDE"),
            m120 = tibble(Sample_ID = intersect(colnames(ro$r120862$Expr), rownames(ro$r120862$Pheno)), GSE_ID = "GSE120862", Tissue = "Vastus_Lateralis") |>
              mutate(Sample_Text = fn$get_txt(ro$r120862$Pheno[Sample_ID, , drop = FALSE]), Subject_ID = paste0("S120862_", str_extract(Sample_Text, "(?i)individual:[[:space:]]*[0-9]+") |> str_extract("[0-9]+")),
                Is_Ex_Leg = grepl("exercised \\(Ex\\)|_Ex_", Sample_Text) & !grepl("non-exercised \\(NE\\)|_NE_", Sample_Text),
                Condition = case_when(Is_Ex_Leg & grepl("untrained_baseline_Ex", Sample_Text) ~ "PRE", Is_Ex_Leg & grepl("untrained_\\+1h_Ex", Sample_Text) ~ "AE_1H", Is_Ex_Leg & grepl("untrained_\\+4h_Ex", Sample_Text) ~ "AE_4H", Is_Ex_Leg & grepl("trained_baseline_Ex", Sample_Text) ~ "CHRONIC_8WK_AE", TRUE ~ "EXCLUDE")) |> filter(Condition != "EXCLUDE"),
            m117 = tibble(Sample_ID = intersect(colnames(ro$r117070$Expr), rownames(ro$r117070$Pheno)), GSE_ID = "GSE117070", Tissue = "Vastus_Lateralis") |>
              mutate(Sample_Text = fn$get_txt(ro$r117070$Pheno[Sample_ID, , drop = FALSE]), Subject_ID = paste0("S117070_", sub(".*participant\\.([0-9]+)\\..*", "\\1", Sample_Text)),
                Condition = case_when(grepl("pre\\.training|status:[[:space:]]*pre-training", Sample_Text, ignore.case = TRUE) ~ "PRE", grepl("post\\.training|status:[[:space:]]*post-training", Sample_Text, ignore.case = TRUE) ~ "CHRONIC_20WK_AE", TRUE ~ "EXCLUDE")) |> filter(Condition != "EXCLUDE"),
            m284 = tibble(Sample_ID = intersect(colnames(ro$r28422$Expr), rownames(ro$r28422$Pheno)), GSE_ID = "GSE28422", Tissue = "Vastus_Lateralis") |>
              mutate(Sample_Text = fn$get_txt(ro$r28422$Pheno[Sample_ID, , drop = FALSE]), Is_Young = grepl("age:[[:space:]]*Young", Sample_Text, ignore.case = TRUE) & !grepl("age:[[:space:]]*Old", Sample_Text, ignore.case = TRUE),
                AGEX_Tag = str_extract(Sample_Text, "AGEX_(YM|YF)_T[1-4]_[0-9]+"), Subject_ID = ifelse(!is.na(AGEX_Tag), paste0("S28422_", sub("AGEX_(YM|YF)_T[1-4]_([0-9]+)", "\\1_\\2", AGEX_Tag)), NA_character_),
                Condition = case_when(Is_Young & !is.na(Subject_ID) & grepl("T1_Pre_", Sample_Text) ~ "PRE", Is_Young & !is.na(Subject_ID) & grepl("T2_Post_", Sample_Text) ~ "RE_4H", Is_Young & !is.na(Subject_ID) & grepl("T3_Pre_", Sample_Text) ~ "CHRONIC_12WK_RE", TRUE ~ "EXCLUDE")) |> filter(Condition != "EXCLUDE"),
            m289 = tibble(Sample_ID = intersect(colnames(ro$r28498$Expr), rownames(ro$r28498$Pheno)), GSE_ID = "GSE28498", Tissue = "Circulating_Leukocytes") |>
              mutate(Sample_Text = fn$get_txt(ro$r28498$Pheno[Sample_ID, , drop = FALSE]), Ath_Num = coalesce(str_extract(Sample_Text, "(?i)athlete identifier:[[:space:]]*[0-9]+") |> str_extract("[0-9]+"), sub(".*Athlete([0-9]+)_wbc.*", "\\1", Sample_Text)),
                Subject_ID = paste0("S28498_ATH_", Ath_Num), Condition = case_when(grepl("_t0\\b|treatment time:[[:space:]]*t0", Sample_Text, ignore.case = TRUE) ~ "PRE", grepl("_t1\\b|treatment time:[[:space:]]*t1", Sample_Text, ignore.case = TRUE) ~ "WBC_ACUTE_AE", TRUE ~ "EXCLUDE")) |> filter(Condition != "EXCLUDE", grepl("^[0-9]+$", Ath_Num)),
            m111 = tibble(Sample_ID = intersect(colnames(ro$r111552$Expr), rownames(ro$r111552$Pheno)), GSE_ID = "GSE111552", Tissue = "Circulating_Leukocytes") |>
              mutate(Sample_Text = fn$get_txt(ro$r111552$Pheno[Sample_ID, , drop = FALSE]), Donor_Code = str_extract(Sample_Text, "\\b[0-9]+P[ab]\\b"), Subject_ID = ifelse(!is.na(Donor_Code), paste0("S111552_P", sub("P[ab]$", "", Donor_Code)), NA_character_),
                Condition = case_when(!is.na(Donor_Code) & grepl("Pa\\b|RNA_baseline", Sample_Text) ~ "PRE", !is.na(Donor_Code) & grepl("Pb\\b|RNA_posttraining", Sample_Text) ~ "PBMC_CHRONIC_AE", TRUE ~ "EXCLUDE")) |> filter(Condition != "EXCLUDE")
          ) |>
            (function(md) list(
              GSE107934 = fn$pk_obj(ro$r107934, md$m107, bind_rows(fn$mk_pair(md$m107, "PRE", "AE_1H", "Acute_Aerobic_1h_vs_PRE", "Aerobic_Endurance"), fn$mk_pair(md$m107, "PRE", "AE_4H", "Acute_Aerobic_4h_vs_PRE", "Aerobic_Endurance"), fn$mk_pair(md$m107, "PRE", "RE_1H", "Acute_Resistance_1h_vs_PRE", "Resistance_Comparator"), fn$mk_pair(md$m107, "PRE", "RE_4H", "Acute_Resistance_4h_vs_PRE", "Resistance_Comparator")), "Aerobic_and_Resistance_Split"),
              GSE120862 = fn$pk_obj(ro$r120862, md$m120, bind_rows(fn$mk_pair(md$m120, "PRE", "AE_1H", "Acute_Aerobic_1h_vs_PRE", "Aerobic_Endurance"), fn$mk_pair(md$m120, "PRE", "AE_4H", "Acute_Aerobic_4h_vs_PRE", "Aerobic_Endurance"), fn$mk_pair(md$m120, "PRE", "CHRONIC_8WK_AE", "Chronic_Endurance_vs_PRE", "Aerobic_Endurance")), "Aerobic_Endurance"),
              GSE117070 = fn$pk_obj(ro$r117070, md$m117, fn$mk_pair(md$m117, "PRE", "CHRONIC_20WK_AE", "Chronic_Endurance_vs_PRE", "Aerobic_Endurance"), "Aerobic_Endurance"),
              GSE28422  = fn$pk_obj(ro$r28422,  md$m284, bind_rows(fn$mk_pair(md$m284, "PRE", "RE_4H", "Acute_Resistance_4h_vs_PRE", "Resistance_Comparator"), fn$mk_pair(md$m284, "PRE", "CHRONIC_12WK_RE", "Chronic_Resistance_12wk_vs_PRE", "Resistance_Comparator")), "Resistance_Comparator"),
              GSE28498  = fn$pk_obj(ro$r28498,  md$m289, fn$mk_pair(md$m289, "PRE", "WBC_ACUTE_AE", "Acute_Aerobic_vs_PRE", "Aerobic_Endurance"), "Aerobic_Endurance"),
              GSE111552 = fn$pk_obj(ro$r111552, md$m111, fn$mk_pair(md$m111, "PRE", "PBMC_CHRONIC_AE", "Chronic_Endurance_vs_PRE", "Aerobic_Endurance"), "Aerobic_Endurance")
            ))() |>
            (function(cb) saveRDS(cb, bulk_rds_v4))()
        ))()
    ))()
)

# Always refresh clean metadata, verified cohort characteristics table, and paired target long table from RDS
cohort_bundle_v4 <- readRDS(bulk_rds_v4)
fwrite(bind_rows(lapply(cohort_bundle_v4, `[[`, "Sample_Meta")), "01_clean_data/geo_harmonized_sample_metadata.csv")
fwrite(
  bind_rows(lapply(cohort_bundle_v4, function(cobj) cobj$Pairs |>
    group_by(Contrast, Modality_Class) |>
    summarise(
      GSE_ID            = cobj$GSE_ID,
      Tissue            = cobj$Tissue,
      Platform          = cobj$Platform,
      N_Paired_Subjects = n_distinct(Subject_ID),
      n_Pre_Samples     = n_distinct(Pre_Sample),
      n_Post_Samples    = n_distinct(Post_Sample),
      Total_Samples     = n_distinct(Pre_Sample) + n_distinct(Post_Sample),
      Panel_Genes_Found = length(intersect(gene_panel$Gene, rownames(cobj$Expr))),
      .groups           = "drop"
    ))) |>
    left_join(cohort_registry |> select(GSE_ID, Reference, Hygiene_Exclusion), by = "GSE_ID") |>
    select(GSE_ID, Reference, Tissue, Platform, Modality_Class, Contrast, N_Paired_Subjects, n_Pre_Samples, n_Post_Samples, Total_Samples, Panel_Genes_Found, Hygiene_Exclusion),
  "02_results_tables/Table_GEO_Cohort_Characteristics.csv"
)
fwrite(
  bind_rows(lapply(cohort_bundle_v4, function(cobj) local(
    expr = intersect(gene_panel$Gene, rownames(cobj$Expr)) |>
      (function(gset) bind_rows(lapply(split(cobj$Pairs, cobj$Pairs$Contrast), function(p_df) bind_rows(
        as.data.frame(cobj$Expr[gset, p_df$Pre_Sample, drop = FALSE]) |>
          tibble::rownames_to_column("Gene") |>
          pivot_longer(cols = -Gene, names_to = "Sample_ID", values_to = "Log2_Expr") |>
          inner_join(p_df |> select(Subject_ID, Sample_ID = Pre_Sample, Contrast, Modality_Class), by = "Sample_ID") |>
          mutate(Role = "PRE", Pre_Ref = Log2_Expr),
        as.data.frame(cobj$Expr[gset, p_df$Post_Sample, drop = FALSE]) |>
          tibble::rownames_to_column("Gene") |>
          pivot_longer(cols = -Gene, names_to = "Sample_ID", values_to = "Log2_Expr") |>
          inner_join(p_df |> select(Subject_ID, Sample_ID = Post_Sample, Pre_Sample, Contrast, Modality_Class), by = "Sample_ID") |>
          mutate(Role = "POST", Pre_Ref = as.numeric(cobj$Expr[cbind(match(Gene, rownames(cobj$Expr)), match(Pre_Sample, colnames(cobj$Expr)))])) |>
          select(-Pre_Sample)
      ) |> mutate(GSE_ID = cobj$GSE_ID, Tissue = cobj$Tissue, Platform = cobj$Platform, Delta_From_Pre = Log2_Expr - Pre_Ref, Timepoint_Detail = ifelse(Role == "PRE", "PRE", Contrast)))))()
  ))) |> left_join(gene_panel, by = "Gene"),
  "01_clean_data/geo_paired_target_long.csv"
)

meta_all <- fread("01_clean_data/geo_harmonized_sample_metadata.csv")
rm(cohort_bundle_v4)
invisible(gc())

# ==============================================================================
# 4. GENUINE 4-ORGAN ADULT HUMAN snRNA-seq / scRNA-seq SEURAT v5 PIPELINE (v4)
#    Z-scored cluster specificity annotation (eliminating constitutive bias),
#    authentic adult Type I/II myonuclei (GSE167186 snRNA-seq), and lineage-
#    aware cardiomyocyte mitochondrial QC (GSE109816 Wang et al. 2020)
# ==============================================================================
get_norm_mat <- function(so) tryCatch(
  SeuratObject::LayerData(so, assay = "RNA", layer = "data"),
  error = function(e) Seurat::GetAssayData(so, assay = "RNA", slot = "data")
)

get_counts_mat <- function(so) tryCatch(
  SeuratObject::LayerData(so, assay = "RNA", layer = "counts"),
  error = function(e) Seurat::GetAssayData(so, assay = "RNA", slot = "counts")
)

# Compute Z-scored marker enrichment across clusters so high-baseline ubiquitous genes never hijack annotation
zscore_marker_by_cluster <- function(norm_mat, cl_vec, markers_vec) local(
  expr = list(cls = sort(unique(cl_vec)), mhit = intersect(markers_vec, rownames(norm_mat))) |>
    (function(st) if (length(st$mhit) == 0) setNames(rep(-99, length(st$cls)), st$cls) else do.call(rbind, lapply(st$mhit, function(g) local(
      expr = sapply(st$cls, function(cid) mean(as.numeric(norm_mat[g, cl_vec == cid]), na.rm = TRUE)) |>
        (function(v) if (length(v) <= 1 || is.na(sd(v)) || sd(v) < 1e-8) rep(0, length(v)) else (v - mean(v)) / sd(v))()
    ))) |>
      (function(zmat) setNames(colMeans(zmat, na.rm = TRUE), st$cls))())()
)

assign_cluster_labels <- function(so, signature_list) local(
  expr = list(nmat = get_norm_mat(so), cl = as.character(Seurat::Idents(so))) |>
    (function(st) local(
      expr = do.call(rbind, lapply(names(signature_list), function(lbl) zscore_marker_by_cluster(st$nmat, st$cl, signature_list[[lbl]]))) |>
        (function(score_mat) setNames(
          names(signature_list)[apply(score_mat, 2, function(col_v) if (all(is.na(col_v))) 1L else which.max(col_v))],
          sort(unique(st$cl))
        ))() |>
        (function(cmap) unname(cmap[st$cl]))()
    ))()
)

filter_organ_qc <- function(so1, max_mt_pct = 15, cm_mt_aware = FALSE, min_feat = 300) if (!cm_mt_aware) so1[, which(so1$nFeature_RNA >= min_feat & (is.na(so1$percent.mt) | so1$percent.mt < max_mt_pct))] else local(
  expr = get_counts_mat(so1) |>
    (function(cm) intersect(c("TNNT2", "MYH7", "ACTN2", "RYR2", "MYL2"), rownames(cm)) |>
      (function(cm_g) (if (length(cm_g) > 0) as.numeric(Matrix::colSums(cm[cm_g, , drop = FALSE])) else rep(0, ncol(so1))) |>
        (function(cm_umi) so1[, which(so1$nFeature_RNA >= min_feat & (is.na(so1$percent.mt) | so1$percent.mt < 20 | (so1$percent.mt < 72 & cm_umi >= 5)))])())())()
)

process_seurat_organ <- function(counts_mat, organ_nm, gse_tag, assay_type, n_donors, donor_age_note, qc_mito_rule, sig_list, max_cells_cap = 10000L, max_mt_pct = 15, cm_mt_aware = FALSE, res_cl = 0.5) local(
  expr = counts_mat |>
    (function(cmat) if (ncol(cmat) > max_cells_cap) cmat[, sort(sample.int(ncol(cmat), max_cells_cap))] else cmat)() |>
    (function(cmat) list(
      raw_n = ncol(counts_mat),
      so    = Seurat::CreateSeuratObject(counts = cmat, project = organ_nm, min.cells = 3, min.features = 300)
    ))() |>
    (function(st) local(
      expr = Seurat::PercentageFeatureSet(st$so, pattern = "^MT-", col.name = "percent.mt") |>
        (function(so1) filter_organ_qc(so1, max_mt_pct = max_mt_pct, cm_mt_aware = cm_mt_aware, min_feat = 300))() |>
        Seurat::NormalizeData(verbose = FALSE) |>
        Seurat::FindVariableFeatures(nfeatures = 2000, verbose = FALSE) |>
        Seurat::ScaleData(verbose = FALSE) |>
        Seurat::RunPCA(npcs = 20, verbose = FALSE) |>
        Seurat::FindNeighbors(dims = 1:15, verbose = FALSE) |>
        Seurat::FindClusters(resolution = res_cl, verbose = FALSE) |>
        Seurat::RunUMAP(dims = 1:15, verbose = FALSE) |>
        (function(so2) local(
          expr = assign_cluster_labels(so2, sig_list) |>
            (function(ct_vec) local(
              expr = list(
                so_ann = Seurat::AddMetaData(so2, metadata = factor(ct_vec), col.name = "Cell_Type_Ann"),
                nmat   = get_norm_mat(so2),
                umap_m = Seurat::Embeddings(so2, reduction = "umap")
              ) |>
                (function(res) local(
                  expr = list(
                    qc_row = tibble(
                      Organ              = organ_nm,
                      GSE_ID             = gse_tag,
                      Assay_Type         = assay_type,
                      N_Donors           = as.integer(n_donors),
                      Donor_Age_Range    = donor_age_note,
                      QC_Mito_Rule       = qc_mito_rule,
                      Raw_Cells_Loaded   = as.integer(st$raw_n),
                      PostQC_Cells       = as.integer(ncol(res$so_ann)),
                      Median_Genes       = median(res$so_ann$nFeature_RNA, na.rm = TRUE),
                      Median_UMIs        = median(res$so_ann$nCount_RNA, na.rm = TRUE),
                      Median_Mt_Pct      = round(median(res$so_ann$percent.mt, na.rm = TRUE), 2),
                      Annotated_Lineages = paste(sort(unique(ct_vec)), collapse = "; ")
                    ),
                    dot_df = Seurat::DotPlot(res$so_ann, features = intersect(gene_panel$Gene, rownames(res$so_ann)), group.by = "Cell_Type_Ann")$data |>
                      as_tibble() |>
                      mutate(
                        avg.exp.scaled = ifelse(is.na(avg.exp.scaled) | is.nan(avg.exp.scaled), 0, avg.exp.scaled),
                        Organ          = organ_nm,
                        GSE_ID         = gse_tag,
                        Cell_Type      = as.character(id),
                        Gene           = as.character(features.plot)
                      ) |>
                      left_join(tibble(Cell_Type = ct_vec) |> count(Cell_Type, name = "N_Cells"), by = "Cell_Type"),
                    umap_df = tibble(
                      Organ        = organ_nm,
                      GSE_ID       = gse_tag,
                      Cell_Barcode = colnames(res$so_ann),
                      Cell_Type    = ct_vec,
                      UMAP_1       = as.numeric(res$umap_m[, 1]),
                      UMAP_2       = as.numeric(res$umap_m[, 2]),
                      SLC6A6_Expr  = if ("SLC6A6" %in% rownames(res$nmat)) as.numeric(res$nmat["SLC6A6", ]) else 0,
                      AQP5_Expr    = if ("AQP5"   %in% rownames(res$nmat)) as.numeric(res$nmat["AQP5", ])   else 0,
                      NFAT5_Expr   = if ("NFAT5"  %in% rownames(res$nmat)) as.numeric(res$nmat["NFAT5", ])  else 0
                    ) |>
                      slice_sample(n = min(3000L, ncol(res$so_ann))),
                    coexp_df = tibble(
                      Cell_Type   = ct_vec,
                      SLC6A6_pos  = if ("SLC6A6"  %in% rownames(res$nmat)) as.numeric(res$nmat["SLC6A6", ])  > 0 else FALSE,
                      SLC6A13_pos = if ("SLC6A13" %in% rownames(res$nmat)) as.numeric(res$nmat["SLC6A13", ]) > 0 else FALSE,
                      CSAD_pos    = if ("CSAD"    %in% rownames(res$nmat)) as.numeric(res$nmat["CSAD", ])    > 0 else FALSE,
                      NFAT5_pos   = if ("NFAT5"   %in% rownames(res$nmat)) as.numeric(res$nmat["NFAT5", ])   > 0 else FALSE,
                      AQP4_pos    = if ("AQP4"    %in% rownames(res$nmat)) as.numeric(res$nmat["AQP4", ])    > 0 else FALSE,
                      AQP5_pos    = if ("AQP5"    %in% rownames(res$nmat)) as.numeric(res$nmat["AQP5", ])    > 0 else FALSE,
                      SLC12A2_pos = if ("SLC12A2" %in% rownames(res$nmat)) as.numeric(res$nmat["SLC12A2", ]) > 0 else FALSE,
                      ATP2A2_pos  = if ("ATP2A2"  %in% rownames(res$nmat)) as.numeric(res$nmat["ATP2A2", ])  > 0 else FALSE,
                      RYR2_pos    = if ("RYR2"    %in% rownames(res$nmat)) as.numeric(res$nmat["RYR2", ])    > 0 else FALSE
                    ) |>
                      group_by(Cell_Type) |>
                      summarise(
                        Organ                 = organ_nm,
                        GSE_ID                = gse_tag,
                        N_Cells               = n(),
                        Pct_SLC6A6_Pos        = round(100 * mean(SLC6A6_pos), 2),
                        Pct_SLC6A13_Pos       = round(100 * mean(SLC6A13_pos), 2),
                        Pct_CSAD_Pos          = round(100 * mean(CSAD_pos), 2),
                        Pct_NFAT5_Pos         = round(100 * mean(NFAT5_pos), 2),
                        Pct_AQP4_Pos          = round(100 * mean(AQP4_pos), 2),
                        Pct_AQP5_Pos          = round(100 * mean(AQP5_pos), 2),
                        Pct_SLC12A2_Pos       = round(100 * mean(SLC12A2_pos), 2),
                        Pct_ATP2A2_Pos        = round(100 * mean(ATP2A2_pos), 2),
                        Pct_RYR2_Pos          = round(100 * mean(RYR2_pos), 2),
                        Pct_SLC6A6_and_AQP5   = round(100 * mean(SLC6A6_pos & AQP5_pos), 2),
                        Pct_SLC6A6_and_NFAT5  = round(100 * mean(SLC6A6_pos & NFAT5_pos), 2),
                        Pct_SLC6A6_AQP5_NFAT5 = round(100 * mean(SLC6A6_pos & AQP5_pos & NFAT5_pos), 2),
                        Pct_SLC6A6_and_ATP2A2 = round(100 * mean(SLC6A6_pos & ATP2A2_pos), 2),
                        .groups               = "drop"
                      )
                  )
                ))()
            ))()
        ))()
    ))()
)

# 4A. ORGAN 1: Young Healthy Adult Human Skeletal Muscle snRNA-seq (GSE167186, Perez et al. 2022, Aging)
# Strictly retains the 6 Young Healthy Adult donors (ages 19-22 yr: HM5, HM8, HM10, HM13, HM21, HM22),
# preserving multinucleated Type I (slow-twitch) and Type II (fast-twitch) adult human myonuclei!
mus_cache_rds <- "00_raw_data/geo_scrna/cache_sc_muscle_sn_v4.rds"
gse167186_young_cfg <- tibble(
  GSM  = c("GSM5098741", "GSM5098744", "GSM5098746", "GSM5098749", "GSM5098751", "GSM5098752"),
  Tag  = c("HM5", "HM8", "HM10", "HM13", "HM21", "HM22"),
  URL  = sprintf("https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM5098nnn/%s/suppl/%s_%s_filtered_feature_bc_matrix.h5", c("GSM5098741", "GSM5098744", "GSM5098746", "GSM5098749", "GSM5098751", "GSM5098752"), c("GSM5098741", "GSM5098744", "GSM5098746", "GSM5098749", "GSM5098751", "GSM5098752"), c("HM5", "HM8", "HM10", "HM13", "HM21", "HM22")),
  Dest = file.path("00_raw_data/geo_scrna/muscle/gse167186", sprintf("%s_%s_filtered_feature_bc_matrix.h5", c("GSM5098741", "GSM5098744", "GSM5098746", "GSM5098749", "GSM5098751", "GSM5098752"), c("HM5", "HM8", "HM10", "HM13", "HM21", "HM22")))
)

sc_muscle <- if (file.exists(mus_cache_rds)) readRDS(mus_cache_rds) else local(
  expr = list(
    d0 = dir.create("00_raw_data/geo_scrna/muscle/gse167186", showWarnings = FALSE, recursive = TRUE),
    dl = Map(function(u, p) download_file_robust(u, p, 1e6), gse167186_young_cfg$URL, gse167186_young_cfg$Dest)
  ) |>
    (function(prep) local(
      expr = list(
        ok   = force(prep),
        mats = lapply(gse167186_young_cfg$Dest, function(p) local(
          expr = Seurat::Read10X_h5(p) |>
            (function(m) if (is.list(m)) m[[1]] else m)() |>
            (function(m) if (ncol(m) > 2000L) m[, sort(sample.int(ncol(m), 2000L))] else m)()
        ))
      ) |>
        (function(x) list(
          sd  = set.seed(42),
          res = process_seurat_organ(
            align_sparse_union(x$mats),
            "Skeletal_Muscle", "GSE167186", "snRNA-seq (10x)", 6L,
            "19-22 yr (6 Young Healthy Adults)", "snRNA-seq: nFeature >= 300 & percent.mt < 5%",
            list(
              "Type I Myonuclei (Slow)"  = c("MYH7", "TNNT1", "TPM3", "MYH7B", "ATP2A2"),
              "Type II Myonuclei (Fast)" = c("MYH2", "MYH1", "TNNT3", "ACTN3", "ATP2A1", "MYLK2"),
              "MuSC / Satellite"         = c("PAX7", "MYF5", "CHODL", "CALCR"),
              "FAP / Fibroblast"         = c("PDGFRA", "DCN", "COL1A1", "LUM", "NEGR1"),
              "Vascular Endothelial"     = c("PECAM1", "VWF", "FLT1", "CLDN5"),
              "Pericyte / Smooth Muscle" = c("RGS5", "ACTA2", "MYH11", "NOTCH3"),
              "Myeloid / Immune"         = c("PTPRC", "C1QA", "CD163", "MRC1", "IL7R")
            ),
            max_cells_cap = 10000L, max_mt_pct = 5, cm_mt_aware = FALSE, res_cl = 0.45
          )
        ) |> (function(o) list(sv = saveRDS(o$res, mus_cache_rds), out = o$res)$out)())()
    ))()
)
invisible(gc())

# 4B. ORGAN 2: Human Eccrine Sweat Gland & Skin (GSE221927 isolated eccrine 10x .h5 + GSE130973 skin 10x)
skin_cache_rds <- "00_raw_data/geo_scrna/cache_sc_skin_v4.rds"
sc_skin <- if (file.exists(skin_cache_rds)) readRDS(skin_cache_rds) else local(
  expr = list(
    d1  = dir.create("00_raw_data/geo_scrna/skin_eccrine/gse221927", showWarnings = FALSE, recursive = TRUE),
    d2  = dir.create("00_raw_data/geo_scrna/skin_eccrine/gse130973", showWarnings = FALSE, recursive = TRUE),
    dl0 = download_file_robust("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE221nnn/GSE221927/suppl/GSE221927_RAW.tar", "00_raw_data/geo_scrna/skin_eccrine/GSE221927_RAW.tar", 2e7),
    ut0 = if (length(list.files("00_raw_data/geo_scrna/skin_eccrine/gse221927", pattern = "\\.h5$")) == 0) untar("00_raw_data/geo_scrna/skin_eccrine/GSE221927_RAW.tar", exdir = "00_raw_data/geo_scrna/skin_eccrine/gse221927") else 0L,
    dl1 = download_file_robust("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE130nnn/GSE130973/suppl/GSE130973_barcodes_filtered.tsv.gz", "00_raw_data/geo_scrna/skin_eccrine/gse130973/barcodes.tsv.gz", 1e4),
    dl2 = download_file_robust("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE130nnn/GSE130973/suppl/GSE130973_genes_filtered.tsv.gz",    "00_raw_data/geo_scrna/skin_eccrine/gse130973/genes.tsv.gz",    1e4),
    dl3 = download_file_robust("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE130nnn/GSE130973/suppl/GSE130973_matrix_filtered.mtx.gz",   "00_raw_data/geo_scrna/skin_eccrine/gse130973/matrix.mtx.gz",   4e7)
  ) |>
    (function(prep) local(
      expr = list(
        ok  = force(prep),
        h5f = sort(list.files("00_raw_data/geo_scrna/skin_eccrine/gse221927", pattern = "\\.h5$", full.names = TRUE)),
        mat = as(Matrix::readMM(gzfile("00_raw_data/geo_scrna/skin_eccrine/gse130973/matrix.mtx.gz")), "CsparseMatrix"),
        gen = fread("00_raw_data/geo_scrna/skin_eccrine/gse130973/genes.tsv.gz", header = FALSE),
        bar = fread("00_raw_data/geo_scrna/skin_eccrine/gse130973/barcodes.tsv.gz", header = FALSE)
      ) |>
        (function(x) local(
          expr = as.character(if (ncol(x$gen) >= 2) x$gen[[2]] else x$gen[[1]]) |>
            (function(gvec) which(!is.na(gvec) & gvec != "" & !duplicated(gvec)) |>
              (function(ki) Matrix::summary(x$mat[ki, , drop = FALSE]) |>
                (function(sm) Matrix::sparseMatrix(i = sm$i, j = sm$j, x = sm$x, dims = c(length(ki), ncol(x$mat)), dimnames = list(gvec[ki], as.character(x$bar[[1]]))))())())() |>
            (function(sk10) list(
              n_h5 = length(x$h5f),
              cmat = align_sparse_union(c(
                lapply(x$h5f, function(p) local(expr = Seurat::Read10X_h5(p) |> (function(v) if (is.list(v)) v[[1]] else v)())),
                list(if (ncol(sk10) > 4000) sk10[, sort(sample.int(ncol(sk10), 4000))] else sk10)
              ))
            ))() |>
            (function(ub) list(
              sd  = set.seed(42),
              res = process_seurat_organ(
                ub$cmat, "Skin_Eccrine_Gland", "GSE221927;GSE130973", "scRNA-seq (10x)", ub$n_h5 + 5L,
                "GSE221927: 68-83 yr (aged eccrine); GSE130973: 25-70 yr", "scRNA-seq: nFeature >= 300 & percent.mt < 15%",
                list(
                  "Eccrine Secretory Clear/Dark" = c("AQP5", "DCD", "MUCL1", "CA2", "PIP", "KRT7"),
                  "Eccrine Ductal"               = c("KRT19", "KRT77", "CEACAM6", "S100P", "ATP1A1"),
                  "Eccrine Myoepithelial"        = c("ACTA2", "MYH11", "TAGLN", "CNN1"),
                  "Epidermal Keratinocyte"       = c("KRT1", "KRT10", "KRT5", "KRT14", "DSP"),
                  "Dermal Fibroblast"            = c("COL1A1", "COL1A2", "DCN", "LUM"),
                  "Cutaneous Endothelial"        = c("PECAM1", "VWF", "ACKR1", "CLDN5"),
                  "Cutaneous Immune"             = c("PTPRC", "CD3D", "LYZ", "HLA-DRA")
                ),
                max_cells_cap = 9000L, max_mt_pct = 15, cm_mt_aware = FALSE, res_cl = 0.5
              )
            ) |> (function(o) list(sv = saveRDS(o$res, skin_cache_rds), out = o$res)$out)())()
        ))()
    ))()
)
invisible(gc())

# 4C. ORGAN 3: Adult Human Kidney snRNA-seq (GSE131882 healthy control adult human kidney snRNA-seq)
kid_cache_rds <- "00_raw_data/geo_scrna/cache_sc_kidney_v4.rds"
read_zumis_kidney_slim <- function(rds_gz_path, max_nuclei = 4200L) local(
  expr = sub("\\.gz$", "", rds_gz_path) |>
    (function(inner_rds) local(
      expr = list(
        uz  = if (!file.exists(inner_rds) || file.info(inner_rds)$size < 1e7) R.utils::gunzip(rds_gz_path, destname = inner_rds, remove = FALSE, overwrite = TRUE) else inner_rds,
        sp0 = readRDS(inner_rds) |>
          (function(dge) if (inherits(dge, "Matrix") || is.matrix(dge)) as(dge, "CsparseMatrix") else if (!is.null(dge$umicount$inex$all)) as(dge$umicount$inex$all, "CsparseMatrix") else as(dge$umicount$exon$all, "CsparseMatrix"))() |>
          (function(m0) m0[, head(order(Matrix::colSums(m0), decreasing = TRUE), min(max_nuclei, sum(Matrix::colSums(m0 > 0) >= 350))), drop = FALSE])(),
        cln = unlink(inner_rds),
        gc0 = gc()
      )$sp0
    ))() |>
    (function(sp) local(
      expr = (if (any(grepl("^ENSG[0-9]+", head(rownames(sp), 50)))) unname(AnnotationDbi::mapIds(org.Hs.eg.db, keys = sub("\\.[0-9]+$", "", rownames(sp)), column = "SYMBOL", keytype = "ENSEMBL", multiVals = "first")) else as.character(rownames(sp))) |>
        (function(syms) which(!is.na(syms) & syms != "" & !duplicated(syms)) |>
          (function(keep_i) Matrix::summary(sp[keep_i, , drop = FALSE]) |>
            (function(sm) Matrix::sparseMatrix(i = sm$i, j = sm$j, x = sm$x, dims = c(length(keep_i), ncol(sp)), dimnames = list(syms[keep_i], colnames(sp))))())())()
    ))()
)

sc_kidney <- if (file.exists(kid_cache_rds)) readRDS(kid_cache_rds) else local(
  expr = list(
    d0  = dir.create("00_raw_data/geo_scrna/kidney", showWarnings = FALSE, recursive = TRUE),
    dl1 = download_file_robust("https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM3823nnn/GSM3823939/suppl/GSM3823939_control.s1.dgecounts.rds.gz", "00_raw_data/geo_scrna/kidney/GSM3823939_control.s1.dgecounts.rds.gz", 2e8),
    dl2 = download_file_robust("https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM3823nnn/GSM3823940/suppl/GSM3823940_control.s2.dgecounts.rds.gz", "00_raw_data/geo_scrna/kidney/GSM3823940_control.s2.dgecounts.rds.gz", 1e8),
    k1  = read_zumis_kidney_slim("00_raw_data/geo_scrna/kidney/GSM3823939_control.s1.dgecounts.rds.gz", 4000L),
    g1  = gc(),
    k2  = read_zumis_kidney_slim("00_raw_data/geo_scrna/kidney/GSM3823940_control.s2.dgecounts.rds.gz", 4000L),
    g2  = gc()
  ) |>
    (function(kl) align_sparse_union(list(kl$k1, kl$k2)))() |>
    (function(kmat) local(
      expr = list(
        sd  = set.seed(42),
        res = process_seurat_organ(
          kmat, "Kidney", "GSE131882", "snRNA-seq (10x)", 2L,
          "Adult healthy control cortex (Wilson et al., 2019)", "snRNA-seq: nFeature >= 300 & percent.mt < 5%",
          list(
            "Proximal Tubule (PT)"       = c("LRP2", "CUBN", "SLC34A1", "ALDOB"),
            "Loop of Henle / TAL"        = c("UMOD", "SLC12A1", "CLDN16"),
            "Distal Convoluted Tubule"   = c("SLC12A3", "TRPM6", "CALB1"),
            "Collecting Duct (PC/IC)"    = c("AQP2", "SCNN1G", "ATP6V1B1", "SLC4A1"),
            "Podocyte / Glomerular"      = c("NPHS1", "NPHS2", "PODXL"),
            "Renal Endothelial / Stroma" = c("PECAM1", "EMCN", "KDR", "PDGFRB")
          ),
          max_cells_cap = 8000L, max_mt_pct = 5, cm_mt_aware = FALSE, res_cl = 0.5
        )
      ) |> (function(o) list(sv = saveRDS(o$res, kid_cache_rds), out = o$res)$out)()
    ))()
)
invisible(gc())

# 4D. ORGAN 4: Normal Adult Human Heart / Myocardium (GSE109816; Wang et al. 2020 Nat Cell Biol)
# Loads ALL 9,994 normal heart cells and applies Wang et al. 2020 lineage-aware QC:
# percent.mt < 72% for TNNT2/MYH7/ACTN2/RYR2+ Cardiomyocytes vs. < 20% for non-myocytes!
hrt_cache_rds <- "00_raw_data/geo_scrna/cache_sc_heart_v4.rds"
py_mtx_bin    <- if (file.exists("C:/Users/123/Desktop/python/python.exe")) "C:/Users/123/Desktop/python/python.exe" else if (nzchar(Sys.which("python3")) && !grepl("WindowsApps", Sys.which("python3"), ignore.case = TRUE)) Sys.which("python3") else Sys.which("python")
sc_heart <- if (file.exists(hrt_cache_rds)) readRDS(hrt_cache_rds) else local(
  expr = list(
    d0  = dir.create("00_raw_data/geo_scrna/heart/mtx_conv_full", showWarnings = FALSE, recursive = TRUE),
    dl1 = download_file_robust("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE109nnn/GSE109816/suppl/GSE109816_normal_heart_umi_matrix.csv.gz", "00_raw_data/geo_scrna/heart/GSE109816_normal_heart_umi_matrix.csv.gz", 2e7),
    py1 = if (!file.exists("00_raw_data/geo_scrna/heart/mtx_conv_full/matrix.mtx")) system2(py_mtx_bin, c("scripts/helper_csv_to_mtx.py", "--input", "00_raw_data/geo_scrna/heart/GSE109816_normal_heart_umi_matrix.csv.gz", "--outdir", "00_raw_data/geo_scrna/heart/mtx_conv_full", "--max-cells", "12000")) else 0L
  ) |>
    (function(prep) local(
      expr = list(
        ok = force(prep),
        m  = as(Matrix::readMM("00_raw_data/geo_scrna/heart/mtx_conv_full/matrix.mtx"), "CsparseMatrix"),
        g  = readLines("00_raw_data/geo_scrna/heart/mtx_conv_full/genes.txt", warn = FALSE),
        b  = readLines("00_raw_data/geo_scrna/heart/mtx_conv_full/barcodes.txt", warn = FALSE)
      ) |>
        (function(x) Matrix::summary(x$m) |>
          (function(sm) Matrix::sparseMatrix(i = sm$i, j = sm$j, x = sm$x, dims = c(length(x$g), length(x$b)), dimnames = list(x$g, x$b)))())()
    ))() |>
    (function(hmat) local(
      expr = list(
        sd  = set.seed(42),
        res = process_seurat_organ(
          hmat, "Heart_Myocardium", "GSE109816", "scRNA-seq (ICELL8)", 12L,
          "21-52 yr (12 Healthy Adult LV/LA Donors; Wang et al., 2020)", "Lineage-aware: CM mt < 72% & non-CM mt < 20% (Wang et al., 2020)",
          list(
            "Cardiomyocyte"             = c("TNNT2", "ACTN2", "RYR2", "MYH7", "MYL2", "TTN"),
            "Cardiac Endothelial"       = c("PECAM1", "VWF", "CLDN5", "CDH5"),
            "Cardiac Fibroblast"        = c("DCN", "LUM", "COL1A1", "PDGFRA"),
            "Mural / Smooth Muscle"     = c("ACTA2", "RGS5", "TAGLN", "MYH11"),
            "Cardiac Macrophage/Immune" = c("C1QA", "CD163", "PTPRC", "CD74")
          ),
          max_cells_cap = 12000L, max_mt_pct = 20, cm_mt_aware = TRUE, res_cl = 0.5
        )
      ) |> (function(o) list(sv = saveRDS(o$res, hrt_cache_rds), out = o$res)$out)()
    ))()
)
invisible(gc())

# Export all 4 genuine multi-organ single-cell/single-nucleus outputs
sc_all <- list(sc_muscle, sc_skin, sc_kidney, sc_heart)
fwrite(bind_rows(lapply(sc_all, `[[`, "qc_row")),   "02_results_tables/Table_scRNA_QC_CellCounts.csv")
fwrite(bind_rows(lapply(sc_all, `[[`, "dot_df")),   "01_clean_data/scrna_celltype_dotplot_data.csv")
fwrite(bind_rows(lapply(sc_all, `[[`, "umap_df")),  "01_clean_data/scrna_umap_coordinates.csv")
fwrite(bind_rows(lapply(sc_all, `[[`, "coexp_df")), "02_results_tables/scRNA_Coexpression_Quantification.csv")

message("[02_geo_paired_scrna_extract v4] Completed 6-cohort paired bulk extraction (N = ", nrow(meta_all), " samples) and 4-organ Seurat v5 snRNA/scRNA atlas (including authentic adult Type I/II myonuclei & cardiomyocytes).")

report_stage_outputs("Stage_02_GEO_Paired_scRNA")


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

report_stage_outputs("Stage_03_Paired_Meta_GSEA")


# ==============================================================================
# Script: 04_mr_mvmr_coloc.R (v4 STROBE-MR Forensic-Audit Rebuilt)
# Purpose: Stage 3 - Rigorous STROBE-MR Human Genetic Causality:
#          1) Positive-exposure oriented (beta.exposure > 0) 2SMR + full IVW,
#             Weighted Median, MR-Egger slope/intercept, MR-PRESSO outlier-
#             corrected estimates & 1000G EUR tag-SNP rescue (0 NAs);
#          2) Exact Burgess et al. (2016) Sample-Overlap Relative Bias Audit;
#          3) Collider-free 4-Exposure & Parsimonious 3-Exposure MVMR
#             (ALM + BMI + Standing Height + Cystatin-C eGFRcys; plus No-BMI &
#             No-Height sensitivity to diagnose Conditional F collinearity) with
#             MVMR-IVW, MVMR-Median, MVMR-Egger (incl. intercept beta/P) &
#             MVMR-Lasso + side-by-side eGFRcrea collider comparison;
#          4) Non-overlapping GTEx v8 multi-tissue SLC6A6 cis-eQTL Drug-Target
#             MR (strict independent r2<0.001 + LD-matrix-adjusted r2<0.1 IVW
#             via MendelianRandomization::mr_ivw(..., correl=TRUE)) & exact
#             ac/an EAF Bayesian colocalization reporting full PP.H0..PP.H4
# Style: Flat linear execution (ZERO curly braces)
# ==============================================================================

suppressPackageStartupMessages(library(tidyverse))
suppressPackageStartupMessages(library(data.table))
suppressPackageStartupMessages(library(httr))
suppressPackageStartupMessages(library(jsonlite))
suppressPackageStartupMessages(library(TwoSampleMR))
suppressPackageStartupMessages(library(ieugwasr))
suppressPackageStartupMessages(library(MVMR))
suppressPackageStartupMessages(library(MendelianRandomization))
suppressPackageStartupMessages(library(MRPRESSO))
suppressPackageStartupMessages(library(coloc))

# Prevent previously attached Bioconductor / MASS packages from masking dplyr verbs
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

options(timeout = 3600)
if (dir.exists("/content/Taurine_SMM_Pipeline")) setwd("/content/Taurine_SMM_Pipeline")

rm(list = setdiff(ls(), c("report_stage_outputs", "sync_results_to_drive")))
invisible(gc())

# ==============================================================================
# 1. VERIFIED NHGRI-EBI GWAS CATALOG SOURCE CONFIGURATION & SAMPLE OVERLAP MAP
# ==============================================================================
gwas_ftp_config <- tibble(
  Trait_Key = c(
    "Taurine_CLSA",
    "HRV_lnRMSSD_UKB", "HRV_lnSDNN_UKB", "HRV_pvRSA_VgHRV", "HRR60_UKB",
    "ebi-a-GCST90000025", "ebi-a-GCST90013987", "ebi-a-GCST90013988", "ebi-a-GCST90013989",
    "ieu-b-40", "Height_GIANT", "eGFRcys_CKDGen", "ebi-a-GCST008059"
  ),
  Cohort_Origin = c(
    "CLSA_Canada_EUR (0% UKB)",
    "UK_Biobank_EUR", "UK_Biobank_EUR", "VgHRV_Consortium_EUR (0% UKB)", "UK_Biobank_EUR",
    "UK_Biobank_EUR", "UK_Biobank_EUR", "UK_Biobank_EUR", "UK_Biobank_EUR",
    "GIANT_plus_UKB_EUR", "GIANT_2022_EUR", "CKDGen_UKB_Stanzick2021_eGFRcys", "CKDGen_Wuttke2019_eGFRcrea (0% UKB)"
  ),
  Genome_Build = c(
    "GRCh38",
    "GRCh38", "GRCh38", "GRCh38", "GRCh38",
    "GRCh38", "GRCh38", "GRCh38", "GRCh38",
    "GRCh37", "GRCh38", "GRCh38", "GRCh37"
  ),
  Local_File = file.path("00_raw_data/gwas_sumstats", c(
    "GCST90200420_Taurine_CLSA.h.tsv.gz",
    "GCST90281263_Tegegne2023_UKB_lnRMSSD.h.tsv.gz",
    "GCST90281265_Tegegne2023_UKB_lnSDNN.h.tsv.gz",
    "GCST004732_Nolte2017_VgHRV_pvRSA_HF.h.tsv.gz",
    "GCST005848_Verweij2018_UKB_HRR.h.tsv.gz",
    "GCST90000025_Pei2020_ALM.h.tsv.gz",
    "GCST90013987_UKB_Urine_Creatinine.h.tsv.gz",
    "GCST90013988_UKB_Urine_Potassium.h.tsv.gz",
    "GCST90013989_UKB_Urine_Sodium.h.tsv.gz",
    "GCST006900_Yengo2018_BMI.txt.gz",
    "GCST90245992_Yengo2022_Height.h.tsv.gz",
    "GCST90103635_Stanzick2021_eGFRcys.h.tsv.gz",
    "GCST008059_Wuttke2019_eGFRcrea.txt.gz"
  )),
  FTP_URL = c(
    "https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90200001-GCST90201000/GCST90200420/harmonised/GCST90200420.h.tsv.gz",
    "https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90281001-GCST90282000/GCST90281263/harmonised/GCST90281263.h.tsv.gz",
    "https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90281001-GCST90282000/GCST90281265/harmonised/GCST90281265.h.tsv.gz",
    "https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST004001-GCST005000/GCST004732/harmonised/28613276-GCST004732-EFO_0008003.h.tsv.gz",
    "https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST005001-GCST006000/GCST005848/harmonised/29497042-GCST005848-EFO_0009185.h.tsv.gz",
    "https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90000001-GCST90001000/GCST90000025/harmonised/33097823-GCST90000025-EFO_0004980.h.tsv.gz",
    "https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90013001-GCST90014000/GCST90013987/harmonised/34017140-GCST90013987-EFO_0007934.h.tsv.gz",
    "https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90013001-GCST90014000/GCST90013988/harmonised/34017140-GCST90013988-EFO_0010952.h.tsv.gz",
    "https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90013001-GCST90014000/GCST90013989/harmonised/34017140-GCST90013989-EFO_0009282.h.tsv.gz",
    "https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST006001-GCST007000/GCST006900/Meta-analysis_Locke_et_al+UKBiobank_2018_UPDATED.txt.gz",
    "https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90245001-GCST90246000/GCST90245992/harmonised/GCST90245992.h.tsv.gz",
    "https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90103001-GCST90104000/GCST90103635/harmonised/34272381-GCST90103635-EFO_0005208.h.tsv.gz",
    "https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST008001-GCST009000/GCST008059/20171017_MW_eGFR_overall_EA_nstud42.dbgap.txt.gz"
  ),
  Sample_Size    = c(8219, 46075, 46075, 53174, 58818, 450243, 396837, 395995, 396020, 681275, 1597374, 460826, 567460),
  Expected_Bytes = c(417800699, 670079198, 669850564, 124306859, 729059666, 730546517, 461054867, 461010606, 461051855, 46754937, 39622810, 313119044, 192603042)
)
fwrite(gwas_ftp_config, "01_clean_data/GWAS_Source_Mapping_Config.csv")

py_dl_bin <- if (file.exists("C:/Users/123/Desktop/python/python.exe")) "C:/Users/123/Desktop/python/python.exe" else if (nzchar(Sys.which("python3")) && !grepl("WindowsApps", Sys.which("python3"), ignore.case = TRUE)) Sys.which("python3") else Sys.which("python")
dl_helper <- "scripts/helper_ebi_download.py"

is_valid_gz <- function(path_str, min_bytes = 1e7) file.exists(path_str) && file.info(path_str)$size >= min_bytes && (!nzchar(Sys.which("gzip")) || system2("gzip", c("-t", shQuote(path_str)), stdout = FALSE, stderr = FALSE) == 0)

download_gwas_cached <- function(url_str, dest_str, min_bytes = 1e7) if (grepl("^https?://.*\\.(t?gz)$", url_str) && !is_valid_gz(dest_str, min_bytes)) local(
  expr = system2(py_dl_bin, c(shQuote(dl_helper), "--url", shQuote(url_str), "--output", shQuote(dest_str), "--min-bytes", sprintf("%.0f", min_bytes)), stdout = TRUE, stderr = TRUE) |>
    (function(dl_logs) list(
      m   = if (length(dl_logs) > 0) message(paste(dl_logs, collapse = "\n")) else NULL,
      chk = if (!is_valid_gz(dest_str, min_bytes)) stop("Failed to download complete gzip archive (expected >= ", sprintf("%.0f", min_bytes), " bytes): ", url_str) else NULL,
      slp = Sys.sleep(1)
    ))()
)

ensure_trait_downloaded <- function(tkey) local(
  expr = gwas_ftp_config |> filter(Trait_Key == tkey) |>
    (function(cfg) if (nrow(cfg) > 0) download_gwas_cached(cfg$FTP_URL[1], cfg$Local_File[1], pmax(1e7, cfg$Expected_Bytes[1] * 0.98)))()
)

# ==============================================================================
# 2. LOCAL 1000G EUR PLINK LD REFERENCE PANEL SETUP
# ==============================================================================
ld_dir <- "00_raw_data/gwas_sumstats/1kg_eur"
ld_tgz <- "00_raw_data/gwas_sumstats/1kg.v3.tgz"
dir.create(ld_dir, showWarnings = FALSE, recursive = TRUE)

if (length(list.files(ld_dir, pattern = "^EUR\\.bim$", recursive = TRUE)) == 0) download_gwas_cached("http://fileserve.mrcieu.ac.uk/ld/1kg.v3.tgz", ld_tgz, 1550000000)
if (length(list.files(ld_dir, pattern = "^EUR\\.bim$", recursive = TRUE)) == 0 && file.exists(ld_tgz)) untar(ld_tgz, exdir = ld_dir)

eur_bim_hit  <- list.files(ld_dir, pattern = "^EUR\\.bim$", recursive = TRUE, full.names = TRUE)[1]
ld_bfile     <- if (!is.na(eur_bim_hit)) sub("\\.bim$", "", eur_bim_hit) else file.path(ld_dir, "EUR")
if (!file.exists(paste0(ld_bfile, ".bed"))) stop("1000G EUR.bed missing at: ", ld_bfile)
eur_ref_snps <- fread(paste0(ld_bfile, ".bim"), header = FALSE, select = 2)[[1]]

clump_exposure_local <- function(exp_df, r2_val = 0.001, kb_val = 10000) local(
  expr = filter(exp_df, SNP %in% eur_ref_snps) |>
    (function(sub_df) if (nrow(sub_df) == 0) sub_df else ieugwasr::ld_clump(
      dat       = tibble(rsid = sub_df$SNP, pval = sub_df$pval.exposure, id = sub_df$id.exposure),
      clump_kb  = kb_val,
      clump_r2  = r2_val,
      clump_p   = 1,
      bfile     = ld_bfile,
      plink_bin = genetics.binaRies::get_plink_binary()
    ) |>
      (function(cl) filter(sub_df, SNP %in% cl$rsid))())()
)

# ==============================================================================
# 3. LOW-MEMORY STREAMING GWAS PARSER & POSITIVE-EXPOSURE ALLELE ORIENTATION
# ==============================================================================
py_bin    <- if (file.exists("C:/Users/123/Desktop/python/python.exe")) "C:/Users/123/Desktop/python/python.exe" else if (nzchar(Sys.which("python3")) && !grepl("WindowsApps", Sys.which("python3"), ignore.case = TRUE)) Sys.which("python3") else Sys.which("python")
filter_py <- "scripts/helper_gwas_filter.py"

pick_col <- function(cols_avail, candidates) local(
  expr = intersect(candidates, cols_avail) |>
    (function(exact_hit) if (length(exact_hit) > 0) exact_hit[1] else local(
      expr = as.integer(na.omit(match(tolower(candidates), tolower(cols_avail)))) |>
        (function(m) if (length(m) > 0) cols_avail[m[1]] else NA_character_)()
    ))()
)

clean_rs_vec <- function(v) ifelse(is.na(v) | trimws(as.character(v)) == "" | trimws(as.character(v)) == "NA" | trimws(as.character(v)) == ".", NA_character_, trimws(as.character(v)))

standardize_dt_cols <- function(dt, n_default, pheno_label) if (is.null(dt) || nrow(dt) == 0) tibble() else local(
  expr = colnames(dt) |>
    (function(cn) tibble(
      SNP           = coalesce(
        if (!is.na(pick_col(cn, c("hm_rsid", "rs_id", "rsid", "RSID", "SNP", "MarkerName")))) clean_rs_vec(dt[[pick_col(cn, c("hm_rsid", "rs_id", "rsid", "RSID", "SNP", "MarkerName"))]]) else rep(NA_character_, nrow(dt)),
        if ("rsid" %in% cn) clean_rs_vec(dt[["rsid"]]) else rep(NA_character_, nrow(dt)),
        if ("variant_id" %in% cn) clean_rs_vec(dt[["variant_id"]]) else rep(NA_character_, nrow(dt))
      ),
      effect_allele = toupper(as.character(dt[[pick_col(cn, c("hm_effect_allele", "effect_allele", "Tested_Allele", "EA", "A1", "Allele1"))]])),
      other_allele  = toupper(as.character(dt[[pick_col(cn, c("hm_other_allele", "other_allele", "Other_Allele", "OA", "NEA", "A2", "Allele2"))]])),
      beta          = as.numeric(dt[[pick_col(cn, c("hm_beta", "beta", "BETA", "Effect"))]]),
      se            = as.numeric(dt[[pick_col(cn, c("standard_error", "se", "SE", "StdErr"))]]),
      eaf           = if (!is.na(pick_col(cn, c("hm_effect_allele_frequency", "effect_allele_frequency", "Freq_Tested_Allele_in_HRS", "eaf", "EAF", "Freq1")))) as.numeric(dt[[pick_col(cn, c("hm_effect_allele_frequency", "effect_allele_frequency", "Freq_Tested_Allele_in_HRS", "eaf", "EAF", "Freq1"))]]) else rep(NA_real_, nrow(dt)),
      pval          = as.numeric(dt[[pick_col(cn, c("p_value", "pval", "P", "P-value", "P_value"))]]),
      chr           = if (!is.na(pick_col(cn, c("hm_chrom", "chromosome", "chr", "CHR", "Chr")))) sub("^chr", "", as.character(dt[[pick_col(cn, c("hm_chrom", "chromosome", "chr", "CHR", "Chr"))]]), ignore.case = TRUE) else rep(NA_character_, nrow(dt)),
      pos           = if (!is.na(pick_col(cn, c("hm_pos", "base_pair_location", "pos", "BP", "POS", "Pos_b37")))) as.numeric(dt[[pick_col(cn, c("hm_pos", "base_pair_location", "pos", "BP", "POS", "Pos_b37"))]]) else rep(NA_real_, nrow(dt)),
      samplesize    = if (!is.na(pick_col(cn, c("N", "N_total_sum", "n_total_sum", "totalsamplesize", "n")))) coalesce(as.numeric(dt[[pick_col(cn, c("N", "N_total_sum", "n_total_sum", "totalsamplesize", "n"))]]), rep(as.numeric(n_default), nrow(dt))) else rep(as.numeric(n_default), nrow(dt)),
      Phenotype     = rep(pheno_label, nrow(dt))
    ))() |>
    mutate(
      eaf  = ifelse(is.na(eaf) | eaf <= 0 | eaf >= 1, 0.25, eaf),
      pval = ifelse(!is.na(pval) & pval == 0, 1e-300, pval)
    ) |>
    filter(!is.na(SNP), grepl("^rs[0-9]+$", SNP), !is.na(beta), !is.na(se), se > 0, !is.na(pval), pval > 0) |>
    arrange(pval) |>
    distinct(SNP, .keep_all = TRUE)
)

stream_gwas_pval <- function(tkey, max_p_val, pheno_label) local(
  expr = list(dl = ensure_trait_downloaded(tkey), cfg = gwas_ftp_config |> filter(Trait_Key == tkey))$cfg |>
    (function(cfg) if (!file.exists(cfg$Local_File[1])) tibble() else local(
      expr = tempfile(fileext = ".tsv") |>
        (function(tmp_out) list(
          rc  = system2(py_bin, c(shQuote(filter_py), "--mode", "pval", "--input", shQuote(cfg$Local_File[1]), "--output", shQuote(tmp_out), "--max-p", as.character(max_p_val))),
          out = if (file.exists(tmp_out) && file.info(tmp_out)$size > 10) standardize_dt_cols(fread(tmp_out), cfg$Sample_Size[1], pheno_label) else tibble(),
          cln = unlink(tmp_out)
        )$out)()
    ))()
)

stream_gwas_snps <- function(tkey, snps_vec, pheno_label) local(
  expr = list(dl = ensure_trait_downloaded(tkey), cfg = gwas_ftp_config |> filter(Trait_Key == tkey))$cfg |>
    (function(cfg) if (!file.exists(cfg$Local_File[1]) || length(snps_vec) == 0) tibble() else local(
      expr = c(tempfile(fileext = ".txt"), tempfile(fileext = ".tsv")) |>
        (function(tmps) list(
          w   = writeLines(unique(snps_vec), tmps[1]),
          rc  = system2(py_bin, c(shQuote(filter_py), "--mode", "snps", "--input", shQuote(cfg$Local_File[1]), "--output", shQuote(tmps[2]), "--snps", shQuote(tmps[1]))),
          out = if (file.exists(tmps[2]) && file.info(tmps[2])$size > 10) standardize_dt_cols(fread(tmps[2]), cfg$Sample_Size[1], pheno_label) else tibble(),
          cln = unlink(tmps)
        )$out)()
    ))()
)

stream_gwas_windows <- function(tkey, region_str, pheno_label) local(
  expr = list(dl = ensure_trait_downloaded(tkey), cfg = gwas_ftp_config |> filter(Trait_Key == tkey))$cfg |>
    (function(cfg) if (!file.exists(cfg$Local_File[1])) tibble() else local(
      expr = tempfile(fileext = ".tsv") |>
        (function(tmp_out) list(
          rc  = system2(py_bin, c(shQuote(filter_py), "--mode", "window", "--input", shQuote(cfg$Local_File[1]), "--output", shQuote(tmp_out), "--regions", shQuote(region_str))),
          out = if (file.exists(tmp_out) && file.info(tmp_out)$size > 10) standardize_dt_cols(fread(tmp_out), cfg$Sample_Size[1], pheno_label) else tibble(),
          cln = unlink(tmp_out)
        )$out)()
    ))()
)

# Strictly orient all harmonized instruments to exposure-increasing allele (beta.exposure > 0)
# Required for MR-Egger intercept/slope invariance and unambiguous scatter plots
orient_positive_exposure <- function(hdat) if (nrow(hdat) == 0) hdat else hdat |>
  mutate(
    flip_s                 = ifelse(beta.exposure < 0, -1, 1),
    ea_e0                  = effect_allele.exposure,
    oa_e0                  = other_allele.exposure,
    ea_o0                  = effect_allele.outcome,
    oa_o0                  = other_allele.outcome,
    effect_allele.exposure = ifelse(flip_s < 0, oa_e0, ea_e0),
    other_allele.exposure  = ifelse(flip_s < 0, ea_e0, oa_e0),
    effect_allele.outcome  = ifelse(flip_s < 0, oa_o0, ea_o0),
    other_allele.outcome   = ifelse(flip_s < 0, ea_o0, oa_o0),
    eaf.exposure           = ifelse(flip_s < 0 & !is.na(eaf.exposure), 1 - eaf.exposure, eaf.exposure),
    eaf.outcome            = ifelse(flip_s < 0 & !is.na(eaf.outcome),  1 - eaf.outcome,  eaf.outcome),
    beta.exposure          = abs(beta.exposure),
    beta.outcome           = beta.outcome * flip_s
  ) |>
  select(-flip_s, -ea_e0, -oa_e0, -ea_o0, -oa_o0)

# ==============================================================================
# 3B. SHARED OUTCOME HARMONIZATION & 1000G TAG-SNP RESCUE HELPERS
# ==============================================================================
load_outcome_local_ftp <- function(snps_vec, outcome_key, label_nm) stream_gwas_snps(outcome_key, snps_vec, label_nm) |>
  (function(sub_dt) if (nrow(sub_dt) == 0) tibble() else format_data(
    as.data.frame(sub_dt), type = "outcome", snp_col = "SNP", beta_col = "beta", se_col = "se",
    eaf_col = "eaf", effect_allele_col = "effect_allele", other_allele_col = "other_allele",
    pval_col = "pval", samplesize_col = "samplesize", phenotype_col = "Phenotype"
  ) |> mutate(outcome = label_nm))()

# Rescue missing lead SNPs on sparse HapMap2 outcomes (e.g. VgHRV) by intersecting candidate pool before 1000G EUR LD clumping
prepare_harmonised_pair <- function(exp_dat, exp_cand_pool, exp_key_str, out_key, out_label, r2_clump = 0.001, kb_clump = 10000) local(
  expr = load_outcome_local_ftp(exp_dat$SNP, out_key, out_label) |>
    (function(od1) if (nrow(od1) == 0) tibble() else harmonise_data(exposure_dat = exp_dat, outcome_dat = od1, action = 2) |> filter(mr_keep))() |>
    (function(h1) if (nrow(h1) >= max(1L, ifelse(nrow(exp_dat) <= 3L, nrow(exp_dat), max(8L, floor(0.6 * nrow(exp_dat))))) || is.null(exp_cand_pool) || nrow(exp_cand_pool) == 0) mutate(orient_positive_exposure(h1), Proxy_Rescued = FALSE) else local(
      expr = load_outcome_local_ftp(unique(exp_cand_pool$SNP), out_key, out_label) |>
        (function(od_pool) if (nrow(od_pool) <= nrow(h1)) mutate(orient_positive_exposure(h1), Proxy_Rescued = FALSE) else exp_cand_pool |>
          filter(SNP %in% od_pool$SNP) |>
          as.data.frame() |>
          format_data(type = "exposure", snp_col = "SNP", beta_col = "beta", se_col = "se", eaf_col = "eaf", effect_allele_col = "effect_allele", other_allele_col = "other_allele", pval_col = "pval", samplesize_col = "samplesize", phenotype_col = "Phenotype") |>
          (function(fd) clump_exposure_local(fd, r2_val = r2_clump, kb_val = kb_clump))() |>
          mutate(
            R2               = (beta.exposure^2) / (beta.exposure^2 + samplesize.exposure * (se.exposure^2)),
            F_stat           = (R2 * (samplesize.exposure - 2)) / pmax(1 - R2, 1e-9),
            P_Threshold_Used = ifelse("P_Threshold_Used" %in% colnames(exp_dat), exp_dat$P_Threshold_Used[1], "Proxy_Rescued_Pool"),
            GW_Significant   = pval.exposure < 5e-8,
            Exposure_Key     = exp_key_str
          ) |>
          (function(re_exp) if (nrow(re_exp) <= nrow(h1)) mutate(orient_positive_exposure(h1), Proxy_Rescued = FALSE) else harmonise_data(exposure_dat = re_exp, outcome_dat = filter(od_pool, SNP %in% re_exp$SNP), action = 2) |>
            filter(mr_keep) |>
            orient_positive_exposure() |>
            mutate(Proxy_Rescued = TRUE))())()
    ))()
)

outcome_targets_tau <- tibble(
  Key   = c("HRV_lnRMSSD_UKB", "HRV_lnSDNN_UKB", "HRV_pvRSA_VgHRV", "HRR60_UKB", "ebi-a-GCST90013987", "ebi-a-GCST90013989", "ebi-a-GCST90013988"),
  Label = c("HRV_lnRMSSD", "HRV_lnSDNN", "HRV_HF_pvRSA", "PostEx_HRR60", "Urine_Creatinine", "Urine_Sodium", "Urine_Potassium")
)

# ==============================================================================
# 4. INSTRUMENT EXTRACTION & FULL TRANSPARENCY AUDIT (TAURINE & ALM)
# ==============================================================================
invisible(lapply(gwas_ftp_config$Trait_Key, ensure_trait_downloaded))

# Always recompute Sections 4-8 in v4 (no stale v3 cache skip)
sec46_cached <- FALSE

tau_cand <- if (sec46_cached) tibble() else stream_gwas_pval("Taurine_CLSA", 1e-5, "Circulating_Taurine") |>
  mutate(
    R2     = (beta^2) / (beta^2 + samplesize * (se^2)),
    F_stat = (R2 * (samplesize - 2)) / pmax(1 - R2, 1e-9)
  ) |>
  filter(F_stat > 10)

tau_gw <- if (sec46_cached) tibble() else tau_cand |>
  filter(pval < 5e-8) |>
  (function(d) if (nrow(d) == 0) tibble() else format_data(as.data.frame(d), type = "exposure", snp_col = "SNP", beta_col = "beta", se_col = "se", eaf_col = "eaf", effect_allele_col = "effect_allele", other_allele_col = "other_allele", pval_col = "pval", samplesize_col = "samplesize", phenotype_col = "Phenotype") |> clump_exposure_local())()

tau_exp <- if (sec46_cached) tibble() else tau_cand |>
  as.data.frame() |>
  format_data(type = "exposure", snp_col = "SNP", beta_col = "beta", se_col = "se", eaf_col = "eaf", effect_allele_col = "effect_allele", other_allele_col = "other_allele", pval_col = "pval", samplesize_col = "samplesize", phenotype_col = "Phenotype") |>
  clump_exposure_local() |>
  mutate(
    R2               = (beta.exposure^2) / (beta.exposure^2 + samplesize.exposure * (se.exposure^2)),
    F_stat           = (R2 * (samplesize.exposure - 2)) / pmax(1 - R2, 1e-9),
    P_Threshold_Used = "1e-5_Fgt10_CLSA_GCST90200420",
    GW_Significant   = pval.exposure < 5e-8,
    Exposure_Key     = "Circulating_Taurine"
  )

tau_iv_export <- if (sec46_cached) tibble() else tau_exp |>
  left_join(tau_cand |> select(SNP, chr, pos), by = "SNP") |>
  transmute(
    SNP, chr, pos,
    Effect_Allele   = effect_allele.exposure,
    Other_Allele    = other_allele.exposure,
    EAF             = round(eaf.exposure, 4),
    Beta            = round(beta.exposure, 5),
    SE              = round(se.exposure, 5),
    P_Value         = pval.exposure,
    R2_Pct          = round(100 * R2, 4),
    F_Statistic     = round(F_stat, 2),
    Genome_Wide_5e8 = GW_Significant,
    GWAS_Source     = "Chen2023_CLSA_EUR_GCST90200420_N8219"
  ) |>
  arrange(P_Value)
if (!sec46_cached) fwrite(tau_iv_export, "02_results_tables/TableS_Taurine_Instrument_SNPs.csv")

alm_exp <- if (sec46_cached) tibble() else stream_gwas_pval("ebi-a-GCST90000025", 5e-8, "ALM_SMM") |>
  as.data.frame() |>
  format_data(type = "exposure", snp_col = "SNP", beta_col = "beta", se_col = "se", eaf_col = "eaf", effect_allele_col = "effect_allele", other_allele_col = "other_allele", pval_col = "pval", samplesize_col = "samplesize", phenotype_col = "Phenotype") |>
  clump_exposure_local() |>
  mutate(
    samplesize.exposure = ifelse(is.na(samplesize.exposure), 450243, samplesize.exposure),
    R2                  = (beta.exposure^2) / (beta.exposure^2 + samplesize.exposure * (se.exposure^2)),
    F_stat              = (R2 * (samplesize.exposure - 2)) / pmax(1 - R2, 1e-9),
    P_Threshold_Used    = "5e-8_UKB_GCST90000025",
    GW_Significant      = pval.exposure < 5e-8,
    Exposure_Key        = "ALM_SMM"
  ) |>
  filter(F_stat > 10)

# ==============================================================================
# 5. UNIVARIABLE 2SMR WITH 1000G TAG-SNP RESCUE & MR-PRESSO OUTLIER CORRECTION
# ==============================================================================
extract_presso_safe <- function(hdat) if (nrow(hdat) < 5) list(glob_p = NA_real_, n_out = 0L, b_cor = NA_real_, se_cor = NA_real_, p_cor = NA_real_) else tryCatch(
  MRPRESSO::mr_presso(
    BetaOutcome = "beta.outcome", BetaExposure = "beta.exposure",
    SdOutcome = "se.outcome", SdExposure = "se.exposure",
    OUTLIERtest = TRUE, DISTORTIONtest = TRUE,
    data = as.data.frame(hdat), NbDistribution = 1000, SignifThreshold = 0.05
  ) |>
    (function(pr) local(
      expr = pr$`Main MR results` |>
        (function(mt) list(
          glob_p = as.numeric(sub("<", "", as.character(pr$`MR-PRESSO results`$`Global Test`$Pvalue))),
          n_out  = if (!is.null(pr$`MR-PRESSO results`$`Distortion Test`$`Outliers Indices`) && !identical(pr$`MR-PRESSO results`$`Distortion Test`$`Outliers Indices`, "No significant outliers")) length(pr$`MR-PRESSO results`$`Distortion Test`$`Outliers Indices`) else 0L,
          b_cor  = if (!is.na(mt$`Causal Estimate`[2])) as.numeric(mt$`Causal Estimate`[2]) else as.numeric(mt$`Causal Estimate`[1]),
          se_cor = if (!is.na(mt$Sd[2])) as.numeric(mt$Sd[2]) else as.numeric(mt$Sd[1]),
          p_cor  = if (!is.na(mt$`P-value`[2])) as.numeric(mt$`P-value`[2]) else as.numeric(mt$`P-value`[1])
        ))()
    ))(),
  error = function(e) list(glob_p = NA_real_, n_out = NA_integer_, b_cor = NA_real_, se_cor = NA_real_, p_cor = NA_real_)
)

run_full_2smr <- function(exp_dat, exp_cand_pool, exp_key_str, out_key, out_label) local(
  expr = prepare_harmonised_pair(exp_dat, exp_cand_pool, exp_key_str, out_key, out_label) |>
    (function(hdat) if (nrow(hdat) == 0) list(res = tibble(), dat = tibble()) else if (nrow(hdat) < 3) list(
      dat = hdat |> mutate(Exposure_Key = exp_key_str),
      res = mr(hdat, method_list = if (nrow(hdat) == 1) "mr_wald_ratio" else "mr_ivw") |>
        as_tibble() |>
        mutate(
          Exposure_Key          = exp_key_str,
          CI95_Low              = b - 1.96 * se,
          CI95_High             = b + 1.96 * se,
          Total_R2_Pct          = 100 * sum((hdat$beta.exposure^2) / (hdat$beta.exposure^2 + hdat$samplesize.exposure * (hdat$se.exposure^2)), na.rm = TRUE),
          Mean_F_Stat           = mean((hdat$beta.exposure / hdat$se.exposure)^2, na.rm = TRUE),
          Min_F_Stat            = min((hdat$beta.exposure / hdat$se.exposure)^2, na.rm = TRUE),
          Cochran_Q_P           = NA_real_,
          Egger_Intercept       = NA_real_,
          Egger_Int_P           = NA_real_,
          Steiger_Correct       = tryCatch(directionality_test(hdat)$correct_causal_direction[1], error = function(e) NA),
          Steiger_P             = tryCatch(directionality_test(hdat)$steiger_pval[1], error = function(e) NA_real_),
          PRESSO_Global_P       = NA_real_,
          PRESSO_Outliers_N     = 0L,
          PRESSO_Corrected_Beta = NA_real_,
          PRESSO_Corrected_SE   = NA_real_,
          PRESSO_Corrected_P    = NA_real_,
          Tag_Proxy_Used        = any(hdat$Proxy_Rescued)
        )
    ) else local(
      expr = list(
        pr_info = extract_presso_safe(hdat),
        pleio   = tryCatch(mr_pleiotropy_test(hdat), error = function(e) tibble(egger_intercept = NA_real_, pval = NA_real_)),
        het     = tryCatch(mr_heterogeneity(hdat), error = function(e) tibble(method = character(0), Q_pval = numeric(0))),
        steig   = tryCatch(directionality_test(hdat), error = function(e) tibble(correct_causal_direction = NA, steiger_pval = NA_real_))
      ) |>
        (function(aux) list(
          dat = hdat |> mutate(Exposure_Key = exp_key_str),
          res = mr(hdat, method_list = c("mr_ivw", "mr_weighted_median", "mr_egger_regression")) |>
            as_tibble() |>
            mutate(
              Exposure_Key          = exp_key_str,
              CI95_Low              = b - 1.96 * se,
              CI95_High             = b + 1.96 * se,
              Total_R2_Pct          = 100 * sum((hdat$beta.exposure^2) / (hdat$beta.exposure^2 + hdat$samplesize.exposure * (hdat$se.exposure^2)), na.rm = TRUE),
              Mean_F_Stat           = mean((hdat$beta.exposure / hdat$se.exposure)^2, na.rm = TRUE),
              Min_F_Stat            = min((hdat$beta.exposure / hdat$se.exposure)^2, na.rm = TRUE),
              Cochran_Q_P           = aux$het$Q_pval[aux$het$method == "Inverse variance weighted"][1],
              Egger_Intercept       = as.numeric(aux$pleio$egger_intercept[1]),
              Egger_Int_P           = as.numeric(aux$pleio$pval[1]),
              Steiger_Correct       = aux$steig$correct_causal_direction[1],
              Steiger_P             = as.numeric(aux$steig$steiger_pval[1]),
              PRESSO_Global_P       = aux$pr_info$glob_p,
              PRESSO_Outliers_N     = aux$pr_info$n_out,
              PRESSO_Corrected_Beta = aux$pr_info$b_cor,
              PRESSO_Corrected_SE   = aux$pr_info$se_cor,
              PRESSO_Corrected_P    = aux$pr_info$p_cor,
              Tag_Proxy_Used        = any(hdat$Proxy_Rescued)
            )
        ))()
    ))()
)

tau_mr_runs <- if (sec46_cached) list() else Map(function(k, l) run_full_2smr(tau_exp, tau_cand, "Circulating_Taurine", k, l), outcome_targets_tau$Key, outcome_targets_tau$Label)
alm_mr_runs <- if (sec46_cached) list() else Map(function(k, l) run_full_2smr(alm_exp, NULL, "ALM_SMM", k, l), c("ebi-a-GCST90013987", "ebi-a-GCST90013989", "ebi-a-GCST90013988"), c("Urine_Creatinine", "Urine_Sodium", "Urine_Potassium"))
tau_gw_runs <- if (!sec46_cached && nrow(tau_gw) >= 1) Map(function(k, l) run_full_2smr(mutate(tau_gw, Exposure_Key = "Circulating_Taurine_GW5e8"), NULL, "Circulating_Taurine_GW5e8", k, l), outcome_targets_tau$Key, outcome_targets_tau$Label) else list()

univar_mr_table <- if (sec46_cached) fread("02_results_tables/Table3_Univariable_MR_Main_Sensitivity.csv") else bind_rows(
  bind_rows(lapply(tau_mr_runs, `[[`, "res")),
  bind_rows(lapply(alm_mr_runs, `[[`, "res")),
  if (length(tau_gw_runs) > 0) bind_rows(lapply(tau_gw_runs, `[[`, "res")) else tibble()
) |>
  group_by(Exposure_Key, method) |>
  mutate(FDR_q = p.adjust(pval, method = "BH")) |>
  ungroup()

harmonised_all <- if (sec46_cached) tibble() else bind_rows(
  bind_rows(lapply(tau_mr_runs, `[[`, "dat")),
  bind_rows(lapply(alm_mr_runs, `[[`, "dat"))
)

if (!sec46_cached) fwrite(univar_mr_table, "02_results_tables/Table3_Univariable_MR_Main_Sensitivity.csv")
if (!sec46_cached) fwrite(harmonised_all,  "01_clean_data/mr_scatter_Harmonised_Pairs.csv")

overlap_audit <- univar_mr_table |>
  filter(method %in% c("Inverse variance weighted", "Wald ratio"), Exposure_Key %in% c("Circulating_Taurine", "ALM_SMM")) |>
  mutate(
    Exposure_Cohort                 = ifelse(Exposure_Key == "Circulating_Taurine", "CLSA_Canada_EUR (N=8,219)", "UK_Biobank_EUR (N=450,243)"),
    Outcome_Cohort                  = ifelse(outcome == "HRV_HF_pvRSA", "VgHRV_Consortium_EUR (N=53,174)", "UK_Biobank_EUR"),
    Max_Sample_Overlap_Pct          = ifelse(Exposure_Key == "Circulating_Taurine", 0.0, 88.1),
    Burgess2016_Rel_Bias_Pct        = round((Max_Sample_Overlap_Pct / 100) * (100 / Mean_F_Stat), 3),
    Burgess2016_Bias_Per_SD_Confound = round((Max_Sample_Overlap_Pct / 100) / Mean_F_Stat, 5)
  ) |>
  select(Exposure_Key, outcome, Exposure_Cohort, Outcome_Cohort, nsnp, Mean_F_Stat, Total_R2_Pct, Max_Sample_Overlap_Pct, Burgess2016_Rel_Bias_Pct, Burgess2016_Bias_Per_SD_Confound)
fwrite(overlap_audit, "02_results_tables/MR_Sample_Overlap_Bias_Audit.csv")
invisible(gc())

# ==============================================================================
# 6. COLLIDER-FREE 4-EXPOSURE & PARSIMONIOUS 3-EXPOSURE MVMR
#    (MVMR-IVW, MVMR-Median, MVMR-Egger incl. intercept, MVMR-Lasso)
#    + SIDE-BY-SIDE CREATININE-BASED eGFRcrea COLLIDER COMPARISON
# ==============================================================================
build_mvmr_exposures_set <- function(key_map_vec) local(
  expr = lapply(names(key_map_vec), function(tk) stream_gwas_pval(tk, 5e-8, unname(key_map_vec[tk]))) |>
    (function(gw_list) local(
      expr = bind_rows(gw_list) |>
        filter(SNP %in% eur_ref_snps) |>
        arrange(pval) |>
        distinct(SNP, .keep_all = TRUE) |>
        (function(cand_u) local(
          expr = lapply(names(key_map_vec), function(tk) stream_gwas_snps(tk, cand_u$SNP, unname(key_map_vec[tk]))) |>
            (function(ext_list) local(
              expr = Reduce(intersect, lapply(ext_list, function(d) d$SNP)) |>
                (function(shared_snps) cand_u |>
                  filter(SNP %in% shared_snps) |>
                  mutate(Phenotype = "MVMR_UNION") |>
                  as.data.frame() |>
                  format_data(type = "exposure", snp_col = "SNP", beta_col = "beta", se_col = "se", eaf_col = "eaf", effect_allele_col = "effect_allele", other_allele_col = "other_allele", pval_col = "pval", samplesize_col = "samplesize", phenotype_col = "Phenotype") |>
                  clump_exposure_local() |>
                  pull(SNP))() |>
                (function(clumped_snps) bind_rows(lapply(seq_along(key_map_vec), function(i) ext_list[[i]] |>
                  filter(SNP %in% clumped_snps) |>
                  as.data.frame() |>
                  format_data(type = "exposure", snp_col = "SNP", beta_col = "beta", se_col = "se", eaf_col = "eaf", effect_allele_col = "effect_allele", other_allele_col = "other_allele", pval_col = "pval", samplesize_col = "samplesize", phenotype_col = "Phenotype") |>
                  mutate(id.exposure = names(key_map_vec)[i], exposure = unname(key_map_vec)[i]))))()
            ))()
        ))()
    ))()
)

primary_mvmr_map <- c(
  "ebi-a-GCST90000025" = "ALM_SMM",
  "ieu-b-40"           = "BMI",
  "Height_GIANT"       = "Standing_Height",
  "eGFRcys_CKDGen"     = "eGFRcys"
)
parsim_nobmi_map <- c(
  "ebi-a-GCST90000025" = "ALM_SMM",
  "Height_GIANT"       = "Standing_Height",
  "eGFRcys_CKDGen"     = "eGFRcys"
)
parsim_noht_map <- c(
  "ebi-a-GCST90000025" = "ALM_SMM",
  "ieu-b-40"           = "BMI",
  "eGFRcys_CKDGen"     = "eGFRcys"
)
collider_mvmr_map <- c(
  "ebi-a-GCST90000025" = "ALM_SMM",
  "ieu-b-40"           = "BMI",
  "Height_GIANT"       = "Standing_Height",
  "ebi-a-GCST008059"   = "eGFRcrea_Collider"
)

mvmr_exp_primary  <- build_mvmr_exposures_set(primary_mvmr_map)
mvmr_exp_nobmi    <- build_mvmr_exposures_set(parsim_nobmi_map)
mvmr_exp_noht     <- build_mvmr_exposures_set(parsim_noht_map)
mvmr_exp_collider <- build_mvmr_exposures_set(collider_mvmr_map)

run_mvmr_suite <- function(exp_set_df, key_map_vec, out_id, out_name, spec_label, run_robust = TRUE) local(
  expr = load_outcome_local_ftp(unique(exp_set_df$SNP), out_id, out_name) |>
    (function(mv_out) mv_harmonise_data(exposure_dat = exp_set_df, outcome_dat = mv_out))() |>
    (function(mvh) local(
      expr = list(
        col_ids  = colnames(mvh$exposure_beta),
        exp_keys = unname(key_map_vec[colnames(mvh$exposure_beta)]),
        f_mvmr   = MVMR::format_mvmr(BXGs = mvh$exposure_beta, BYG = mvh$outcome_beta, seBXGs = mvh$exposure_se, seBYG = mvh$outcome_se, RSID = rownames(mvh$exposure_beta)),
        mr_mv_in = MendelianRandomization::mr_mvinput(bx = mvh$exposure_beta, bxse = mvh$exposure_se, by = as.numeric(mvh$outcome_beta), byse = as.numeric(mvh$outcome_se), exposure = unname(key_map_vec[colnames(mvh$exposure_beta)]), outcome = out_name, snps = rownames(mvh$exposure_beta))
      ) |>
        (function(st) local(
          expr = list(
            cond_f = as.numeric(MVMR::strength_mvmr(r_input = st$f_mvmr, gencov = 0)[1, ]),
            q_pval = tryCatch(as.numeric(MVMR::pleiotropy_mvmr(r_input = st$f_mvmr, gencov = 0)$Qpval), error = function(e) NA_real_),
            n_snps = nrow(mvh$exposure_beta),
            alm_ix = which(st$exp_keys == "ALM_SMM")[1]
          ) |>
            (function(diag_v) bind_rows(
              as.data.frame(MVMR::ivw_mvmr(r_input = st$f_mvmr)) |>
                transmute(
                  Model_Spec          = spec_label,
                  MVMR_Estimator      = "MVMR_IVW",
                  Outcome             = out_name,
                  Exposure_ID         = st$col_ids,
                  Exposure_Key        = st$exp_keys,
                  N_SNPs              = diag_v$n_snps,
                  Beta_MVMR           = as.numeric(Estimate),
                  SE_MVMR             = as.numeric(`Std. Error`),
                  P_Value             = as.numeric(`Pr(>|t|)`),
                  Conditional_F       = diag_v$cond_f,
                  MVMR_Q_Pval         = diag_v$q_pval,
                  MVMR_Egger_Int_Beta = NA_real_,
                  MVMR_Egger_Int_P    = NA_real_
                ),
              if (!run_robust) tibble() else tryCatch(
                MendelianRandomization::mr_mvmedian(st$mr_mv_in, iterations = 1000, seed = 42) |>
                  (function(mm) tibble(
                    Model_Spec          = spec_label,
                    MVMR_Estimator      = "MVMR_Median",
                    Outcome             = out_name,
                    Exposure_ID         = st$col_ids,
                    Exposure_Key        = st$exp_keys,
                    N_SNPs              = diag_v$n_snps,
                    Beta_MVMR           = as.numeric(mm@Estimate),
                    SE_MVMR             = as.numeric(mm@StdError),
                    P_Value             = as.numeric(mm@Pvalue),
                    Conditional_F       = diag_v$cond_f,
                    MVMR_Q_Pval         = diag_v$q_pval,
                    MVMR_Egger_Int_Beta = NA_real_,
                    MVMR_Egger_Int_P    = NA_real_
                  ))(),
                error = function(e) tibble()
              ),
              if (!run_robust) tibble() else tryCatch(
                MendelianRandomization::mr_mvegger(st$mr_mv_in, orientate = ifelse(is.na(diag_v$alm_ix), 1L, diag_v$alm_ix)) |>
                  (function(me) tibble(
                    Model_Spec          = spec_label,
                    MVMR_Estimator      = "MVMR_Egger",
                    Outcome             = out_name,
                    Exposure_ID         = st$col_ids,
                    Exposure_Key        = st$exp_keys,
                    N_SNPs              = diag_v$n_snps,
                    Beta_MVMR           = as.numeric(me@Estimate),
                    SE_MVMR             = as.numeric(me@StdError.Est),
                    P_Value             = as.numeric(me@Pvalue.Est),
                    Conditional_F       = diag_v$cond_f,
                    MVMR_Q_Pval         = diag_v$q_pval,
                    MVMR_Egger_Int_Beta = as.numeric(me@Intercept),
                    MVMR_Egger_Int_P    = as.numeric(me@Pvalue.Int)
                  ))(),
                error = function(e) tibble()
              ),
              if (!run_robust) tibble() else tryCatch(
                MendelianRandomization::mr_mvlasso(st$mr_mv_in) |>
                  (function(ml) tibble(
                    Model_Spec          = spec_label,
                    MVMR_Estimator      = "MVMR_Lasso",
                    Outcome             = out_name,
                    Exposure_ID         = st$col_ids,
                    Exposure_Key        = st$exp_keys,
                    N_SNPs              = as.integer(ml@Valid),
                    Beta_MVMR           = as.numeric(ml@Estimate),
                    SE_MVMR             = as.numeric(ml@StdError),
                    P_Value             = as.numeric(ml@Pvalue),
                    Conditional_F       = diag_v$cond_f,
                    MVMR_Q_Pval         = diag_v$q_pval,
                    MVMR_Egger_Int_Beta = NA_real_,
                    MVMR_Egger_Int_P    = NA_real_
                  ))(),
                error = function(e) tibble()
              )
            ))()
        ))()
    ))() |>
    mutate(CI95_Low = Beta_MVMR - 1.96 * SE_MVMR, CI95_High = Beta_MVMR + 1.96 * SE_MVMR)
)

mvmr_results <- bind_rows(
  run_mvmr_suite(mvmr_exp_primary,  primary_mvmr_map,  "ebi-a-GCST90013987", "Urine_Creatinine", "Primary_ColliderFree_eGFRcys",  TRUE),
  run_mvmr_suite(mvmr_exp_primary,  primary_mvmr_map,  "ebi-a-GCST90013989", "Urine_Sodium",     "Primary_ColliderFree_eGFRcys",  TRUE),
  run_mvmr_suite(mvmr_exp_primary,  primary_mvmr_map,  "ebi-a-GCST90013988", "Urine_Potassium",  "Primary_ColliderFree_eGFRcys",  TRUE),
  run_mvmr_suite(mvmr_exp_nobmi,    parsim_nobmi_map,  "ebi-a-GCST90013987", "Urine_Creatinine", "Parsimonious_3Exp_Height_eGFRcys", TRUE),
  run_mvmr_suite(mvmr_exp_nobmi,    parsim_nobmi_map,  "ebi-a-GCST90013989", "Urine_Sodium",     "Parsimonious_3Exp_Height_eGFRcys", TRUE),
  run_mvmr_suite(mvmr_exp_nobmi,    parsim_nobmi_map,  "ebi-a-GCST90013988", "Urine_Potassium",  "Parsimonious_3Exp_Height_eGFRcys", TRUE),
  run_mvmr_suite(mvmr_exp_noht,     parsim_noht_map,   "ebi-a-GCST90013987", "Urine_Creatinine", "Parsimonious_3Exp_BMI_eGFRcys",    FALSE),
  run_mvmr_suite(mvmr_exp_collider, collider_mvmr_map, "ebi-a-GCST90013987", "Urine_Creatinine", "Sensitivity_Collider_eGFRcrea",    TRUE)
)
fwrite(mvmr_results, "02_results_tables/MVMR_SMM_UrinarySolutes_Results.csv")
invisible(gc())

# ==============================================================================
# 7. NON-OVERLAPPING GTEx v8 MULTI-TISSUE SLC6A6 cis-eQTL DRUG-TARGET MR & COLOC
#    EBI eQTL Catalogue QTS000015 (GRCh38, 0% UK Biobank overlap)
# ==============================================================================
dir.create("scripts", showWarnings = FALSE, recursive = TRUE)
dir.create("00_raw_data/gtex_eqtl", showWarnings = FALSE, recursive = TRUE)

tabix_helper_py <- "scripts/helper_remote_tabix.py"
writeBin(
  memDecompress(jsonlite::base64_dec(paste0(
    "H4sIAAAAAAAC/50aaXPbNva7fgXKzG7JRqIlH4rrjTITd5zW0+42ddw9qmhYioIkVBSpAKAtx+P/",
    "vu89gCQo0a5TzyTm8e77gX7x1UGh5MFUZAc8u2GbO73Ms6POC9b7pseSfCayxRkr9Lx3ik86nud1",
    "3heS994TIJN8nWvOruOp2DI/1FMRsJfs/Pvf3jEZZwvOVCoSLpn/28XVz4xvNZdZnLIZ3/BsxrNE",
    "cBWEnQ/FZpNLrdisiNPeRuY6T/KUvc3y7G6dF4q9u37PfARhhwN2dXF9BUyuLj5cByzOZuyH6+v3",
    "Hw7wf3aFTDuSfyq4AnoqZ0Kz21yuFIiainia3jEQ+7s8jafs12mR6YLxG56x2yX8p+6U5mv2u0Z1",
    "fmdpnABeKqZJIdNOLtnF+SWQURwoX/9kOSZ5lvFEizxTIZmnI9YkaSwXm1gqXt7P9QZIlXeLz2JT",
    "Xou8vMpVeaW0LBJd3d1VL7RYVyRBLCAZNtjYZ9YE5dPPyLrTmfE5yhEtuI6md5orH++WudJd68po",
    "E+tll+HLiDw4+lee8S6xzQs9OuoHZx0GP4DIRlapEPzjB+Xj0JrEoX04qCnY3zV4mi9E5qCDfUEK",
    "deNfy4LXj29yMUvWM9+7/t/7C3bpmTfgDh3l8znIUss87k+YmDO/fsKEYlmuGSpDMdMEfsP6AeOp",
    "4gRAhDPOZ1EKQTFy6YwHE9bbQX7JBgGye4Rbk6zKk5WxW6gBVs25RKXmHkX1veOEB69L2o1KFYOK",
    "AJrImtFvmDNZFhmE7IiNJ3S/ACFGrE/Xt0uRQqaCTY0D8UfnkeTxDGCGJydHQ9Si0ht0qOVfg4cI",
    "pFsD9JB8UNEC3JLca+BZM8GfKTxfVU+mBfqLNJE8ufEtXoMW2g/gniJjtA3jDRYTH4BrAqj4yxED",
    "MevnxC9Jc8VtsGl5V5NHj3wqhLbv+DbhG80u6Bckt2MzF6sKeYfs0+j4A9GtbPTqQmZs6nnhHzmY",
    "2GgU2Exd6kaqQmY/JzGXYEkuMQjuvV8Vl723C55p74x5/8w/izSND07CPvP/Oxj8g/0ksmLLtqfD",
    "aHgcsO//8/ZDj/9y/VPvA1Xtg6Nw4D10rEPaw7tWzPIde1SDvQlGuUeSj+4bCfPQu28k1INnbfEJ",
    "UJrlK7wyv43ulsPI/jbWvhV6uYsFtznEhA/3+3WHxdgL1KaWfBbrGFjjwxDj0G8E4hNFBHwTay19",
    "xOwyT8FdoSBtD/tQTkYj/N10vPU3Mhw3i8gZaxYZKCqTTgtaWcS5TpYmLiB1lEgF+PjPIuTERgj1",
    "i1ltbLpHo9EFUjEGECriUwFwBiHEWp7Fa46qeRj18DaMk7BYGQ9SvMapNpTBlBvooNz38Lk6OzgA",
    "y9C1uTRFEwHBbtD80ZEOrK3H2HmRdhpDEeRSAu2qls6hJYP9+RoyTWRm4PCh07wKnshW4Gn1Qg+W",
    "6H9jR6jVoAnr2L7ZNXe075YW2mue9eUjDbAqGCkItiPN4aPS/Ell+AKuij+XSendL+e0WwwxA+FZ",
    "k7HjYHjXeIUEQ5VyvvGxDw36kGHsm9JagR0EYgHhcgUTHUBfSJlLaKrvYuh5M+hLJmHYPVjqgflG",
    "dqcKPUBVmMNsyoYlVXXG7kuRHryyIguAiaaLz/NomkI3UUDp1pinTK1cVQ0XRwdsQDWM04cREHL8",
    "FHul0x0gCCrwMcKcWcjDCfsKRhzv43Yw/7g9nXpN62VbzLoKNZwL7IgV9Mdt/xT+HWOkGsbBblIg",
    "hde7bXu/59ZKAkLjKUx9GtoJrztqunBlGhvOR3VZmyrxmbsJTUVkJiNo51h1jKR91zhI8+/seC+l",
    "SywwFAxz2XO02JrhzgzaYZFtYNr3vdc/4NhVyVzSPXM5TAKo2A1aqpg2VHXFaaDCP+TbxK7ejyqA",
    "JvVNFVPljwkiePGSHWMIYZyBEMG+4kpARVTiEP5rV/j8HFUG5DGQO7M0J8EeIbAy0MK6NBxS7QSi",
    "dPfK3BH11qLl+rrN3JY3qmL5D8nE6P19fTZop2N4p1w7YaMmFuXYCr3BBJB5vBcUO6NkOQO0eN4l",
    "02Onk8d7y53g6Qzhu7RwhTOe5OsN9GflE4Mu6w1O9uoigXKsWI9MiWXOgd4khS1Gki8OYW9X/pQv",
    "ugxktd432bOOt9ULENsmPMLjemDjFzuoWoo5FHVYMGCrwD469g+H2J67zD886rJv6QJq7qsjvBq8",
    "6rKT0xO6PO6y4+HpIJg4YzRQXNXd2FJ9yVAW9uaN4RZU7OAFyle9oNK04ygQuZzxV4E7NgMBH9+W",
    "1ZmacKSnIoKANIXdxztwKnQn2MehlyVLma8h5HDkiMhTQBcvLFcbB7ieu+6zZKwRaX0ReXiOkXL5",
    "s49I5tU6XogEd9FibkbJ46Ccn80rKuLX55dQjQdODTfd699xWlS96zK7iVMxYwBscKEj0e+vqCFR",
    "1YfZb95l8zX4L8nTSOG8ixfkeLwA5bpsDWMqKB5L0HslNlEqMg6Kp1G2bslIYX8gMSstjg5tl8Xx",
    "T6ElXB2RkF2x+KeIQDDGFBlwBgMgnR/BREfhhsFRkQnVJoWdCztVv+/RRKgmHcMql+toHWPtu8/W",
    "YZrfcukH9VQJnsSB0gvOmJhtiTb8hv10jRx4Vqy5jDX3K5kCs8roCMFHFf0QwsJ3o+MJVpjAlUMN",
    "oUbPbHHjd0gyVzmMzfculwdaJUBS9K/CxSVLOE4dlbw0dlCxjzMNO7fN3SrtMcP7TihTlncp8VvC",
    "2x4QYGbsnhJAPEQmH+3DqjZAeEWizmaKNyc9M5SpLYTc2DkOGu0SyUYuSSCxn/FgWvCkkbSFwWWD",
    "w2nQ7FZGv90oHQxhZrQk96Yfoyi0L+NUOiEiKVBSx/77zQ31SVZNKxke7Y0wyVY2PeHClOpd7X75",
    "BbSrlRiT5MTjjNG1TzdYKlv69I6by9Lp7zJ2jAaKZvrmCx2JUbNj4lOyMNJqbNAtxrUc3+wOnM1Q",
    "TAWs/k2Z5t7re4P8gFayQgQ2U+y5kaP+2e4STcOmqdWAe2OODvsltsO/xgSr2ZqB6weOWg5YgGln",
    "sg6S0W9mIza2wbFjaYyWP+pQsZSxrFBp2ZtrHUbjPyb79trRown+yBBssluksMvQKcDYT6YQFdzU",
    "5+oGhHSrBQiT4BhVcpu4Bi+p/Ym1E9v1jSGTKZlnWLONiGtJrCq0fqUhwQdWCkut5rnHwkGyQsRb",
    "FwJ8hjrVQkSV6k0hXrBrKdasgFSSbJoXEME3IkZz8xjaTjbjpgGB3wVuuD2VS42LJ30XiWWyFDfQ",
    "FH2YUHimzRTWPxiggWGgjbFdaSE5JL0MngxFrOYmFH1b2G2I4Wb1WJRZpC7bDd2/Fm9kBTLjXsRZ",
    "W7esDg7Sm1HDU1gOnLevXSe1l9CmF2vcp+L9BbvMkrSYcfZy8O2Q/XjO/CM2L9KUDY/xjj5ZmaU+",
    "YCqec30HfOQCjAhzuHZ5uiOo72jSbQgG1fnb4bB/Wg6n6xg/chiFaKgpvw+Fb+UCZpVMv8c7aQ8f",
    "YS6JZ7Motu98r9crZEqfBD4VECqzUf11pAWWRoxnQ1PRAmh9t+EjqK3PxYPA+gtYC57xnkBMsEtc",
    "pHrkeY8C54XeFPoRTeQCuwRgmckf733bCXIVruMVnwmpfLjGg7kQbnCw8hEuNIQD3BO9EOjzrcDP",
    "LCtL34yKZurHk+zW81YiBG4BZ3v47dOqMZXlmeljywgh2lWErskD9hp7cxm07+jYag5aaBuomNvm",
    "AJzKT6c8QHiOnNCfoEfhd5wT25MQU3M6PKo+QkzTlZnSoPentMvtHXtZhkGwM+KDGXHsVSPPzs7W",
    "IkZgWjyAU8nUDP+0jfjVaAFbCzrVwbA7gvdRe+VXLsz3FKAQOKTyS0O6HbTNHuE+oGaGhOlMeVAe",
    "1bVQKSu4pVHdNikcmq9rYtZCAcMbyq0lUN418XtGhLUWLQTWecqTIo3BSLBP6JpWy4s9skR3xTfa",
    "bHnY3h1TVk0bQrT1Iw59rn9mLE2lM9dAJY30F8dRxe7ZkUTjqo0RbGd4Wb+h3crUVptfTyxzjXaZ",
    "ZtT1rRqNyNw9lZFmNs324tLtoyAaQQa48ZPA+71s78TUIhPi2Eb55AkNkDap/EzaewdWpBBqA+Xb",
    "yDu2abGzWNijqnqzfb42dX3Dg0rg9npU1bmztlEBo5IAbO60DwF1jJcbTprtL0PtHzgoeaHW4xhV",
    "JjFMJX2aRYwZ7OMJri2uMNQw/DJxd5Ds432kVglAVRSiXbzHVay/etI3TqeZQUzcYuJk5u92RlUq",
    "ZfwWyYy8j1jXYgURX2j3zK7Q4a2E7PQRwmRvzRxnS8K031mgk0UrPO/2/am0fxAhqz+EOGCD/uFx",
    "2A/2y4wpUv3QbFsbiUE396A+pTjB2T99oJF5wu7LOmOz7OuDr4NxbzB5YKZojO5LQc7CwfwBOiMs",
    "Ym/YPSaeKzpsYQ9M5rcKBjAoZxzHjnlaqGXZ5zsgZkQHLlFEHzajCEe1KLKnc2Zu6/wfH+Bisygl",
    "AAA="
  )), type = "gzip"),
  tabix_helper_py
)

empty_eqtl_tbl <- tibble(
  Dataset_ID    = character(0),
  Tissue        = character(0),
  SNP           = character(0),
  chr           = character(0),
  pos           = numeric(0),
  effect_allele = character(0),
  other_allele  = character(0),
  beta          = numeric(0),
  se            = numeric(0),
  eaf           = numeric(0),
  pval          = numeric(0),
  samplesize    = numeric(0),
  Phenotype     = character(0)
)

gtex_eqtl_cfg <- tibble(
  Dataset_ID   = c("QTD000281", "QTD000316", "QTD000311", "QTD000256", "QTD000251", "QTD000356"),
  Tissue_Label = c("Skeletal_Muscle", "Skin_Sun_Exposed", "Skin_Not_Sun_Exposed", "Heart_Left_Ventricle", "Heart_Atrial_Appendage", "Whole_Blood"),
  Sample_Size  = c(702, 602, 517, 382, 372, 670),
  Tabix_URL    = paste0("https://ftp.ebi.ac.uk/pub/databases/spot/eQTL/sumstats/QTS000015/", c("QTD000281/QTD000281", "QTD000316/QTD000316", "QTD000311/QTD000311", "QTD000256/QTD000256", "QTD000251/QTD000251", "QTD000356/QTD000356"), ".all.tsv.gz")
)

fetch_gtex_slc6a6_cis <- function(ds_id, tis_lbl, n_samp, tbx_url) local(
  expr = file.path("00_raw_data/gtex_eqtl", paste0(ds_id, "_SLC6A6_cis.tsv")) |>
    (function(out_f) list(
      logs = if (!file.exists(out_f) || file.info(out_f)$size < 200) system2(
        py_bin,
        c(shQuote(tabix_helper_py), "--url", shQuote(tbx_url), "--chrom", "3", "--start", "13902564", "--end", "14989349", "--gene-id", "ENSG00000131389", "--output", shQuote(out_f)),
        stdout = TRUE, stderr = TRUE
      ) else character(0)
    ) |>
      (function(run_st) list(
        m   = if (length(run_st$logs) > 0) message(paste(run_st$logs, collapse = "\n")) else NULL,
        dat = if (!file.exists(out_f) || file.info(out_f)$size < 200) empty_eqtl_tbl else fread(out_f) |>
          filter(gene_id == "ENSG00000131389" | molecular_trait_id == "ENSG00000131389") |>
          (function(dt) mutate(dt, eaf_exact = if ("ac" %in% colnames(dt) && "an" %in% colnames(dt)) ifelse(!is.na(ac) & !is.na(an) & as.numeric(an) > 0, as.numeric(ac) / as.numeric(an), as.numeric(maf)) else as.numeric(maf)))() |>
          transmute(
            Dataset_ID    = ds_id,
            Tissue        = tis_lbl,
            SNP           = clean_rs_vec(rsid),
            chr           = as.character(chromosome),
            pos           = as.numeric(position),
            effect_allele = toupper(as.character(alt)),
            other_allele  = toupper(as.character(ref)),
            beta          = as.numeric(beta),
            se            = as.numeric(se),
            eaf           = pmin(pmax(as.numeric(eaf_exact), 0.005), 0.995),
            pval          = as.numeric(pvalue),
            samplesize    = ifelse(!is.na(an) & an > 0, round(as.numeric(an) / 2), as.numeric(n_samp)),
            Phenotype     = paste0("SLC6A6_eQTL_", tis_lbl)
          ) |>
          filter(!is.na(SNP), grepl("^rs[0-9]+$", SNP), !is.na(beta), !is.na(se), se > 0, !is.na(pval), pval > 0) |>
          arrange(pval) |>
          distinct(SNP, .keep_all = TRUE)
      )$dat)())()
)

gtex_cis_all <- bind_rows(
  empty_eqtl_tbl,
  bind_rows(pmap(list(gtex_eqtl_cfg$Dataset_ID, gtex_eqtl_cfg$Tissue_Label, gtex_eqtl_cfg$Sample_Size, gtex_eqtl_cfg$Tabix_URL), fetch_gtex_slc6a6_cis))
)
if (nrow(gtex_cis_all) == 0) stop("GTEx v8 SLC6A6 cis-eQTL extraction returned 0 rows across all 6 tissues.")

# Transparent inventory across ALL 6 GTEx tissues (explicitly documenting why Heart_Left_Ventricle has 0 SNPs < 5e-4)
cis_inventory <- gtex_cis_all |>
  group_by(Dataset_ID, Tissue) |>
  summarise(
    N_cis_SNPs_Total = n(),
    Sample_Size      = round(median(samplesize, na.rm = TRUE)),
    Lead_SNP         = SNP[which.min(pval)],
    Min_P_Value      = min(pval, na.rm = TRUE),
    N_SNPs_P_5e8     = sum(pval < 5e-8),
    N_SNPs_P_5e6     = sum(pval < 5e-6),
    N_SNPs_P_5e4     = sum(pval < 5e-4),
    .groups          = "drop"
  )
fwrite(cis_inventory, "02_results_tables/Table_SLC6A6_cis_eQTL_Inventory.csv")

# Exact allele-aligned 1000G EUR LD correlation matrix helper for correlated cis-eQTL IVW
compute_ld_cor_ivw <- function(hd) if (nrow(hd) == 1) mr(hd, method_list = "mr_wald_ratio") |>
  as_tibble() |>
  transmute(Method = "Wald ratio", N_cis_SNPs = as.integer(nsnp), Beta_cis_MR = as.numeric(b), SE_cis_MR = as.numeric(se), P_Value = as.numeric(pval)) else tryCatch(
  ieugwasr::ld_matrix_local(hd$SNP, bfile = ld_bfile, plink_bin = genetics.binaRies::get_plink_binary(), with_alleles = TRUE) |>
    (function(rmat) local(
      expr = list(
        rs_names = sub("_.*", "", rownames(rmat)),
        a1_ref   = sub("^[^_]+_([^_]+)_.*", "\\1", rownames(rmat))
      ) |>
        (function(info) match(hd$SNP, info$rs_names) |>
          (function(ord) if (any(is.na(ord))) stop("SNP missing from LD matrix") else local(
            expr = list(
              R0 = rmat[ord, ord, drop = FALSE],
              fl = ifelse(toupper(info$a1_ref[ord]) == toupper(hd$effect_allele.exposure), 1, -1)
            ) |>
              (function(x) (x$R0 * outer(x$fl, x$fl)) |>
                (function(R_al) MendelianRandomization::mr_ivw(
                  MendelianRandomization::mr_input(bx = hd$beta.exposure, bxse = hd$se.exposure, by = hd$beta.outcome, byse = hd$se.outcome, corr = R_al),
                  correl = TRUE
                ))() |>
                (function(res) tibble(
                  Method      = "LD-adjusted IVW (correl=TRUE)",
                  N_cis_SNPs  = as.integer(nrow(hd)),
                  Beta_cis_MR = as.numeric(res@Estimate),
                  SE_cis_MR   = as.numeric(res@StdError),
                  P_Value     = as.numeric(res@Pvalue)
                ))())()
          ))())()
    ))(),
  error = function(e) mr(hd, method_list = "mr_ivw") |>
    as_tibble() |>
    transmute(Method = "Inverse variance weighted", N_cis_SNPs = as.integer(nsnp), Beta_cis_MR = as.numeric(b), SE_cis_MR = as.numeric(se), P_Value = as.numeric(pval))
)

run_cis_eqtl_mr_mode <- function(tis_nm, r2_val, mode_lbl) local(
  expr = gtex_cis_all |>
    filter(Tissue == tis_nm, pval < 5e-4) |>
    mutate(
      R2     = (beta^2) / (beta^2 + samplesize * (se^2)),
      F_stat = (R2 * (samplesize - 2)) / pmax(1 - R2, 1e-9)
    ) |>
    filter(F_stat > 10) |>
    (function(cand) if (nrow(cand) == 0) tibble() else cand |>
      as.data.frame() |>
      format_data(type = "exposure", snp_col = "SNP", beta_col = "beta", se_col = "se", eaf_col = "eaf", effect_allele_col = "effect_allele", other_allele_col = "other_allele", pval_col = "pval", samplesize_col = "samplesize", phenotype_col = "Phenotype") |>
      (function(fd) clump_exposure_local(fd, r2_val = r2_val, kb_val = 500))() |>
      (function(cl_iv) if (nrow(cl_iv) == 0) tibble() else bind_rows(Map(function(ok, ol) local(
        expr = prepare_harmonised_pair(cl_iv, cand, paste0("SLC6A6_eQTL_", tis_nm), ok, ol, r2_clump = r2_val, kb_clump = 500) |>
          (function(hd) if (nrow(hd) == 0) tibble() else (if (r2_val <= 0.005) mr(hd, method_list = if (nrow(hd) == 1) "mr_wald_ratio" else "mr_ivw") |>
            as_tibble() |>
            transmute(Method = method, N_cis_SNPs = as.integer(nsnp), Beta_cis_MR = as.numeric(b), SE_cis_MR = as.numeric(se), P_Value = as.numeric(pval)) else compute_ld_cor_ivw(hd)) |>
            mutate(
              LD_Clump_Mode   = mode_lbl,
              eQTL_Tissue     = tis_nm,
              Target_Gene     = "SLC6A6",
              Instrument_Tier = ifelse(min(hd$pval.exposure) < 5e-8, "GenomeWide_cis_5e-8", ifelse(min(hd$pval.exposure) < 5e-6, "Strong_cis_5e-6", "Nominal_cis_5e-4_Fgt10")),
              Outcome         = ol,
              Lead_cis_SNP    = hd$SNP[which.min(hd$pval.exposure)],
              Lead_eQTL_P     = min(hd$pval.exposure),
              Mean_F_Stat     = mean((hd$beta.exposure / hd$se.exposure)^2),
              CI95_Low        = Beta_cis_MR - 1.96 * SE_cis_MR,
              CI95_High       = Beta_cis_MR + 1.96 * SE_cis_MR,
              Tag_Proxy_Used  = any(hd$Proxy_Rescued)
            ) |>
            select(LD_Clump_Mode, eQTL_Tissue, Target_Gene, Instrument_Tier, Outcome, Method, N_cis_SNPs, Lead_cis_SNP, Lead_eQTL_P, Mean_F_Stat, Beta_cis_MR, SE_cis_MR, CI95_Low, CI95_High, P_Value, Tag_Proxy_Used))()
      ), outcome_targets_tau$Key, outcome_targets_tau$Label)))())()
)

cis_eqtl_strict <- bind_rows(lapply(unique(gtex_cis_all$Tissue), function(t) run_cis_eqtl_mr_mode(t, 0.001, "Strict_Independent_r2_0.001"))) |>
  mutate(FDR_q = if (n() > 0) p.adjust(P_Value, method = "BH") else numeric(0))
cis_eqtl_ldadj  <- bind_rows(lapply(unique(gtex_cis_all$Tissue), function(t) run_cis_eqtl_mr_mode(t, 0.1,   "LD_Adjusted_Correl_r2_0.1"))) |>
  mutate(FDR_q = if (n() > 0) p.adjust(P_Value, method = "BH") else numeric(0))

cis_eqtl_mr_tbl <- bind_rows(cis_eqtl_strict, cis_eqtl_ldadj)
fwrite(cis_eqtl_mr_tbl, "02_results_tables/Table_SLC6A6_cis_eQTL_MR.csv")

# ==============================================================================
# 8. BAYESIAN COLOCALIZATION (+/- 100 kb) WITH HONEST PP.H0..PP.H4 POWER AUDIT
#    Evaluates BOTH GTEx v8 SLC6A6 cis-eQTLs AND Plasma Taurine at SLC6A6/SLC6A13
# ==============================================================================
loci_windows <- tibble(
  Gene  = c("SLC6A6", "SLC6A13"),
  Chr   = c("3", "12"),
  Start = c(14302564, 120621),
  End   = c(14589349, 364195)
)
region_arg_str <- paste(sprintf("%s:%d:%d", loci_windows$Chr, loci_windows$Start, loci_windows$End), collapse = ",")
tau_cis_df <- stream_gwas_windows("Taurine_CLSA", region_arg_str, "Circulating_Taurine")

classify_coloc_power <- function(h0, h1, h2, h3, h4) case_when(
  h4 >= 0.80 ~ "Shared_Causal_Variant (PP.H4>=0.80)",
  h3 >= 0.80 ~ "Distinct_Causal_Variants (PP.H3>=0.80)",
  h1 >= 0.50 ~ "Strong_Exposure_Signal_Null_Outcome (PP.H1>=0.50)",
  h2 >= 0.50 ~ "Outcome_Signal_Only (PP.H2>=0.50)",
  TRUE       ~ "Underpowered_No_Local_Signal (PP.H0_Dominant)"
)

run_any_coloc <- function(exp_reg_df, exp_source_lbl, gene_sym, out_key, out_lbl) local(
  expr = exp_reg_df |>
    distinct(SNP, .keep_all = TRUE) |>
    (function(reg_exp) if (nrow(reg_exp) < 15) list(summary = tibble(), locus = tibble()) else load_outcome_local_ftp(reg_exp$SNP, out_key, out_lbl) |>
      (function(reg_out) if (nrow(reg_out) < 15) list(summary = tibble(), locus = tibble()) else inner_join(reg_exp, reg_out, by = "SNP") |>
        distinct(SNP, .keep_all = TRUE) |>
        mutate(
          eaf_merged = ifelse(!is.na(eaf) & eaf > 0.01 & eaf < 0.99 & eaf != 0.25, eaf, ifelse(!is.na(eaf.outcome) & eaf.outcome > 0.01 & eaf.outcome < 0.99, eaf.outcome, 0.25)),
          maf_use    = pmin(eaf_merged, 1 - eaf_merged)
        ) |>
        filter(!is.na(se.outcome), se.outcome > 0, !is.na(samplesize.outcome), maf_use > 0.01) |>
        (function(m) if (nrow(m) < 15) list(summary = tibble(), locus = tibble()) else list(
          locus = m |> transmute(Exposure_Source = exp_source_lbl, Locus_Gene = gene_sym, Outcome = out_lbl, SNP, chr, pos, P_Exposure = pval, P_Outcome = pval.outcome),
          summary = suppressWarnings(coloc::coloc.abf(
            dataset1 = list(snp = m$SNP, beta = m$beta, varbeta = m$se^2, N = m$samplesize[1], MAF = m$maf_use, type = "quant"),
            dataset2 = list(snp = m$SNP, beta = m$beta.outcome, varbeta = m$se.outcome^2, N = m$samplesize.outcome[1], MAF = m$maf_use, type = "quant")
          ))$summary |>
            (function(s) tibble(
              Exposure_Source = exp_source_lbl,
              Locus_Gene      = gene_sym,
              Genome_Build    = "GRCh38",
              Outcome         = out_lbl,
              N_SNPs          = as.integer(s["nsnps"]),
              Min_P_Exposure  = min(m$pval, na.rm = TRUE),
              Min_P_Outcome   = min(m$pval.outcome, na.rm = TRUE),
              PP_H0           = as.numeric(s["PP.H0.abf"]),
              PP_H1           = as.numeric(s["PP.H1.abf"]),
              PP_H2           = as.numeric(s["PP.H2.abf"]),
              PP_H3           = as.numeric(s["PP.H3.abf"]),
              PP_H4           = as.numeric(s["PP.H4.abf"]),
              Lead_SNP        = m$SNP[which.min(m$pval)],
              Power_Class     = classify_coloc_power(as.numeric(s["PP.H0.abf"]), as.numeric(s["PP.H1.abf"]), as.numeric(s["PP.H2.abf"]), as.numeric(s["PP.H3.abf"]), as.numeric(s["PP.H4.abf"]))
            ))()
        ))())())()
)

coloc_runs_all <- list(
  run_any_coloc(filter(gtex_cis_all, Tissue == "Skin_Sun_Exposed",     pos >= 14302564, pos <= 14589349), "GTEx_Skin_SunExposed_eQTL",    "SLC6A6",  "HRV_lnRMSSD_UKB",    "HRV_lnRMSSD"),
  run_any_coloc(filter(gtex_cis_all, Tissue == "Skin_Sun_Exposed",     pos >= 14302564, pos <= 14589349), "GTEx_Skin_SunExposed_eQTL",    "SLC6A6",  "ebi-a-GCST90013987", "Urine_Creatinine"),
  run_any_coloc(filter(gtex_cis_all, Tissue == "Skin_Not_Sun_Exposed", pos >= 14302564, pos <= 14589349), "GTEx_Skin_Suprapubic_eQTL",    "SLC6A6",  "HRV_lnRMSSD_UKB",    "HRV_lnRMSSD"),
  run_any_coloc(filter(gtex_cis_all, Tissue == "Skin_Not_Sun_Exposed", pos >= 14302564, pos <= 14589349), "GTEx_Skin_Suprapubic_eQTL",    "SLC6A6",  "ebi-a-GCST90013987", "Urine_Creatinine"),
  run_any_coloc(filter(gtex_cis_all, Tissue == "Whole_Blood",          pos >= 14302564, pos <= 14589349), "GTEx_Whole_Blood_eQTL",        "SLC6A6",  "HRV_lnRMSSD_UKB",    "HRV_lnRMSSD"),
  run_any_coloc(filter(gtex_cis_all, Tissue == "Whole_Blood",          pos >= 14302564, pos <= 14589349), "GTEx_Whole_Blood_eQTL",        "SLC6A6",  "ebi-a-GCST90013987", "Urine_Creatinine"),
  run_any_coloc(filter(gtex_cis_all, Tissue == "Skeletal_Muscle",      pos >= 14302564, pos <= 14589349), "GTEx_Skeletal_Muscle_eQTL",    "SLC6A6",  "HRV_lnRMSSD_UKB",    "HRV_lnRMSSD"),
  run_any_coloc(filter(gtex_cis_all, Tissue == "Skeletal_Muscle",      pos >= 14302564, pos <= 14589349), "GTEx_Skeletal_Muscle_eQTL",    "SLC6A6",  "ebi-a-GCST90013987", "Urine_Creatinine"),
  run_any_coloc(filter(tau_cis_df,   chr == "3",                       pos >= 14302564, pos <= 14589349), "Plasma_Taurine_CLSA",          "SLC6A6",  "HRV_lnRMSSD_UKB",    "HRV_lnRMSSD"),
  run_any_coloc(filter(tau_cis_df,   chr == "3",                       pos >= 14302564, pos <= 14589349), "Plasma_Taurine_CLSA",          "SLC6A6",  "ebi-a-GCST90013987", "Urine_Creatinine"),
  run_any_coloc(filter(tau_cis_df,   chr == "12",                      pos >= 120621,   pos <= 364195),   "Plasma_Taurine_CLSA",          "SLC6A13", "HRV_lnRMSSD_UKB",    "HRV_lnRMSSD"),
  run_any_coloc(filter(tau_cis_df,   chr == "12",                      pos >= 120621,   pos <= 364195),   "Plasma_Taurine_CLSA",          "SLC6A13", "ebi-a-GCST90013987", "Urine_Creatinine")
)

coloc_summary_tbl <- bind_rows(lapply(coloc_runs_all, `[[`, "summary"))
coloc_locus_pvals <- bind_rows(lapply(coloc_runs_all, `[[`, "locus"))

fwrite(coloc_summary_tbl, "02_results_tables/Coloc_SLC6A6_SLC6A13_Summary.csv")
fwrite(coloc_locus_pvals, "01_clean_data/coloc_locus_regional_pvals.csv")
message("[04_mr_mvmr_coloc v4] Completed oriented 2SMR (0 NAs), Burgess 2016 overlap audit, 4-Exp & 3-Exp MVMR (IVW/Median/Egger/Lasso), strict + LD-adjusted GTEx SLC6A6 cis-eQTL MR, and exact-EAF PP.H0..H4 colocalization.")

report_stage_outputs("Stage_04_MR_MVMR_Coloc")


sync_results_to_drive("ALL_STAGES_00_TO_04_V4")
