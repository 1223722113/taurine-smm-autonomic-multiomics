# ==============================================================================
# [TOP] Google Colab Native R Runtime: Verify/Mount Google Drive & Unzip Pipeline
# Style: Flat linear execution (ZERO curly braces)
# Note: In Colab Native R runtime, click the left sidebar [Files -> Mount Drive]
#       icon once so /content/drive/MyDrive is mounted before running, OR let
#       the googledrive API fallback below pull/push directly.
# ==============================================================================

drive_candidates <- c("/content/drive/MyDrive", "/content/drive/My Drive")
drive_hits       <- Filter(dir.exists, drive_candidates)
drive_root       <- if (length(drive_hits) > 0) drive_hits[1] else NA_character_

work_dir <- "/content/Taurine_SMM_Pipeline"
dir.create(work_dir, showWarnings = FALSE, recursive = TRUE)

zip_name       <- "Taurine_SMM_Autonomic_MultiOmics_Pipeline-v2.zip"
local_zip_path <- file.path("/content", zip_name)
drive_zip_hits <- if (!is.na(drive_root)) list.files(drive_root, pattern = "^Taurine_SMM_Autonomic_MultiOmics_Pipeline-v2\\.zip$", recursive = TRUE, full.names = TRUE) else character(0)

if (length(drive_zip_hits) > 0) file.copy(drive_zip_hits[1], local_zip_path, overwrite = TRUE)
if (!file.exists(local_zip_path) && is.na(drive_root)) message("[Drive Check] Local zip not in /content yet; attempting googledrive package fallback...")
if (!file.exists(local_zip_path) && is.na(drive_root) && !("googledrive" %in% rownames(installed.packages()))) install.packages("googledrive", repos = "https://cloud.r-project.org")
if (!file.exists(local_zip_path) && is.na(drive_root)) googledrive::drive_auth()
if (!file.exists(local_zip_path) && is.na(drive_root)) googledrive::drive_download(zip_name, path = local_zip_path, overwrite = TRUE)
if (!file.exists(local_zip_path)) stop("Cannot locate Taurine_SMM_Autonomic_MultiOmics_Pipeline-v2.zip in /content or Google Drive.")

unzip(local_zip_path, exdir = work_dir, overwrite = TRUE)
setwd(work_dir)
message("[TOP] Working directory set to: ", getwd())
print(list.files(".", recursive = TRUE))

# Helper function (ZERO curly braces) to report generated files & row counts after each stage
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

# Helper function (ZERO curly braces) to sync 01_clean_data/ and 02_results_tables/ back to Google Drive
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
      expr = "/content/Taurine_SMM_Colab_Results_Bundle.zip" |>
        (function(zout) list(
          rm = if (file.exists(zout)) unlink(zout) else NULL,
          z  = utils::zip(zout, files = c("01_clean_data", "02_results_tables")),
          u  = if ("googledrive" %in% loadedNamespaces() && googledrive::drive_has_token()) googledrive::drive_put(zout, name = "Taurine_SMM_Colab_Results_Bundle.zip") else NULL,
          m  = message("[Colab Bundle Sync - ", stage_tag, "] Packaged 01_clean_data/ and 02_results_tables/ -> ", zout)
        ))()
    ))()
)


# ==============================================================================
# Script: 00_setup_packages.R (v2 Audited - Colab & Local Accelerated)
# Purpose: Project directory initialization & one-click CRAN/Bioc/GitHub setup
# Style: Flat linear execution (ZERO curly braces for interactive R console)
# ==============================================================================

is_linux <- identical(as.character(Sys.info()[["sysname"]]), "Linux")

if (is_linux && nzchar(Sys.which("apt-get"))) system("apt-get update -qq && apt-get install -y -qq libcurl4-openssl-dev libssl-dev libxml2-dev libfontconfig1-dev libharfbuzz-dev libfribidi-dev libfreetype6-dev libpng-dev libtiff5-dev libjpeg-dev libglpk-dev libgmp-dev libgsl-dev libmagick++-dev cmake libgit2-dev tabix")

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
  "01_clean_data",
  "02_results_tables",
  "03_figures"
)
invisible(lapply(proj_dirs, dir.create, showWarnings = FALSE, recursive = TRUE))

cran_pkgs <- c(
  "tidyverse", "data.table", "rentrez", "Matrix", "lme4", "lmerTest",
  "broom", "broom.mixed", "Seurat", "MendelianRandomization",
  "coloc", "patchwork", "viridis", "ggrepel", "ggridges",
  "RColorBrewer", "scales", "httr", "jsonlite", "remotes", "BiocManager", "R.utils"
)
missing_cran <- setdiff(cran_pkgs, rownames(installed.packages()))
if (length(missing_cran) > 0) install.packages(missing_cran, dependencies = NA, Ncpus = ncpus_use)

bioc_pkgs <- c(
  "GEOquery", "Biobase", "limma", "edgeR", "sva", "GSVA",
  "clusterProfiler", "ReactomePA", "org.Hs.eg.db", "AnnotationDbi"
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
message("[00_setup_packages v2] All ", length(all_required), " packages verified and directory tree initialized.")

report_stage_outputs("Stage_00_Setup_Packages")

# ==============================================================================
# Script: 01_gtex_hpa_baseline.R (v2 Audited)
# Purpose: Stage 1A - Cross-tissue baseline atlas (GTEx v8 & HPA) of SLC6A6,
#          taurine biosynthesis, osmosensing/AQPs, and cardiac vagal/Ca2+ panel
# Style: Flat linear execution (ZERO curly braces)
# ==============================================================================

suppressPackageStartupMessages(library(tidyverse))
suppressPackageStartupMessages(library(data.table))
suppressPackageStartupMessages(library(R.utils))

# 1. Lock the 21-gene functional panel along the Muscle-Skin/Kidney-Heart axis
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

# 2. Download GTEx v8 median tissue TPM & HPA consensus tissue nTPM with cache & size check
gtex_url  <- "https://storage.googleapis.com/adult-gtex/bulk-gex/v8/rna-seq/GTEx_Analysis_2017-06-05_v8_RNASeQCv1.1.9_gene_median_tpm.gct.gz"
gtex_dest <- "00_raw_data/gtex_hpa/GTEx_v8_gene_median_tpm.gct.gz"
if (!file.exists(gtex_dest) || file.info(gtex_dest)$size < 1e5) tryCatch(download.file(gtex_url, gtex_dest, mode = "wb"), error = function(e) stop("GTEx download failed: ", conditionMessage(e)))

hpa_url   <- "https://www.proteinatlas.org/download/tsv/rna_tissue_consensus.tsv.zip"
hpa_zip   <- "00_raw_data/gtex_hpa/rna_tissue_consensus.tsv.zip"
hpa_tsv   <- "00_raw_data/gtex_hpa/rna_tissue_consensus.tsv"
if (!file.exists(hpa_zip) || file.info(hpa_zip)$size < 1e4) tryCatch(download.file(hpa_url, hpa_zip, mode = "wb"), error = function(e) stop("HPA download failed: ", conditionMessage(e)))
if (!file.exists(hpa_tsv)) unzip(hpa_zip, exdir = "00_raw_data/gtex_hpa")

# 3. Parse GTEx v8 GCT matrix and compute Yanai tissue specificity index (Tau)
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

# 4. Parse HPA consensus tissue nTPM across matching target organs
hpa_files_found <- list.files("00_raw_data/gtex_hpa", pattern = "rna_tissue_consensus.*\\.tsv$", full.names = TRUE)
hpa_raw <- fread(hpa_files_found[1])
colnames(hpa_raw)[1:4] <- c("Ensembl_ID", "Gene", "Tissue", "nTPM")
target_hpa_tissues <- c("skeletal muscle", "heart muscle", "kidney", "skin", "total pbmc")

hpa_long <- hpa_raw |>
  filter(Gene %in% gene_panel$Gene, tolower(Tissue) %in% target_hpa_tissues) |>
  group_by(Gene, Tissue) |>
  summarise(nTPM = max(as.numeric(nTPM), na.rm = TRUE), .groups = "drop") |>
  mutate(Log2_nTPM = log2(nTPM + 1)) |>
  left_join(gene_panel, by = "Gene")

fwrite(hpa_long, "01_clean_data/hpa_target_panel_ntpm.csv")

# 5. Export Table 1 & Skeletal Muscle Transporter-to-Synthesis Ceiling Ratio
table1_summary <- gtex_long |>
  select(Module, Gene, Tau_Specificity_AllTissues, Tissue, Median_TPM) |>
  pivot_wider(names_from = Tissue, values_from = Median_TPM) |>
  arrange(match(Gene, gene_panel$Gene))

slc6a6_skm <- gtex_long$Median_TPM[gtex_long$Gene == "SLC6A6" & gtex_long$Tissue == "Muscle - Skeletal"]
csad_skm   <- gtex_long$Median_TPM[gtex_long$Gene == "CSAD"   & gtex_long$Tissue == "Muscle - Skeletal"]
cdo1_skm   <- gtex_long$Median_TPM[gtex_long$Gene == "CDO1"   & gtex_long$Tissue == "Muscle - Skeletal"]

ratio_note <- tibble(
  Metric = c("SKM_SLC6A6_TPM", "SKM_CSAD_TPM", "SKM_CDO1_TPM", "SLC6A6_to_CSAD_Fold", "SLC6A6_to_CDO1_Fold"),
  Value  = c(slc6a6_skm, csad_skm, cdo1_skm, slc6a6_skm / pmax(csad_skm, 0.01), slc6a6_skm / pmax(cdo1_skm, 0.01))
)

fwrite(table1_summary, "02_results_tables/Table1_CrossTissue_Baseline_Abundance.csv")
fwrite(ratio_note, "02_results_tables/SKM_Ceiling_Transporter_Synthesis_Ratio.csv")
message("[01_gtex_hpa_baseline v2] Completed GTEx v8 & HPA baseline extraction.")

report_stage_outputs("Stage_01_GTEx_HPA_Baseline")
sync_results_to_drive("Stage_01")

# ==============================================================================
# Script: 02_geo_paired_scrna_extract.R (v2 Audited)
# Purpose: Stage 1B - Automated NCBI GEO rentrez search audit, paired human
#          exercise bulk transcriptome retrieval/normalization/ComBat, and
#          multi-organ scRNA-seq/snRNA-seq cell-subtype localization (Seurat)
# Style: Flat linear execution (ZERO curly braces)
# ==============================================================================

suppressPackageStartupMessages(library(tidyverse))
suppressPackageStartupMessages(library(data.table))
suppressPackageStartupMessages(library(rentrez))
suppressPackageStartupMessages(library(GEOquery))
suppressPackageStartupMessages(library(Biobase))
suppressPackageStartupMessages(library(edgeR))
suppressPackageStartupMessages(library(limma))
suppressPackageStartupMessages(library(sva))
suppressPackageStartupMessages(library(org.Hs.eg.db))
suppressPackageStartupMessages(library(AnnotationDbi))
suppressPackageStartupMessages(library(Seurat))

options(timeout = 3600)
gene_panel <- fread("01_clean_data/locked_21gene_panel.csv")

# 1. Automated NCBI GEO programmatic search & eligibility audit via rentrez
query_skm <- '("skeletal muscle"[Title/Abstract] OR "vastus lateralis"[Title/Abstract]) AND ("acute exercise"[Title/Abstract] OR "endurance training"[Title/Abstract] OR "heat"[Title/Abstract]) AND "Homo sapiens"[Organism] AND ("Expression profiling by high throughput sequencing"[DataSet Type] OR "Expression profiling by array"[DataSet Type])'
query_bld <- '("whole blood"[Title/Abstract] OR "PBMC"[Title/Abstract]) AND ("acute exercise"[Title/Abstract] OR "endurance training"[Title/Abstract]) AND "Homo sapiens"[Organism] AND ("Expression profiling by high throughput sequencing"[DataSet Type] OR "Expression profiling by array"[DataSet Type])'

res_skm <- tryCatch(entrez_search(db = "gds", term = query_skm, retmax = 80), error = function(e) list(ids = character(0)))
res_bld <- tryCatch(entrez_search(db = "gds", term = query_bld, retmax = 60), error = function(e) list(ids = character(0)))
all_gds_ids <- unique(c(res_skm$ids, res_bld$ids))

extract_gds_row <- function(s) tibble(Accession = s$accession, Title = s$title, N_Samples = as.integer(s$n_samples), Platform = paste(s$gpl, collapse = ";"), PubMed_ID = paste(s$pubmedids, collapse = ";"))
gds_summaries <- if (length(all_gds_ids) > 0) tryCatch(entrez_summary(db = "gds", id = head(all_gds_ids, 60)), error = function(e) list()) else list()
audit_tbl <- if (length(gds_summaries) > 0) bind_rows(lapply(gds_summaries, extract_gds_row)) |> filter(grepl("^GSE", Accession), N_Samples >= 12) |> arrange(desc(N_Samples)) else tibble(Accession = character(0), Title = character(0), N_Samples = integer(0), Platform = character(0), PubMed_ID = character(0))
fwrite(audit_tbl, "02_results_tables/GEO_Automated_Search_Audit.csv")

# 2. Eligible paired human exercise cohorts meeting all inclusion rules:
#    Homo sapiens, healthy adults 18-50 yr, paired Pre vs Post (Acute 0-4h or Chronic >=4 wk),
#    n >= 6 per group (total N >= 12), complete SLC6A6 coverage
cohort_registry <- tibble(
  GSE_ID      = c("GSE107934", "GSE120862", "GSE28422", "GSE117070"),
  Tissue      = c("Vastus_Lateralis", "Vastus_Lateralis", "Vastus_Lateralis", "Whole_Blood"),
  Modality    = c("RNAseq_NCBI_Counts", "RNAseq_NCBI_Counts", "Microarray_GPL570", "Microarray_Paired"),
  Paradigm    = c("Acute_Aerobic_1h_4h", "Acute_1h_4h_and_8wk_Endurance", "Acute_and_12wk_Endurance", "Acute_and_Chronic_Endurance")
)
fwrite(cohort_registry, "01_clean_data/GEO_Included_Cohorts_Registry.csv")

# 3. Sample-specific metadata cleaners (inspect ONLY sample-level columns,
#    never protocol/summary columns that mention both 'before' and 'post-exercise')
get_sample_specific_text <- function(pheno_df) apply(
  pheno_df[, grep("^(title|description(\\.[0-9]+)?|source_name_ch1|characteristics_ch1(\\.[0-9]+)?)$", colnames(pheno_df), value = TRUE), drop = FALSE],
  1, paste, collapse = " | "
)

standardize_timepoint <- function(txt_vec) case_when(
  grepl("(?i)(post[-_[:space:].]*training|\\btrained[-_[:space:]]*(baseline|pre|rest|basal)\\b|training[[:space:]]*(status|state):[[:space:]]*trained.*time[[:space:]]*point:[[:space:]]*(baseline|basal)|\\bT3[-_[:space:]]*Pre\\b|8[-_[:space:]]*wk|12[-_[:space:]]*wk|2[-_[:space:]]*month|chronic|after[-_[:space:]]*training)", txt_vec, perl = TRUE) & !grepl("(?i)([+][[:space:]]*[1-4][[:space:]]*h|\\b[1-4][[:space:]]*hrs?\\b|\\b[1-4]h\\b|acute[-_[:space:]]*post|post[-_[:space:]]*exercise|\\bT4[-_[:space:]]*Post\\b)", txt_vec, perl = TRUE) ~ "CHRONIC_POST",
  grepl("(?i)([+][[:space:]]*[1-4][[:space:]]*h|\\b[1-4][[:space:]]*hrs?\\b|1h|2h|3h|4h|post[-_[:space:]]*ex|acute[-_[:space:]]*post|after[-_[:space:]]*exercise|post[-_[:space:]]*bout|\\bT2[-_[:space:]]*Post\\b|\\bT4[-_[:space:]]*Post\\b)", txt_vec, perl = TRUE) ~ "ACUTE_POST",
  grepl("(?i)(pre[-_[:space:].]*training|untrained[-_[:space:]]*baseline|\\bT1[-_[:space:]]*Pre\\b|baseline|pre[-_[:space:]]*ex|\\bpre\\b|rest|basal|untrained|0h|before)", txt_vec, perl = TRUE) ~ "PRE",
  TRUE ~ "OTHER"
)

extract_subject_id <- function(pheno_df, gse) local(
  expr = get_sample_specific_text(pheno_df) |>
    (function(svec) local(
      expr = str_extract(svec, "(?i)\\b(subject|participant|donor|volunteer|individual|patient|person|pair|subj)[_:=#.[:space:]-]*(id[_:=#.[:space:]-]*)?[A-Za-z]?[A-Za-z]?[A-Za-z]?[0-9]+") |>
        (function(m1) ifelse(!is.na(m1), m1, ifelse(!is.na(str_extract(svec, "Muscle_[A-Za-z0-9_]+_[0-9]+")), paste0("SUBJ_", sub(".*_([0-9]+)$", "\\1", str_extract(svec, "Muscle_[A-Za-z0-9_]+_[0-9]+"))), NA_character_)))() |>
        (function(m1b) ifelse(!is.na(m1b), m1b, str_extract(svec, "(?i)\\b(id|sub|s|p|v)[_:=#-]?[0-9]+\\b")))() |>
        (function(m2) ifelse(
          !is.na(m2),
          paste0(gse, "_", str_replace_all(toupper(m2), "[^A-Z0-9]+", "_")),
          paste0(gse, "_SUB_", seq_along(svec))
        ))()
    ))()
)

# 4. Safe GEO loaders with AnnotGPL fallback and NCBI GRCh38 raw-count downloader
fetch_ncbi_counts_url <- function(gse) paste0("https://www.ncbi.nlm.nih.gov/geo/download/?type=rnaseq_counts&acc=", gse, "&format=file&file=", gse, "_raw_counts_GRCh38.p13_NCBI.tsv.gz")

download_counts_if_needed <- function(gse) tryCatch(
  if (!file.exists(file.path("00_raw_data/geo_bulk", paste0(gse, "_raw_counts.tsv.gz"))) || file.info(file.path("00_raw_data/geo_bulk", paste0(gse, "_raw_counts.tsv.gz")))$size < 1000) download.file(fetch_ncbi_counts_url(gse), file.path("00_raw_data/geo_bulk", paste0(gse, "_raw_counts.tsv.gz")), mode = "wb"),
  error = function(e) message("NCBI counts unavailable for ", gse, "; will use SeriesMatrix fallback.")
)
invisible(lapply(c("GSE107934", "GSE120862"), download_counts_if_needed))

call_getgeo_compat <- function(gse, want_annot) if ("returnType" %in% names(formals(GEOquery::getGEO))) GEOquery::getGEO(gse, destdir = "00_raw_data/geo_bulk", GSEMatrix = TRUE, AnnotGPL = want_annot, returnType = "ExpressionSet")[[1]] else GEOquery::getGEO(gse, destdir = "00_raw_data/geo_bulk", GSEMatrix = TRUE, AnnotGPL = want_annot)[[1]]

get_eset_safe <- function(gse, want_annot = TRUE) tryCatch(
  call_getgeo_compat(gse, want_annot),
  error = function(e) call_getgeo_compat(gse, FALSE)
)

find_symbol_col <- function(fdat) grep("^(Gene symbol|Gene Symbol|Symbol|GENE_SYMBOL|gene_assignment)$", colnames(fdat), ignore.case = TRUE, value = TRUE)[1]

extract_symbol_vec <- function(fdat, gpl_id = "") local(
  expr = find_symbol_col(fdat) |>
    (function(scol) if (!is.na(scol) && tolower(scol) == "gene_assignment") str_trim(sapply(strsplit(as.character(fdat[[scol]]), "//"), function(x) if (length(x) >= 2) x[2] else NA_character_)) else if (!is.na(scol)) sub("[[:space:]]*///.*", "", trimws(as.character(fdat[[scol]]))) else rownames(fdat))()
)

process_array_gse <- function(gse, tissue_label) local(
  expr = get_eset_safe(gse, want_annot = TRUE) |>
    (function(eset) list(
      GSE_ID = gse,
      Tissue = tissue_label,
      Pheno  = Biobase::pData(eset),
      Expr   = data.frame(
        SYMBOL   = extract_symbol_vec(Biobase::fData(eset), annotation(eset)),
        MeanExpr = rowMeans(Biobase::exprs(eset), na.rm = TRUE),
        (if (max(Biobase::exprs(eset), na.rm = TRUE) > 50) log2(pmax(Biobase::exprs(eset), 0) + 1) else Biobase::exprs(eset)),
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
)

process_rnaseq_gse <- function(gse, tissue_label) if (!file.exists(file.path("00_raw_data/geo_bulk", paste0(gse, "_raw_counts.tsv.gz"))) || file.info(file.path("00_raw_data/geo_bulk", paste0(gse, "_raw_counts.tsv.gz")))$size < 1000) process_array_gse(gse, tissue_label) else local(
  expr = data.table::fread(file.path("00_raw_data/geo_bulk", paste0(gse, "_raw_counts.tsv.gz"))) |>
    as.data.frame() |>
    (function(df) tibble::column_to_rownames(df, var = colnames(df)[1]))() |>
    as.matrix() |>
    (function(mat) edgeR::cpm(edgeR::calcNormFactors(edgeR::DGEList(counts = mat)), log = TRUE, prior.count = 1))() |>
    (function(lmat) data.frame(
      SYMBOL   = AnnotationDbi::mapIds(org.Hs.eg.db, keys = as.character(rownames(lmat)), column = "SYMBOL", keytype = "ENTREZID", multiVals = "first"),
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
    (function(smat) list(GSE_ID = gse, Tissue = tissue_label, Expr = smat, Pheno = Biobase::pData(get_eset_safe(gse, want_annot = FALSE))))()
)

obj_107934 <- process_rnaseq_gse("GSE107934", "Vastus_Lateralis")
obj_120862 <- process_rnaseq_gse("GSE120862", "Vastus_Lateralis")
obj_28422  <- process_array_gse("GSE28422",  "Vastus_Lateralis")
obj_117070 <- process_array_gse("GSE117070", "Whole_Blood")

cohort_objs <- list(obj_107934, obj_120862, obj_28422, obj_117070)

# 5. Harmonize sample metadata & run sva::ComBat preserving Timepoint_Class
build_meta_from_obj <- function(obj) local(
  expr = intersect(colnames(obj$Expr), rownames(obj$Pheno)) |>
    (function(common_ids) tibble(
      Sample_ID       = common_ids,
      GSE_ID          = obj$GSE_ID,
      Tissue          = obj$Tissue,
      Sample_Text     = get_sample_specific_text(obj$Pheno[common_ids, , drop = FALSE]),
      Timepoint_Class = standardize_timepoint(get_sample_specific_text(obj$Pheno[common_ids, , drop = FALSE])),
      Subject_ID      = extract_subject_id(obj$Pheno[common_ids, , drop = FALSE], obj$GSE_ID)
    ))() |>
    filter(Timepoint_Class %in% c("PRE", "ACUTE_POST", "CHRONIC_POST"))
)

meta_all <- bind_rows(lapply(cohort_objs, build_meta_from_obj))
fwrite(meta_all, "01_clean_data/geo_harmonized_sample_metadata.csv")

skm_objs <- Filter(function(x) any(colnames(x$Expr) %in% (meta_all |> filter(Tissue == "Vastus_Lateralis") |> pull(Sample_ID))) && nrow(x$Expr) > 100, cohort_objs[1:3])
skm_genes <- Reduce(intersect, lapply(skm_objs, function(x) rownames(x$Expr)))
skm_samples <- meta_all |> filter(Tissue == "Vastus_Lateralis")
skm_raw_mat <- do.call(cbind, lapply(skm_objs, function(x) x$Expr[skm_genes, intersect(colnames(x$Expr), skm_samples$Sample_ID), drop = FALSE]))
skm_meta_aligned <- skm_samples[match(colnames(skm_raw_mat), skm_samples$Sample_ID), ]

mod_combat <- model.matrix(~ Timepoint_Class, data = skm_meta_aligned)
skm_combat_mat <- if (n_distinct(skm_meta_aligned$GSE_ID) > 1) ComBat(dat = skm_raw_mat, batch = skm_meta_aligned$GSE_ID, mod = mod_combat, par.prior = TRUE, prior.plots = FALSE) else skm_raw_mat

bld_samples <- meta_all |> filter(Tissue == "Whole_Blood")
bld_mat <- obj_117070$Expr[, intersect(colnames(obj_117070$Expr), bld_samples$Sample_ID), drop = FALSE]

saveRDS(list(Vastus_Lateralis = skm_combat_mat, Whole_Blood = bld_mat, Meta = meta_all), "01_clean_data/geo_combat_expr_matrix.rds")

extract_target_long <- function(mat, meta_sub) if (ncol(mat) == 0) tibble() else as.data.frame(mat[intersect(gene_panel$Gene, rownames(mat)), , drop = FALSE]) |>
  tibble::rownames_to_column("Gene") |>
  pivot_longer(cols = -Gene, names_to = "Sample_ID", values_to = "Log2_Expr") |>
  inner_join(meta_sub, by = "Sample_ID") |>
  left_join(gene_panel, by = "Gene")

paired_long <- bind_rows(
  extract_target_long(skm_combat_mat, skm_meta_aligned),
  extract_target_long(bld_mat, bld_samples)
)
fwrite(paired_long, "01_clean_data/geo_paired_target_long.csv")

# 6. Multi-organ scRNA-seq/snRNA-seq localization (checked safely; HPA dot-plot fallback in Fig 1C if raw 10x absent)
scrna_gse_vec <- c(Skeletal_Muscle = "GSE143704", Skin_SweatGland = "GSE130973", Kidney = "GSE131882", Heart = "GSE109816")

find_10x_dir <- function(gse_id) local(
  expr = c(file.path("00_raw_data/geo_scrna", gse_id, "matrix_10x"), file.path("00_raw_data/geo_scrna", gse_id, "unpacked"), file.path("00_raw_data/geo_scrna", gse_id)) |>
    (function(cands) Filter(function(d) dir.exists(d) && length(list.files(d, pattern = "matrix\\.mtx(\\.gz)?$")) > 0 && length(list.files(d, pattern = "barcodes\\.tsv(\\.gz)?$")) > 0, cands))() |>
    (function(hits) if (length(hits) > 0) hits[1] else NA_character_)()
)

run_seurat_dotdata <- function(organ_name, gse_id) tryCatch(
  local(
    expr = find_10x_dir(gse_id) |>
      (function(mdir) if (is.na(mdir)) tibble() else Seurat::Read10X(data.dir = mdir) |>
        Seurat::CreateSeuratObject(project = organ_name, min.cells = 3, min.features = 300) |>
        (function(so) Seurat::PercentageFeatureSet(so, pattern = "^MT-", col.name = "percent.mt"))() |>
        subset(subset = nFeature_RNA > 300 & percent.mt < 15) |>
        Seurat::NormalizeData(verbose = FALSE) |>
        Seurat::FindVariableFeatures(nfeatures = 2000, verbose = FALSE) |>
        Seurat::ScaleData(verbose = FALSE) |>
        Seurat::RunPCA(npcs = 20, verbose = FALSE) |>
        Seurat::FindNeighbors(dims = 1:15, verbose = FALSE) |>
        Seurat::FindClusters(resolution = 0.4, verbose = FALSE) |>
        (function(so) Seurat::DotPlot(so, features = intersect(gene_panel$Gene, rownames(so)))$data |>
          as_tibble() |>
          mutate(Organ = organ_name, GSE_ID = gse_id, Cell_Cluster = as.character(id), Gene = as.character(features.plot)))())()
  ),
  error = function(e) tibble()
)

scrna_dot_tbl <- bind_rows(Map(run_seurat_dotdata, names(scrna_gse_vec), unname(scrna_gse_vec)))
if (nrow(scrna_dot_tbl) > 0) fwrite(scrna_dot_tbl, "01_clean_data/scrna_celltype_dotplot_data.csv")
message("[02_geo_paired_scrna_extract v2] Completed GEO bulk ComBat harmonization (N = ", nrow(meta_all), " samples).")

report_stage_outputs("Stage_02_GEO_Paired_scRNA")
sync_results_to_drive("Stage_02")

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

report_stage_outputs("Stage_03_LMM_GSVA_GSEA")
sync_results_to_drive("Stage_03")

# ==============================================================================
# Script: 04_mr_mvmr_coloc.R (v2 Audited - Dual OpenGWAS / Zero-Token EBI FTP)
# Purpose: Stage 3 - Two-Sample MR (Non-UKB Taurine -> HRV/HRR & Urinary Solutes),
#          Multivariable MR (ALM + BMI + eGFR -> Urinary Solutes/USG),
#          and cis-MR / Bayesian Colocalization at SLC6A6 & SLC6A13 (+/- 100 kb)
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

options(timeout = 3600)

# Free large Stage 02/03 transcriptome matrices from RAM before GWAS & PLINK LD clumping
rm(list = intersect(ls(), c("combat_bundle", "skm_combat_mat", "skm_raw_mat", "skm_mat", "skm_acute_mat", "bld_mat", "obj_107934", "obj_120862", "obj_28422", "obj_117070", "cohort_objs", "skm_objs", "fit_limma", "tt_acute", "gsea_go", "gsea_react")))
invisible(gc())

# ==============================================================================
# 1. VERIFIED NHGRI-EBI GWAS CATALOG & OPENGWAS SOURCE CONFIGURATION
# ==============================================================================
# Verified Accessions & Harmonised GRCh38 / GRCh37 Summary Statistics:
#   - Circulating Taurine (Non-UKB Primary 1): Chen et al. 2023 Nat Genet CLSA EUR (GCST90200420, N = 8,219, GRCh38)
#   - Circulating Taurine (Non-UKB Primary 2): Zhou et al. 2026 Funct Integr Genomics 5-Cohort Meta (N = 36,490)
#   - HRV (lnRMSSD):                           Tegegne et al. 2023 Commun Biol UKB EUR (GCST90281263, N = 46,075, PMID 37803156)
#   - HRV (lnSDNN):                            Tegegne et al. 2023 Commun Biol UKB EUR (GCST90281265, N = 46,075, PMID 37803156)
#   - HRV Replication (pvRSA/HF):              Nolte et al. 2017 Nat Commun VgHRV (GCST004732, N = 53,174, PMID 28613276)
#   - Post-Exercise Heart Rate Recovery:       Verweij et al. 2018 Nat Commun UKB (GCST005848, N = 58,818, PMID 29497042)
#   - Appendicular Lean Mass (SMM proxy):      Pei et al. 2020 Commun Biol UKB (ebi-a-GCST90000025 / GCST90000025, N = 450,243)
#   - Urinary Creatinine (enzymatic):          UKB OpenGWAS / EBI (ebi-a-GCST90013987 / GCST90013987, N = 396,837)
#   - Urinary Potassium:                       UKB OpenGWAS / EBI (ebi-a-GCST90013988 / GCST90013988, N = 395,995)
#   - Urinary Sodium:                          UKB OpenGWAS / EBI (ebi-a-GCST90013989 / GCST90013989, N = 396,020)
#   - BMI (adiposity covariate):               Yengo et al. 2018 GIANT+UKB (ieu-b-40 / GCST006900, N = 681,275)
#   - eGFR (non-UKB CKDGen renal covariate):   Wuttke et al. 2019 Nat Genet (ebi-a-GCST008059 / GCST008059, N = 567,460)

opengwas_known_n <- c(
  "ebi-a-GCST90000025" = 450243,
  "ebi-a-GCST90013987" = 396837,
  "ebi-a-GCST90013988" = 395995,
  "ebi-a-GCST90013989" = 396020,
  "ebi-a-GCST90014001" = 389678,
  "ebi-a-GCST008059"   = 567460,
  "ieu-b-40"           = 681275
)

gwas_ftp_config <- tibble(
  Trait_Key    = c(
    "Taurine_CLSA", "Taurine_Meta5",
    "HRV_lnRMSSD_UKB", "HRV_lnSDNN_UKB", "HRV_pvRSA_VgHRV", "HRR60_UKB",
    "ebi-a-GCST90000025", "ebi-a-GCST90013987", "ebi-a-GCST90013988", "ebi-a-GCST90013989",
    "ieu-b-40", "ebi-a-GCST008059"
  ),
  Genome_Build = c(
    "GRCh38", "GRCh37",
    "GRCh38", "GRCh38", "GRCh38", "GRCh38",
    "GRCh38", "GRCh38", "GRCh38", "GRCh38",
    "GRCh37", "GRCh37"
  ),
  Local_File   = file.path("00_raw_data/gwas_sumstats", c(
    "GCST90200420_Taurine_CLSA.h.tsv.gz",
    "Zhou2026_Taurine_5Cohort_EUR_Meta.tsv.gz",
    "GCST90281263_Tegegne2023_UKB_lnRMSSD.h.tsv.gz",
    "GCST90281265_Tegegne2023_UKB_lnSDNN.h.tsv.gz",
    "GCST004732_Nolte2017_VgHRV_pvRSA_HF.h.tsv.gz",
    "GCST005848_Verweij2018_UKB_HRR.h.tsv.gz",
    "GCST90000025_Pei2020_ALM.h.tsv.gz",
    "GCST90013987_UKB_Urine_Creatinine.h.tsv.gz",
    "GCST90013988_UKB_Urine_Potassium.h.tsv.gz",
    "GCST90013989_UKB_Urine_Sodium.h.tsv.gz",
    "GCST006900_Yengo2018_BMI.txt.gz",
    "GCST008059_Wuttke2019_eGFR.txt.gz"
  )),
  FTP_URL      = c(
    "https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90200001-GCST90201000/GCST90200420/harmonised/GCST90200420.h.tsv.gz",
    "LOCAL_SUPPLEMENT_ZHOU2026_PMID_42834262",
    "https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90281001-GCST90282000/GCST90281263/harmonised/GCST90281263.h.tsv.gz",
    "https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90281001-GCST90282000/GCST90281265/harmonised/GCST90281265.h.tsv.gz",
    "https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST004001-GCST005000/GCST004732/harmonised/28613276-GCST004732-EFO_0008003.h.tsv.gz",
    "https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST005001-GCST006000/GCST005848/harmonised/29497042-GCST005848-EFO_0009185.h.tsv.gz",
    "https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90000001-GCST90001000/GCST90000025/harmonised/33097823-GCST90000025-EFO_0004980.h.tsv.gz",
    "https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90013001-GCST90014000/GCST90013987/harmonised/34017140-GCST90013987-EFO_0007934.h.tsv.gz",
    "https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90013001-GCST90014000/GCST90013988/harmonised/34017140-GCST90013988-EFO_0010952.h.tsv.gz",
    "https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90013001-GCST90014000/GCST90013989/harmonised/34017140-GCST90013989-EFO_0009282.h.tsv.gz",
    "https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST006001-GCST007000/GCST006900/Meta-analysis_Locke_et_al+UKBiobank_2018_UPDATED.txt.gz",
    "https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST008001-GCST009000/GCST008059/20171017_MW_eGFR_overall_EA_nstud42.dbgap.txt.gz"
  ),
  Sample_Size    = c(8219, 36490, 46075, 46075, 53174, 58818, 450243, 396837, 395995, 396020, 681275, 567460),
  Expected_Bytes = c(417800699, 0, 670079198, 669850564, 124306859, 729059666, 730546517, 461054867, 461010606, 461051855, 46754937, 192603042)
)
fwrite(gwas_ftp_config, "01_clean_data/GWAS_Source_Mapping_Config.csv")

# Exact Content-Length + BGZF-safe integrity check + dual-protocol (Anonymous FTP port 21 + HTTPS Range) Python downloader
invisible(unlink(list.files("00_raw_data/gwas_sumstats", pattern = "\\.aria2$", full.names = TRUE)))

py_dl_bin <- if (nzchar(Sys.which("python3"))) Sys.which("python3") else Sys.which("python")
dl_helper <- "scripts/helper_ebi_download.py"

is_valid_gz <- function(path_str, min_bytes = 4e7) file.exists(path_str) && file.info(path_str)$size >= min_bytes && (!nzchar(Sys.which("gzip")) || system2("gzip", c("-t", shQuote(path_str)), stdout = FALSE, stderr = FALSE) == 0)

download_gwas_cached <- function(url_str, dest_str, min_bytes = 4e7) if (grepl("^https?://.*\\.(t?gz)$", url_str) && !is_valid_gz(dest_str, min_bytes)) local(
  expr = system2(py_dl_bin, c(shQuote(dl_helper), "--url", shQuote(url_str), "--output", shQuote(dest_str), "--min-bytes", sprintf("%.0f", min_bytes)), stdout = TRUE, stderr = TRUE) |>
    (function(dl_logs) list(
      m   = if (length(dl_logs) > 0) message(paste(dl_logs, collapse = "\n")) else NULL,
      chk = if (!is_valid_gz(dest_str, min_bytes)) stop("Failed to download complete gzip archive (expected >= ", sprintf("%.0f", min_bytes), " bytes): ", url_str) else NULL,
      slp = Sys.sleep(2)
    ))()
)

ensure_trait_downloaded <- function(tkey) local(
  expr = gwas_ftp_config |> filter(Trait_Key == tkey) |>
    (function(cfg) if (nrow(cfg) > 0) download_gwas_cached(cfg$FTP_URL[1], cfg$Local_File[1], pmax(4e7, cfg$Expected_Bytes[1] * 0.99)))()
)

# Check whether OpenGWAS JWT API is configured and operational; otherwise prepare local 1000G EUR PLINK LD panel
has_opengwas_jwt <- nzchar(Sys.getenv("OPENGWAS_JWT"))
use_opengwas_api <- if (!has_opengwas_jwt) FALSE else tryCatch(
  !inherits(ieugwasr::api_status(), "error") && nzchar(as.character(ieugwasr::user()$uid[1])),
  error = function(e) FALSE
)
message("[04_mr_mvmr_coloc v2] OpenGWAS API active = ", use_opengwas_api, " (fallback = EBI FTP + 1000G EUR PLINK).")

ld_dir     <- "00_raw_data/gwas_sumstats/1kg_eur"
ld_tgz     <- "00_raw_data/gwas_sumstats/1kg.v3.tgz"
dir.create(ld_dir, showWarnings = FALSE, recursive = TRUE)

if (!use_opengwas_api && length(list.files(ld_dir, pattern = "^EUR\\.bim$", recursive = TRUE)) == 0) download_gwas_cached("http://fileserve.mrcieu.ac.uk/ld/1kg.v3.tgz", ld_tgz, 1550000000)
if (!use_opengwas_api && length(list.files(ld_dir, pattern = "^EUR\\.bim$", recursive = TRUE)) == 0 && file.exists(ld_tgz)) untar(ld_tgz, exdir = ld_dir)

eur_bim_hit  <- list.files(ld_dir, pattern = "^EUR\\.bim$", recursive = TRUE, full.names = TRUE)[1]
ld_bfile     <- if (!is.na(eur_bim_hit)) sub("\\.bim$", "", eur_bim_hit) else file.path(ld_dir, "EUR")
if (!use_opengwas_api && !file.exists(paste0(ld_bfile, ".bed"))) stop("1000G EUR.bed missing after download/untar at: ", ld_bfile)
eur_ref_snps <- if (file.exists(paste0(ld_bfile, ".bim"))) fread(paste0(ld_bfile, ".bim"), header = FALSE, select = 2)[[1]] else character(0)

clump_exposure_smart <- function(exp_df, r2_val = 0.001, kb_val = 10000) if (nrow(exp_df) == 0) exp_df else if (use_opengwas_api) tryCatch(
  clump_data(exp_df, clump_kb = kb_val, clump_r2 = r2_val, pop = "EUR"),
  error = function(e) clump_exposure_local(exp_df, r2_val, kb_val)
) else clump_exposure_local(exp_df, r2_val, kb_val)

clump_exposure_local <- function(exp_df, r2_val = 0.001, kb_val = 10000) local(
  expr = (if (length(eur_ref_snps) > 0) filter(exp_df, SNP %in% eur_ref_snps) else exp_df) |>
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
# 2. LOW-MEMORY STREAMING GWAS PARSER (compatible with GWAS-SSF, harmonised, GCTA, METAL)
# ==============================================================================
py_bin <- if (nzchar(Sys.which("python3"))) Sys.which("python3") else Sys.which("python")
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

# Download primary non-UKB Taurine + HRV/HRR files upfront (and OpenGWAS fallback traits when running in zero-token EBI mode)
invisible(lapply(c("Taurine_CLSA", "HRV_lnRMSSD_UKB", "HRV_lnSDNN_UKB", "HRV_pvRSA_VgHRV", "HRR60_UKB"), ensure_trait_downloaded))
if (!use_opengwas_api) invisible(lapply(c("ebi-a-GCST90000025", "ebi-a-GCST90013987", "ebi-a-GCST90013988", "ebi-a-GCST90013989", "ieu-b-40", "ebi-a-GCST008059"), ensure_trait_downloaded))

# ==============================================================================
# 3. EXTRACT NON-UKB CIRCULATING TAURINE & UKB ALM (SMM) GENETIC INSTRUMENTS
# ==============================================================================
active_tau_key <- if (file.exists(gwas_ftp_config$Local_File[2])) "Taurine_Meta5" else "Taurine_CLSA"
tau_cfg <- gwas_ftp_config |> filter(Trait_Key == active_tau_key)

tau_cand <- stream_gwas_pval(active_tau_key, 1e-5, "Circulating_Taurine") |>
  mutate(
    R2     = ifelse(!is.na(eaf) & eaf > 0 & eaf < 1, (2 * eaf * (1 - eaf) * beta^2) / (2 * eaf * (1 - eaf) * beta^2 + 2 * eaf * (1 - eaf) * samplesize * se^2), (beta^2) / (beta^2 + samplesize * se^2)),
    F_stat = (R2 * (samplesize - 2)) / pmax(1 - R2, 1e-9)
  ) |>
  filter(F_stat > 10)

tau_gw <- tau_cand |>
  filter(pval < 5e-8) |>
  (function(d) if (nrow(d) == 0) tibble() else format_data(as.data.frame(d), type = "exposure", snp_col = "SNP", beta_col = "beta", se_col = "se", eaf_col = "eaf", effect_allele_col = "effect_allele", other_allele_col = "other_allele", pval_col = "pval", samplesize_col = "samplesize", phenotype_col = "Phenotype") |> clump_exposure_smart())()

tau_exp <- (if (nrow(tau_gw) >= 3) mutate(tau_gw, P_Threshold_Used = "5e-8") else tau_cand |>
  as.data.frame() |>
  format_data(type = "exposure", snp_col = "SNP", beta_col = "beta", se_col = "se", eaf_col = "eaf", effect_allele_col = "effect_allele", other_allele_col = "other_allele", pval_col = "pval", samplesize_col = "samplesize", phenotype_col = "Phenotype") |>
  clump_exposure_smart() |>
  mutate(P_Threshold_Used = "1e-5_Fgt10")) |>
  mutate(Exposure_Key = "Circulating_Taurine")

extract_alm_online_or_local <- function() if (use_opengwas_api) tryCatch(
  extract_instruments(outcomes = "ebi-a-GCST90000025", p1 = 5e-8, clump = TRUE, r2 = 0.001, kb = 10000),
  error = function(e) NULL
) else NULL

alm_raw_api <- extract_alm_online_or_local()
alm_exp <- (if (!is.null(alm_raw_api) && nrow(alm_raw_api) >= 10) alm_raw_api else stream_gwas_pval("ebi-a-GCST90000025", 5e-8, "ALM_SMM") |>
  as.data.frame() |>
  format_data(type = "exposure", snp_col = "SNP", beta_col = "beta", se_col = "se", eaf_col = "eaf", effect_allele_col = "effect_allele", other_allele_col = "other_allele", pval_col = "pval", samplesize_col = "samplesize", phenotype_col = "Phenotype") |>
  clump_exposure_smart()) |>
  mutate(
    samplesize.exposure = ifelse(is.na(samplesize.exposure), 450243, samplesize.exposure),
    F_stat              = (beta.exposure / se.exposure)^2,
    P_Threshold_Used    = "5e-8",
    Exposure_Key        = "ALM_SMM"
  ) |>
  filter(F_stat > 10)

# ==============================================================================
# 4. UNIFIED OUTCOME LOADER & UNIVARIABLE TWO-SAMPLE MR + SENSITIVITY SUITE
# ==============================================================================
load_outcome_local_ftp <- function(snps_vec, outcome_key, label_nm) stream_gwas_snps(outcome_key, snps_vec, label_nm) |>
  (function(sub_dt) if (nrow(sub_dt) == 0) tibble() else format_data(
    as.data.frame(sub_dt), type = "outcome", snp_col = "SNP", beta_col = "beta", se_col = "se",
    eaf_col = "eaf", effect_allele_col = "effect_allele", other_allele_col = "other_allele",
    pval_col = "pval", samplesize_col = "samplesize", phenotype_col = "Phenotype"
  ) |> mutate(outcome = label_nm))()

load_outcome_unified <- function(snps_vec, outcome_id_or_key, label_nm) if (use_opengwas_api && grepl("^ebi-|^ieu-", outcome_id_or_key)) local(
  expr = tryCatch(extract_outcome_data(snps = snps_vec, outcomes = outcome_id_or_key), error = function(e) NULL) |>
    (function(od) if (is.null(od) || nrow(od) == 0) load_outcome_local_ftp(snps_vec, outcome_id_or_key, label_nm) else od |>
      mutate(
        samplesize.outcome = ifelse(is.na(samplesize.outcome), unname(opengwas_known_n[outcome_id_or_key]), samplesize.outcome),
        outcome            = label_nm
      ))()
) else load_outcome_local_ftp(snps_vec, outcome_id_or_key, label_nm)

# If a legacy HapMap2 outcome lacks TOPMed lead SNPs (<3 overlap), select in-panel exposure tag SNPs before LD clumping
prepare_harmonised_pair <- function(exp_dat, exp_cand_pool, exp_key_str, out_key, out_label) local(
  expr = load_outcome_unified(exp_dat$SNP, out_key, out_label) |>
    (function(od1) if (nrow(od1) == 0) tibble() else harmonise_data(exposure_dat = exp_dat, outcome_dat = od1, action = 2) |> filter(mr_keep))() |>
    (function(h1) if (nrow(h1) >= 3 || is.null(exp_cand_pool) || nrow(exp_cand_pool) == 0) h1 else local(
      expr = load_outcome_unified(unique(exp_cand_pool$SNP), out_key, out_label) |>
        (function(od_pool) if (nrow(od_pool) < 3) h1 else exp_cand_pool |>
          filter(SNP %in% od_pool$SNP) |>
          as.data.frame() |>
          format_data(type = "exposure", snp_col = "SNP", beta_col = "beta", se_col = "se", eaf_col = "eaf", effect_allele_col = "effect_allele", other_allele_col = "other_allele", pval_col = "pval", samplesize_col = "samplesize", phenotype_col = "Phenotype") |>
          clump_exposure_smart() |>
          mutate(Exposure_Key = exp_key_str) |>
          (function(re_exp) if (nrow(re_exp) < 3) h1 else harmonise_data(exposure_dat = re_exp, outcome_dat = filter(od_pool, SNP %in% re_exp$SNP), action = 2) |> filter(mr_keep))())()
    ))()
)

run_full_2smr <- function(exp_dat, exp_cand_pool, exp_key_str, out_key, out_label) local(
  expr = prepare_harmonised_pair(exp_dat, exp_cand_pool, exp_key_str, out_key, out_label) |>
    (function(hdat) if (nrow(hdat) < 3) list(res = tibble(), dat = tibble()) else list(
      dat = hdat |> mutate(Exposure_Key = exp_key_str),
      res = mr(hdat, method_list = c("mr_ivw", "mr_weighted_median", "mr_egger_regression")) |>
        as_tibble() |>
        mutate(
          Exposure_Key    = exp_key_str,
          CI95_Low        = b - 1.96 * se,
          CI95_High       = b + 1.96 * se,
          Mean_F_Stat     = mean((hdat$beta.exposure / hdat$se.exposure)^2, na.rm = TRUE),
          Cochran_Q_P     = tryCatch(mr_heterogeneity(hdat)$Q_pval[mr_heterogeneity(hdat)$method == "Inverse variance weighted"][1], error = function(e) NA_real_),
          Egger_Int_P     = tryCatch(mr_pleiotropy_test(hdat)$pval[1], error = function(e) NA_real_),
          Steiger_Correct = tryCatch(directionality_test(hdat)$correct_causal_direction[1], error = function(e) NA),
          Steiger_P       = tryCatch(directionality_test(hdat)$steiger_pval[1], error = function(e) NA_real_),
          PRESSO_Global_P = if (nrow(hdat) >= 5) tryCatch(as.numeric(MRPRESSO::mr_presso(BetaOutcome = "beta.outcome", BetaExposure = "beta.exposure", SdOutcome = "se.outcome", SdExposure = "se.exposure", OUTLIERtest = TRUE, DISTORTIONtest = TRUE, data = as.data.frame(hdat), NbDistribution = 1500, SignifThreshold = 0.05)$`MR-PRESSO results`$`Global Test`$Pvalue), error = function(e) NA_real_) else NA_real_
        )
    ))()
)

outcome_targets_tau <- tibble(
  Key   = c("HRV_lnRMSSD_UKB", "HRV_lnSDNN_UKB", "HRV_pvRSA_VgHRV", "HRR60_UKB", "ebi-a-GCST90013987", "ebi-a-GCST90013989", "ebi-a-GCST90013988"),
  Label = c("HRV_lnRMSSD", "HRV_lnSDNN", "HRV_HF_pvRSA", "PostEx_HRR60", "Urine_Creatinine", "Urine_Sodium", "Urine_Potassium")
)

tau_mr_runs <- Map(function(k, l) run_full_2smr(tau_exp, tau_cand, "Circulating_Taurine", k, l), outcome_targets_tau$Key, outcome_targets_tau$Label)
alm_mr_runs <- Map(function(k, l) run_full_2smr(alm_exp, NULL, "ALM_SMM", k, l), c("ebi-a-GCST90013987", "ebi-a-GCST90013989", "ebi-a-GCST90013988"), c("Urine_Creatinine", "Urine_Sodium", "Urine_Potassium"))

univar_mr_table <- bind_rows(
  bind_rows(lapply(tau_mr_runs, `[[`, "res")),
  bind_rows(lapply(alm_mr_runs, `[[`, "res"))
) |>
  group_by(Exposure_Key, method) |>
  mutate(FDR_q = p.adjust(pval, method = "BH")) |>
  ungroup()

harmonised_all <- bind_rows(
  bind_rows(lapply(tau_mr_runs, `[[`, "dat")),
  bind_rows(lapply(alm_mr_runs, `[[`, "dat"))
)

fwrite(univar_mr_table, "02_results_tables/Table3_Univariable_MR_Main_Sensitivity.csv")
fwrite(harmonised_all,  "01_clean_data/mr_scatter_Harmonised_Pairs.csv")
invisible(gc())

# ==============================================================================
# 5. MULTIVARIABLE MR (MVMR): ALM + BMI + Non-UKB eGFR -> URINARY SOLUTES
# ==============================================================================
mvmr_id_map <- c("ebi-a-GCST90000025" = "ALM_SMM", "ieu-b-40" = "BMI", "ebi-a-GCST008059" = "eGFR")

build_mvmr_exposures_local <- function() local(
  expr = list(
    alm  = stream_gwas_pval("ebi-a-GCST90000025", 5e-8, "ALM_SMM"),
    bmi  = stream_gwas_pval("ieu-b-40",           5e-8, "BMI"),
    egfr = stream_gwas_pval("ebi-a-GCST008059",   5e-8, "eGFR")
  ) |>
    (function(gw_list) bind_rows(gw_list) |>
      arrange(pval) |>
      distinct(SNP, .keep_all = TRUE) |>
      mutate(Phenotype = "MVMR_UNION") |>
      as.data.frame() |>
      format_data(type = "exposure", snp_col = "SNP", beta_col = "beta", se_col = "se", eaf_col = "eaf", effect_allele_col = "effect_allele", other_allele_col = "other_allele", pval_col = "pval", samplesize_col = "samplesize", phenotype_col = "Phenotype") |>
      clump_exposure_smart() |>
      pull(SNP))() |>
    (function(union_snps) bind_rows(
      stream_gwas_snps("ebi-a-GCST90000025", union_snps, "ALM_SMM") |> as.data.frame() |> format_data(type = "exposure", snp_col = "SNP", beta_col = "beta", se_col = "se", eaf_col = "eaf", effect_allele_col = "effect_allele", other_allele_col = "other_allele", pval_col = "pval", samplesize_col = "samplesize", phenotype_col = "Phenotype") |> mutate(id.exposure = "ebi-a-GCST90000025", exposure = "ALM_SMM"),
      stream_gwas_snps("ieu-b-40",           union_snps, "BMI")     |> as.data.frame() |> format_data(type = "exposure", snp_col = "SNP", beta_col = "beta", se_col = "se", eaf_col = "eaf", effect_allele_col = "effect_allele", other_allele_col = "other_allele", pval_col = "pval", samplesize_col = "samplesize", phenotype_col = "Phenotype") |> mutate(id.exposure = "ieu-b-40",           exposure = "BMI"),
      stream_gwas_snps("ebi-a-GCST008059",   union_snps, "eGFR")    |> as.data.frame() |> format_data(type = "exposure", snp_col = "SNP", beta_col = "beta", se_col = "se", eaf_col = "eaf", effect_allele_col = "effect_allele", other_allele_col = "other_allele", pval_col = "pval", samplesize_col = "samplesize", phenotype_col = "Phenotype") |> mutate(id.exposure = "ebi-a-GCST008059",   exposure = "eGFR")
    ))()
)

mvmr_exp_api <- if (use_opengwas_api) tryCatch(mv_extract_exposures(id_exposure = names(mvmr_id_map), clump_r2 = 0.001, clump_kb = 10000, pval_threshold = 5e-8), error = function(e) NULL) else NULL
mvmr_exp_dat <- if (!is.null(mvmr_exp_api) && nrow(mvmr_exp_api) >= 30) mvmr_exp_api else build_mvmr_exposures_local()

run_one_mvmr <- function(out_id, out_name) local(
  expr = load_outcome_unified(unique(mvmr_exp_dat$SNP), out_id, out_name) |>
    (function(mv_out) mv_harmonise_data(exposure_dat = mvmr_exp_dat, outcome_dat = mv_out))() |>
    (function(mvh) list(
      col_ids = colnames(mvh$exposure_beta),
      f_mvmr  = MVMR::format_mvmr(BXGs = mvh$exposure_beta, BYG = mvh$outcome_beta, seBXGs = mvh$exposure_se, seBYG = mvh$outcome_se, RSID = rownames(mvh$exposure_beta))
    ))() |>
    (function(st) as.data.frame(MVMR::ivw_mvmr(r_input = st$f_mvmr)) |>
      tibble::rownames_to_column("MVMR_Row") |>
      mutate(
        Exposure_ID   = st$col_ids,
        Exposure_Key  = unname(mvmr_id_map[st$col_ids]),
        Outcome       = out_name,
        Conditional_F = as.numeric(MVMR::strength_mvmr(r_input = st$f_mvmr, gencov = 0)[1, ]),
        MVMR_Q_Pval   = tryCatch(as.numeric(MVMR::pleiotropy_mvmr(r_input = st$f_mvmr, gencov = 0)$Qpval), error = function(e) NA_real_)
      ))()
)

mvmr_results <- bind_rows(
  run_one_mvmr("ebi-a-GCST90013987", "Urine_Creatinine"),
  run_one_mvmr("ebi-a-GCST90013989", "Urine_Sodium"),
  run_one_mvmr("ebi-a-GCST90013988", "Urine_Potassium")
) |>
  rename(Beta_MVMR = Estimate, SE_MVMR = `Std. Error`, t_val = `t value`, P_Value = `Pr(>|t|)`) |>
  mutate(CI95_Low = Beta_MVMR - 1.96 * SE_MVMR, CI95_High = Beta_MVMR + 1.96 * SE_MVMR)

fwrite(mvmr_results, "02_results_tables/MVMR_SMM_UrinarySolutes_Results.csv")
invisible(gc())

# ==============================================================================
# 6. DUAL-BUILD (GRCh38 & GRCh37) cis-LOCUS BAYESIAN COLOCALIZATION (+/- 100 kb)
#    SLC6A6  (ENSG00000131389): GRCh38 chr3:14,402,564-14,489,349 | GRCh37 chr3:14,444,076-14,530,857
#    SLC6A13 (ENSG00000010379): GRCh38 chr12:220,621-264,195      | GRCh37 chr12:329,787-373,361
# ==============================================================================
loci_windows <- if (tau_cfg$Genome_Build == "GRCh38") tibble(
  Gene  = c("SLC6A6", "SLC6A13"),
  Chr   = c("3", "12"),
  Start = c(14302564, 120621),
  End   = c(14589349, 364195)
) else tibble(
  Gene  = c("SLC6A6", "SLC6A13"),
  Chr   = c("3", "12"),
  Start = c(14344076, 229787),
  End   = c(14630857, 473361)
)

region_arg_str <- paste(sprintf("%s:%d:%d", loci_windows$Chr, loci_windows$Start, loci_windows$End), collapse = ",")
tau_cis_df <- stream_gwas_windows(active_tau_key, region_arg_str, "Circulating_Taurine")

run_locus_coloc <- function(gene_sym, chr_str, pos_start, pos_end, out_key, out_lbl) local(
  expr = tau_cis_df |>
    filter(chr == chr_str, pos >= pos_start, pos <= pos_end) |>
    distinct(SNP, .keep_all = TRUE) |>
    (function(reg_exp) if (nrow(reg_exp) < 15) list(summary = tibble(), locus = tibble()) else load_outcome_unified(reg_exp$SNP, out_key, out_lbl) |>
      (function(reg_out) if (nrow(reg_out) < 15) list(summary = tibble(), locus = tibble()) else inner_join(reg_exp, reg_out, by = "SNP") |>
        distinct(SNP, .keep_all = TRUE) |>
        mutate(
          eaf_merged = ifelse(!is.na(eaf) & eaf > 0.01 & eaf < 0.99 & eaf != 0.25, eaf, ifelse(!is.na(eaf.outcome) & eaf.outcome > 0.01 & eaf.outcome < 0.99, eaf.outcome, 0.25)),
          maf_use    = pmin(eaf_merged, 1 - eaf_merged)
        ) |>
        filter(!is.na(se.outcome), se.outcome > 0, !is.na(samplesize.outcome), maf_use > 0.01) |>
        (function(m) if (nrow(m) < 15) list(summary = tibble(), locus = tibble()) else list(
          locus   = m |> transmute(Locus_Gene = gene_sym, Outcome = out_lbl, SNP, chr, pos, P_Exposure = pval, P_Outcome = pval.outcome),
          summary = suppressWarnings(coloc::coloc.abf(
            dataset1 = list(snp = m$SNP, beta = m$beta, varbeta = m$se^2, N = m$samplesize[1], MAF = m$maf_use, type = "quant"),
            dataset2 = list(snp = m$SNP, beta = m$beta.outcome, varbeta = m$se.outcome^2, N = m$samplesize.outcome[1], MAF = m$maf_use, type = "quant")
          ))$summary |>
            (function(s) tibble(Locus_Gene = gene_sym, Genome_Build = tau_cfg$Genome_Build, Outcome = out_lbl, N_SNPs = as.integer(s["nsnps"]), PP_H0 = s["PP.H0.abf"], PP_H1 = s["PP.H1.abf"], PP_H2 = s["PP.H2.abf"], PP_H3 = s["PP.H3.abf"], PP_H4 = s["PP.H4.abf"], Lead_SNP = m$SNP[which.min(m$pval)]))()
        ))())())()
)

coloc_grid <- expand_grid(Locus_Idx = 1:2, Out_Key = c("HRV_lnRMSSD_UKB", "ebi-a-GCST90013987")) |>
  mutate(Out_Lbl = ifelse(Out_Key == "HRV_lnRMSSD_UKB", "HRV_lnRMSSD", "Urine_Creatinine"))

coloc_runs <- pmap(list(
  loci_windows$Gene[coloc_grid$Locus_Idx],
  loci_windows$Chr[coloc_grid$Locus_Idx],
  loci_windows$Start[coloc_grid$Locus_Idx],
  loci_windows$End[coloc_grid$Locus_Idx],
  coloc_grid$Out_Key,
  coloc_grid$Out_Lbl
), run_locus_coloc)

coloc_summary_tbl <- bind_rows(lapply(coloc_runs, `[[`, "summary"))
coloc_locus_pvals <- bind_rows(lapply(coloc_runs, `[[`, "locus"))

fwrite(coloc_summary_tbl, "02_results_tables/Coloc_SLC6A6_SLC6A13_Summary.csv")
fwrite(coloc_locus_pvals, "01_clean_data/coloc_locus_regional_pvals.csv")
message("[04_mr_mvmr_coloc v2] Completed Two-Sample MR, MVMR, and dual-build SLC6A6/SLC6A13 colocalization.")

report_stage_outputs("Stage_04_MR_MVMR_Coloc")
sync_results_to_drive("Stage_04")

# ==============================================================================
# [BOTTOM] Copy 01_clean_data/ & 02_results_tables/ Back to Google Drive & Audit
# Style: Flat linear execution (ZERO curly braces)
# ==============================================================================

report_stage_outputs("ALL_STAGES_00_TO_04_FINAL")
sync_results_to_drive("FINAL_COMPLETE")

