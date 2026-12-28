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
  "broom", "broom.mixed", "metafor", "rmcorr", "hdf5r", "Seurat", "harmony", "MendelianRandomization",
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
