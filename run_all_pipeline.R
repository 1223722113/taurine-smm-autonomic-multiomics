# ==============================================================================
# Script: run_all_pipeline.R (v2 Audited Master Runner)
# Purpose: End-to-end sequential execution of Stages 00 through 05
# Style: Flat linear execution (ZERO curly braces)
# ==============================================================================

source("scripts/00_setup_packages.R")
source("scripts/01_gtex_hpa_baseline.R")
source("scripts/02_geo_paired_scrna_extract.R")
source("scripts/03_lmm_gsva_network.R")
source("scripts/04_mr_mvmr_coloc.R")
source("scripts/05_publication_figures.R")

message("[run_all_pipeline v2] Full multi-omics, MR, and publication figure pipeline finished.")
