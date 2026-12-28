# ==============================================================================
# Script: run_all_pipeline.R (v6 Peer-Review Overhaul Master Runner)
# Purpose: End-to-end sequential execution of Stages 00 through 05 (+ optional 06)
# Style: Flat linear execution (ZERO curly braces)
# ==============================================================================

source("scripts/00_setup_packages.R")
source("scripts/01_gtex_hpa_baseline.R")
source("scripts/02_geo_paired_scrna_extract.R")
source("scripts/03_lmm_gsva_network.R")
source("scripts/04_mr_mvmr_coloc.R")
source("scripts/05_publication_figures.R")

py_cmd <- if (nzchar(Sys.which("python3")) && !grepl("WindowsApps", Sys.which("python3"), ignore.case = TRUE)) "python3" else "python"
py_status <- if (file.exists("scripts/06_build_manuscript_docx.py")) system(paste(py_cmd, "scripts/06_build_manuscript_docx.py --strict")) else 0L
if (py_status != 0L) warning("Python strict manuscript compilation returned non-zero status; check required CSVs.")
message("[run_all_pipeline v6] Full multi-omics, Harmony snRNA/scRNA, MetaMEx-validated exercise meta-analysis, eQTLGen/MVMR-Qhet & 7-figure pipeline finished.")
