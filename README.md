# Taurine Transporter (`SLC6A6`), Exercise Transcriptomics and Mendelian Randomization

Reproducible pipeline (Stages `00` to `05`) combining a cross-tissue and single-cell expression atlas, a two-stage meta-analysis of paired human exercise transcriptomes, and two-sample / multivariable Mendelian randomization with colocalization for plasma taurine, `SLC6A6` expression and appendicular lean mass.

## What changed in v3 (peer-review revision)
- Exercise cohorts audited: `GSE117070` is HERITAGE vastus lateralis (not blood); `GSE28422` restricted to young adults and used only as a resistance comparator; `GSE107934` aerobic and resistance arms and 1 h / 4 h biopsies analysed separately; leukocyte cohorts `GSE28498` and `GSE111552` added.
- No cross-platform ComBat merging: within-cohort paired `limma` plus REML random-effects meta-analysis (`metafor`) with I^2; Hedges' g_z computed on the same 1:1 pairs.
- Repeated-measures correlation (`rmcorr`) restricted to the 11 muscle-expressed genes; ssGSEA modules use panel genes only.
- Real 4-organ Seurat v5 single-cell analysis (adult donors only), with QC and co-detection tables.
- GTEx liver added as the taurine-synthesis control.
- MR: positive exposure orientation before MR-Egger, weighted median, MR-PRESSO, sample-overlap bias audit, collider-free MVMR (ALM + BMI + standing height + cystatin C eGFR) with MVMR-IVW / median / Egger, GTEx `SLC6A6` cis-eQTL MR, and colocalization reporting PP.H0 to PP.H4.

## Main results (all values from `02_results_tables/`)
- Muscle `SLC6A6` mRNA falls transiently 1 h after aerobic exercise; no consistent change after training (heterogeneous).
- Acute exercise markedly changes `AQP4` and `SLC12A2`.
- Plasma taurine and `SLC6A6` cis-eQTLs show no causal association with resting HRV, HRR60 or urinary solutes.
- The lean mass to urinary creatinine association attenuates by about 57% after adjustment for height, BMI and cystatin C eGFR.

## Repository structure
```text
.
├── run_all_pipeline.R                    # Sequential runner, Stages 00-05
├── Colab_Native_R_Stages_00_to_04.R      # Single-file Colab native R runner
├── Colab_Native_R_Stages_00_to_04.ipynb  # Step-by-step Colab notebook
├── 00_raw_data/                          # Download cache (empty in repo)
├── 01_clean_data/                        # Harmonized inputs, scRNA coordinates, MR inputs
├── 02_results_tables/                    # All result tables (CSV)
├── 03_figures/                           # Figures 1-5 (PDF, 600-DPI PNG, TIFF)
└── scripts/
    ├── 00_setup_packages.R
    ├── 01_gtex_hpa_baseline.R
    ├── 02_geo_paired_scrna_extract.R
    ├── 02b_refresh_adult_muscle_scrna.R  # Rebuilds only the adult muscle scRNA organ
    ├── 03_lmm_gsva_network.R
    ├── 04_mr_mvmr_coloc.R
    ├── 05_publication_figures.R
    ├── helper_ebi_download.py            # FTP/HTTPS resumable EBI downloader
    ├── helper_gwas_filter.py             # Streaming GWAS filter
    ├── helper_remote_tabix.py            # Pure-Python remote tabix/BGZF slicer (FTP + HTTPS)
    └── helper_csv_to_mtx.py              # Low-memory CSV to MatrixMarket converter
```

## Quick start
1. Open `Colab_Native_R_Stages_00_to_04.ipynb` in Google Colab with the R runtime and run cells 00 to 04 in order.
2. Copy `01_clean_data/` and `02_results_tables/` back, then render figures locally: `Rscript scripts/05_publication_figures.R`.

All R scripts use a flat linear style without curly braces.

## Data sources
GTEx v8, Human Protein Atlas, GEO (`GSE107934`, `GSE120862`, `GSE117070`, `GSE28422`, `GSE28498`, `GSE111552`, `GSE147457`, `GSE143704`, `GSE221927`, `GSE130973`, `GSE131882`, `GSE109816`), eQTL Catalogue GTEx v8, and GWAS Catalog (`GCST90200420`, `GCST90281263`, `GCST90281265`, `GCST004732`, `GCST005848`, `GCST90000025`, `GCST90013987`-`89`, `GCST006900`, `GCST90245992`, `GCST90103635`, `GCST008059`).

## License
MIT (see `LICENSE`).
