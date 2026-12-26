# Taurine Transporter (`SLC6A6`), Exercise Transcriptomics and STROBE-MR Genetic Causality

Reproducible multi-omics and Mendelian randomization pipeline (Stages `00` to `05`, **v4 Forensic-Audit Rebuilt**) integrating cross-validated bulk atlases (GTEx v8 + HPA v24), four adult human single-nucleus/single-cell datasets (`26,299` post-QC cells/nuclei across `25` lineages), a two-stage paired human exercise meta-analysis without cross-platform ComBat merging, and STROBE-MR univariable, multi-model collider-free multivariable, GTEx v8 `SLC6A6` cis-eQTL drug-target MR, and Bayesian colocalization.

## Key upgrades in v4 (forensic audit & full rebuild)
- **Stage 01 (`scripts/01_gtex_hpa_baseline.R`)**: Fixed HPA v24 tissue (`8` organs) and single-cell (`21` cell types) matching, added cross-atlas concordance (`Table1B_GTEx_HPA_Concordance.csv`, Spearman $\rho = 0.863$–$0.974$, all $P \le 4.91 \times 10^{-7}$), anchored against liver as the endogenous taurine-biosynthesis positive control (`CDO1` `33.7x` GTEx / `47.8x` HPA; `CSAD` `5.4x` / `5.2x`), and exported both skeletal muscle (`11` genes) and leukocyte (`6` genes) `TPM >= 1.0` filters.
- **Stage 02 (`scripts/02_geo_paired_scrna_extract.R`)**: Replaced dissociated muscle scRNA-seq with young adult vastus lateralis **snRNA-seq `GSE167186`** (Perez et al., 2022, ages 19–22 yr; `3,468` nuclei), resolving `1,154` Type I slow myonuclei (`18.89%` `SLC6A6+`, `95.32%` `ATP2A2+`) vs `1,545` Type II fast myonuclei (`4.60%` `SLC6A6+`, `4.1x` slow-fibre enrichment). Upgraded adult myocardium **`GSE109816`** with lineage-aware Wang et al. (2020) QC (`mt < 72%` for cardiomyocytes), recovering `4,680` adult cardiomyocytes (`93.93%` `RYR2+`, `95.19%` `ATP2A2+`, `4.06%` `SLC6A6+`). Upgraded Z-scored cluster annotation separating eccrine ductal (`15.18%` `SLC6A6+`, `49.59%` `NFAT5+`) from secretory clear/dark (`64.38%` `AQP5+`, `73.28%` `SLC12A2+`, `1.27%` `SLC6A6+`) cells in `GSE221927`/`GSE130973`. Corrected all GEO cohort citations (`GSE117070` HERITAGE vastus lateralis; `GSE28498` Sakharov et al., 2012; `GSE111552` PBMC 18-wk).
- **Stage 03 (`scripts/03_lmm_gsva_network.R`)**: Preserved exact `limma` moderated-t $P$ values and $t$-distribution CIs when $K = 1$ (eliminating normal-Z inflation in single-cohort contrasts); restricted `ssGSEA` modules strictly to `GTEx TPM >= 1.0` tissue-expressed genes with exact paired $t$-tests when $K = 1$; added within-cohort z-standardized and platform-stratified `rmcorr` (`SLC6A6_Coexpression_Platform_Sensitivity.csv`, confirming `SLC6A6`–`ATP2A2` replication in both RNA-seq $r_{\text{rm}} = 0.446, q = 0.042$ and GPL570 $r_{\text{rm}} = 0.574, q = 0.001$); filtered unexpressed zero-variance transcripts prior to meta-Z GSEA (reducing rank ties to `0.02%`, `145 / 4,571` significant GO-BP/Reactome pathways with Jaccard `< 0.45` leading-edge deduplication).
- **Stage 04 (`scripts/04_mr_mvmr_coloc.R`)**: Exact `ac/an` EAF extraction for GTEx v8 eQTLs; full 6-tissue `SLC6A6` cis-eQTL inventory (`Table_SLC6A6_cis_eQTL_Inventory.csv`, documenting `Heart_Left_Ventricle` `QTD000256` with `0 / 4,370` variants `< 5e-4`); dual strict independent (`r^2 < 0.001`) and 1000G EUR LD-adjusted (`r^2 < 0.1, correl = TRUE`) cis-eQTL MR (`68` tests, minimum $q = 0.824$ / `0.893`); multi-model MVMR (`4-Exp Primary eGFRcys`, `3-Exp +Height +eGFRcys`, `3-Exp +BMI +eGFRcys`, `4-Exp Collider eGFRcrea`) across `MVMR-IVW`, `MVMR-Median`, `MVMR-Egger` (reporting intercept & $P$), and `MVMR-Lasso`; Bayesian colocalization reporting all five posteriors (`PP.H0`–`PP.H4`, skin/blood `PP.H1 = 0.83–0.98`, max `PP.H4 = 0.008`); Burgess et al. (2016) overlap relative bias audit (`0.0%` for CLSA taurine; `0.898%` for UKB ALM).
- **Stage 05 (`scripts/05_publication_figures.R`)**: 100% dynamic figure rendering directly from v4 CSVs (zero hardcoded statistics) at 600 DPI PNG, vector PDF, and LZW TIFF.

## Main findings (verified from `02_results_tables/`)
- **Organ & fibre specialization**: Skeletal muscle expresses `SLC6A6` `13.5x` above liver (`20.05` vs `1.48` TPM; HPA `18.7x`) and concentrates `SLC6A6` `4.1x` in Type I slow myonuclei (`18.89%`) vs Type II fast myonuclei (`4.60%`), co-detected with `ATP2A2` in `18.37%` of slow myonuclei.
- **Exercise dynamics**: Vastus lateralis `SLC6A6` declines transiently 1 h post-aerobic exercise (`log2FC = -0.455`, $q = 0.010$, $I^2 = 0.0\%$) and is heterogeneous after chronic training ($I^2 = 67.8\%$, $P = 0.156$), whereas `AQP4` (4 h `log2FC = -0.764`, $q = 2.24 \times 10^{-21}$) and `SLC12A2/NKCC1` (1 h `log2FC = -0.460`, $q = 0.008$) undergo far larger acute reductions.
- **Null germline taurine & `SLC6A6` causality**: Non-overlapping CLSA plasma taurine 2SMR ($P = 0.202$–$0.955$) and all 68 strict/LD-adjusted GTEx v8 `SLC6A6` cis-eQTL MR tests ($q \ge 0.824$) show no causal effect on resting HRV, post-exercise HRR60, or urinary solutes.
- **Stature collinearity explains BIA-ALM urinary creatinine**: Univariable ALM $\to$ urinary creatinine ($\beta = 0.0649, P = 1.06 \times 10^{-20}$) stays intact adjusting only for BMI + eGFRcys ($\beta = 0.0719, P = 3.66 \times 10^{-16}$, conditional $F = 61.1$), but attenuates by `57%` in four-exposure MVMR ($P = 0.072$) and `73%` to complete nullity across all four estimators in parsimonious height + eGFRcys MVMR (IVW/Median/Egger/Lasso $P = 0.151$–$0.536$, Egger intercept $P = 0.232$).

## Repository structure
```text
.
├── run_all_pipeline.R                    # Sequential flat-linear runner (Stages 00-05)
├── Colab_Native_R_Stages_00_to_04.R      # Unified Colab Native R script (ZERO curly braces)
├── Colab_Native_R_Stages_00_to_04.ipynb  # Step-by-step Colab Native R notebook
├── README_Execution_Guide.md             # Detailed execution and troubleshooting guide
├── 00_raw_data/                          # Raw download cache directories (.gitkeep only)
├── 01_clean_data/                        # Harmonized inputs, snRNA/scRNA coords, MR inputs
├── 02_results_tables/                    # All 21 verified Stage 01-04 CSV tables + R session info
├── 03_figures/                           # Figures 1-5 (PDF, 600-DPI PNG, LZW TIFF)
└── scripts/
    ├── 00_setup_packages.R
    ├── 01_gtex_hpa_baseline.R
    ├── 02_geo_paired_scrna_extract.R
    ├── 03_lmm_gsva_network.R
    ├── 04_mr_mvmr_coloc.R
    ├── 05_publication_figures.R
    ├── helper_ebi_download.py            # FTP/HTTPS resumable EBI downloader
    ├── helper_gwas_filter.py             # Streaming GWAS filter
    ├── helper_remote_tabix.py            # Pure-Python remote tabix/BGZF slicer (FTP + HTTPS)
    └── helper_csv_to_mtx.py              # Low-memory CSV to MatrixMarket converter
```

All `.R` scripts strictly adhere to flat linear syntax (**zero curly braces `{}`**) and pass `R parse()` verification.

## Quick start
1. **Stages 00–04 (Colab Native R or Local R >= 4.4)**: Open `Colab_Native_R_Stages_00_to_04.ipynb` in Google Colab (`Runtime -> Change runtime type -> R`) and run sequentially, or run `Rscript scripts/00_setup_packages.R` through `04_mr_mvmr_coloc.R` locally.
2. **Stage 05 (Publication Figures)**: Run `Rscript scripts/05_publication_figures.R` to render all 5 dynamic figures in `03_figures/`.

## Data sources
GTEx v8, Human Protein Atlas v24, NCBI GEO (`GSE107934`, `GSE120862`, `GSE117070`, `GSE28422`, `GSE28498`, `GSE111552`, `GSE167186`, `GSE221927`, `GSE130973`, `GSE131882`, `GSE109816`), EBI eQTL Catalogue GTEx v8 (`QTS000015`: `QTD000251`, `QTD000256`, `QTD000281`, `QTD000311`, `QTD000316`, `QTD000356`), and NHGRI-EBI GWAS Catalog (`GCST90200420`, `GCST90281263`, `GCST90281265`, `GCST004732`, `GCST005848`, `GCST90000025`, `GCST90013987`–`89`, `GCST006900`, `GCST90245992`, `GCST90103635`, `GCST008059`).

## License
MIT (see `LICENSE`).
