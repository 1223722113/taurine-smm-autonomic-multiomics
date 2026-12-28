# Multi-Organ Single-Cell/Single-Nucleus Architecture of `SLC6A6`, Exercise-Induced Sarcolemmal Remodelling, and Human Genetic Dissection of Taurine, Autonomic Recovery, and Athletic Hydration Paradoxes (v6)

## 1. Repository Structure
```text
.
├── README.md                          # Overview and methodological highlights
├── README_Execution_Guide.md          # Step-by-step execution guide
├── run_all_pipeline.R                 # Sequential R master runner (Stages 00–05)
├── Colab_Native_R_Stages_00_to_04.R   # Colab Native R runtime flat script (Stages 00–04)
├── Colab_Native_R_Stages_00_to_04.ipynb # Ready-to-run Google Colab Native R notebook
├── 01_clean_data/                     # Harmonized metadata, MetaMEx timeline, volcano & MR summary pairs
├── 02_results_tables/                 # Publication tables (Main Tables 1–8, Supplementary Tables S1–S7)
├── 03_figures/                        # Seven multi-panel publication figures (PDF + 600-DPI PNG)
└── scripts/
    ├── 00_setup_packages.R            # Package & Bioconductor environment setup (incl. harmony, MVMR)
    ├── 01_gtex_hpa_baseline.R         # GTEx v8 (9 organs incl. Liver) & HPA v24 bulk/single-cell cross-validation
    ├── 02_geo_paired_scrna_extract.R  # Full-scale Harmony 4-organ snRNA/scRNA atlas (77,293 post-QC cells/nuclei)
    ├── 03_lmm_gsva_network.R          # edgeR/limma-voom, finite-sample t Hedges' g_z, MetaMEx replication, MYH7/MYH2 rmcorr, GSEA
    ├── 04_mr_mvmr_coloc.R             # Symmetric 2SMR, eQTLGen/GTEx tiered cis-eQTL MR, 15-pair coloc, MVMR-Qhet & 0%-UKB MVMR
    ├── 05_publication_figures.R       # Seven Nature/Science-style multi-panel figures (Figures 1–7)
    ├── helper_csv_to_mtx.py           # Sparse matrix converter for single-cell expression tables
    ├── helper_ebi_download.py         # Resumable downloader for EBI GWAS/eQTL resources
    ├── helper_eqtlgen_fetch.py        # Streamed extractor for eQTLGen Phase I SLC6A6 cis-eQTLs
    ├── helper_gwas_filter.py          # Streaming GRCh38 GWAS Catalog filter
    └── helper_remote_tabix.py         # Remote tabix slicer for EBI eQTL Catalogue GTEx v8 cis windows
```

## 2. Key v6 Methodological Architecture
1. **Cross-Validated Multi-Organ Bulk Atlas (`Stage 01`)**: Profiles a pre-specified 21-gene functional panel across 54 GTEx v8 tissues (anchored by liver as the canonical endogenous taurine-biosynthesis positive control, with sun-exposed lower-leg and non-sun-exposed suprapubic skin reported separately) and cross-validates against HPA v24 bulk and 21-lineage single-cell consensus atlases (Spearman `rho = 0.863–0.974`).
2. **Full-Scale Harmony-Integrated 4-Organ `snRNA-seq` / `scRNA-seq` Atlas (`Stage 02`)**: Zero arbitrary donor downsampling (`77,293` post-QC cells/nuclei across 25 lineages), within-organ Q99 doublet exclusion, full per-donor QC breakdown (`TableS_scRNA_DonorQC_Breakdown.csv`), young adult vastus lateralis `snRNA-seq` (`GSE167186`, ages 19–22 yr; Type I slow `SLC6A6 = 21.31%`, 6.3-fold above Type II fast `3.39%`), Harmony cross-study skin + isolated eccrine sweat gland integration (`GSE221927;GSE130973`) plus within-`GSE221927` sensitivity, all three healthy kidney cortex controls (`GSE131882`), and non-circular structural sarcomeric cardiac QC (`GSE109816`, excluding `RYR2`/`ATP2A2` from QC gating).
3. **Native-Platform Exercise Meta-Analysis & Independent MetaMEx Replication (`Stage 03`)**: Zero cross-platform `ComBat` merging. Uses `edgeR::calcNormFactors()` + `limma::voom()` on raw RNA-seq counts and `limma-trend` on microarrays; finite-sample `t(df = sum(N) - K)` paired `Hedges' g_z` synthesis for `K = 2` contrasts (avoiding normal-`Z` inflation) with BH FDR strictly across tissue-expressed genes; within-cohort mean z-score modules; biopsy `MYH7/MYH2` fibre-ratio partial-correlation `rmcorr` sensitivity (`r_partial = 0.467, q = 3.06e-4` for `SLC6A6-ATP2A2`); whole-transcriptome 4 h paired meta-volcano (`8,671` genes) and leading-edge-deduplicated GO-BP/Reactome GSEA; and strictly non-overlapping external replication across 66 MetaMEx studies (`Table_MetaMEx_External_Replication.csv`).
4. **Symmetric STROBE-MR 2SMR, Tiered `eQTLGen` + GTEx `cis`-eQTL MR, 15-Pair Colocalization, and `MVMR-Qhet` (`Stage 04`)**: Tests both non-overlapping CLSA plasma taurine (`N = 8,219`; flagging 10/16 low-frequency `MAF < 5%` IVs) and UKB fat-mass-adjusted ALM symmetrically across all seven outcomes (`lnRMSSD`, `lnSDNN`, `HF-HRV/pvRSA`, 50-s post-exercise `HRR50` [`GCST005848`], urinary creatinine, sodium, and potassium) with exact Brion et al. (2013) 80% statistical power MDEs and positive-oriented MR-Egger/MR-PRESSO diagnostics. Integrates `eQTLGen` Phase I Whole Blood (`N = 30,029`; strict `F = 1,063.2` and 14-SNP LD-adjusted mean `F = 174.5`; colocalization `PP.H1 = 0.992–0.995`) with six GTEx v8 tissues across 78 tiered `cis`-eQTL MR tests. Harmonizes all MVMR exposures (`ALM`, `Height`, `BMI`, `eGFRcys [1-SD = 0.228 ln units]`, `eGFRcrea`) to per-1-SD scale with overlap-adjusted conditional `F` (`phenocov_mvmr`), weak-instrument-robust `MVMR-Qhet` (Sanderson et al., 2021), and 0%-UKB covariate sensitivity (`Wood 2014`, `Locke 2015`, `Pattaro 2016`).
5. **Seven Publication-Grade Multi-Panel Figures (`Stage 05`)**: Generates vector PDFs and 600-DPI PNGs in `03_figures/` (`Figure1`–`Figure7`).

## 3. Execution Steps
```bash
# Step 1: Verify/install R & Bioconductor packages (R >= 4.4)
Rscript scripts/00_setup_packages.R

# Step 2: Execute Stages 01-05 sequentially (or run Stage 04 via Colab_Native_R_Stages_00_to_04.ipynb)
Rscript scripts/01_gtex_hpa_baseline.R
Rscript scripts/02_geo_paired_scrna_extract.R
Rscript scripts/03_lmm_gsva_network.R
Rscript scripts/04_mr_mvmr_coloc.R
Rscript scripts/05_publication_figures.R
```

*Note: All manuscript text files (`.docx`) are intentionally excluded from this code and results repository.*
