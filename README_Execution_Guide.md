# End-to-End Multi-Omics & Human Genetic Causality Pipeline (v4 Forensic-Audit Edition)
## Taurine Transport (`SLC6A6`), Skeletal Muscle Mass, Osmotic-Solute Homeostasis, and Cardiac Autonomic & Urinary Solute Traits

### 1. Project Directory Tree
```text
.
├── README_Execution_Guide.md
├── run_all_pipeline.R                 # Sequential R master runner (ZERO curly braces)
├── Colab_Native_R_Stages_00_to_04.R   # Colab Native R runtime runner (ZERO curly braces)
├── 00_raw_data/
│   ├── gtex_hpa/                      # GTEx v8 median TPM & HPA v24 consensus tissue + single-cell nTPM
│   ├── geo_bulk/                      # 6 curated paired human exercise cohorts (RNA-seq & microarrays)
│   ├── geo_scrna/                     # 4-organ adult human snRNA-seq/scRNA-seq matrices
│   ├── gtex_eqtl/                     # EBI eQTL Catalogue GTEx v8 SLC6A6 cis-eQTL slices (QTS000015)
│   └── gwas_sumstats/                 # NHGRI-EBI GWAS Catalog harmonized summary statistics & 1000G EUR LD
├── 01_clean_data/                     # Harmonized metadata, paired long tables, single-cell dot/UMAP & MR pairs
├── 02_results_tables/                 # Publication tables (Tables 1-7, S1-S2), sensitivity & power audits
├── 03_figures/                        # Vector PDF + 600-DPI PNG/LZW TIFF Figures 1-5
└── scripts/
    ├── 00_setup_packages.R
    ├── 01_gtex_hpa_baseline.R
    ├── 02_geo_paired_scrna_extract.R
    ├── 03_lmm_gsva_network.R
    ├── 04_mr_mvmr_coloc.R
    ├── 05_publication_figures.R
    ├── helper_csv_to_mtx.py
    ├── helper_ebi_download.py
    ├── helper_gwas_filter.py
    └── helper_remote_tabix.py
```

### 2. Key v4 Methodological Safeguards
1. **Flat Linear R Style (Zero Curly Braces `{}`)**: Every `.R` script (`00`–`05`, `run_all_pipeline.R`, `Colab_Native_R_Stages_00_to_04.R`) contains strictly zero `{` or `}` characters for direct line-by-line interactive console execution.
2. **GTEx v8 + HPA v24 Cross-Atlas Validation (`Stage 01`)**: Includes Liver as a hepatic taurine-biosynthesis positive control, matches all 8 HPA v24 consensus tissues and 21 HPA v24 single-cell lineages (including `myonuclei`, `cardiomyocytes`, `hepatocytes`, and `proximal tubule cells`), and exports cross-atlas concordance (`Table1B_GTEx_HPA_Concordance.csv`).
3. **Genuine Adult Human Multi-Organ `snRNA-seq` / `scRNA-seq` (`Stage 02`)**: Profiles young healthy adult human vastus lateralis `snRNA-seq` (`GSE167186`, Perez et al., 2022; ages 19–22 yr, recovering authentic Type I slow-twitch and Type II fast-twitch myonuclei), adult human myocardium (`GSE109816`, Wang et al., 2020; lineage-aware `mt < 72%` cardiomyocyte vs `< 20%` non-myocyte QC preserving adult cardiomyocytes), adult kidney `snRNA-seq` (`GSE131882`), and isolated eccrine sweat gland / skin `scRNA-seq` (`GSE221927;GSE130973`) with z-scored cluster specificity annotation.
4. **Exact Two-Stage Paired Exercise Meta-Analysis (`Stage 03`)**: Zero cross-platform `ComBat` merging. Runs exact 1:1 within-cohort paired `limma` (`~ Subject + Timepoint`) and preserves exact `limma` moderated-`t` p-values and `t`-distribution CIs when `K = 1` (and exact paired `t`-test `df = N - 1` for single-cohort `ssGSEA`), pooling `K >= 2` cohorts via REML random-effects `metafor::rma.uni`. Restricts `ssGSEA` modules strictly to tissue-expressed genes (`GTEx TPM >= 1.0`), performs within-cohort z-standardized and platform-stratified `rmcorr`, and deduplicates redundant leading-edge GO-BP / Reactome GSEA pathways.
5. **STROBE-MR Compliant 2SMR, Multi-Model MVMR, LD-Adjusted `cis`-eQTL MR & Colocalization (`Stage 04`)**: Strictly orients all variants to `beta.exposure > 0`, reports exact Burgess et al. (2016) overlap relative bias, tests collider-free 4-exposure (`ALM + BMI + Standing Height + Cystatin-C eGFRcys`) and parsimonious 3-exposure MVMR (`MVMR-IVW`, `MVMR-Median`, `MVMR-Egger` incl. intercept, `MVMR-Lasso`) vs creatinine-based `eGFRcrea`, runs both strict independent (`r^2 < 0.001`) and 1000G EUR LD-adjusted (`r^2 < 0.1, correl = TRUE`) GTEx v8 `SLC6A6` `cis`-eQTL drug-target MR using exact `ac/an` EAF, and reports all five Bayesian colocalization posteriors (`PP.H0`–`PP.H4`).

### 3. Execution Steps
```bash
# Step 1: Verify/install R & Python dependencies
Rscript scripts/00_setup_packages.R

# Step 2: Run Stages 01-05 sequentially (or offload Stage 04 to Google Colab Native R)
Rscript scripts/01_gtex_hpa_baseline.R
Rscript scripts/02_geo_paired_scrna_extract.R
Rscript scripts/03_lmm_gsva_network.R
Rscript scripts/04_mr_mvmr_coloc.R
Rscript scripts/05_publication_figures.R
```
