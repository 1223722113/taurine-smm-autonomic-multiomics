# Taurine Transport (`SLC6A6`), Skeletal Muscle Mass, Osmotic-Solute Homeostasis, and Cardiac Vagal Recovery

End-to-end reproducible multi-omics and human genetic causality pipeline (Stages `00`–`05`), integrating cross-tissue & single-cell transcriptomics, ComBat-harmonized paired human exercise cohorts, and two-sample / multivariable Mendelian randomization (`2SMR`, `MVMR`, and dual-build `cis`-colocalization).

## Repository Structure

```text
.
├── README.md
├── README_Execution_Guide.md
├── LICENSE
├── CITATION.cff
├── run_all_pipeline.R                        # Master sequential R runner (Stages 00-05, zero curly braces)
├── Colab_Native_R_Stages_00_to_04.R          # Single-file Google Colab Native R runner (Stages 00-04)
├── Colab_Native_R_Stages_00_to_04.ipynb      # Step-by-step Google Colab Native R notebook (Stages 00-04)
├── 00_raw_data/                              # Cache directories for GTEx/HPA, GEO matrices & GWAS sumstats
├── 01_clean_data/                            # Locked 21-gene panel, harmonized GEO metadata, MR & coloc inputs
├── 02_results_tables/                        # Computed statistical summary CSVs (Tables 1-3, MVMR, Coloc, GSEA)
├── 03_figures/                               # Publication-grade Figures 1-5 (Vector PDF, 600-DPI PNG & LZW TIFF)
└── scripts/
    ├── 00_setup_packages.R                   # CRAN, Bioconductor & GitHub dependency installer/verifier
    ├── 01_gtex_hpa_baseline.R                # GTEx v8 & Human Protein Atlas baseline expression & Tau specificity
    ├── 02_geo_paired_scrna_extract.R         # Automated GEO paired exercise extraction & ComBat harmonization
    ├── 03_lmm_gsva_network.R                 # Paired LMM (lme4/lmerTest), ssGSEA (GSVA) & GO/Reactome GSEA
    ├── 04_mr_mvmr_coloc.R                    # Non-UKB Taurine & ALM 2SMR, MVMR (BMI + eGFR) & cis-colocalization
    ├── 05_publication_figures.R              # Publication-grade vector & 600-DPI multi-panel figures (patchwork)
    ├── helper_ebi_download.py                # Dual-protocol EBI FTP/HTTPS resumable downloader with gzip check
    └── helper_gwas_filter.py                 # Low-memory streaming GWAS summary statistics filter
```

## Quick Start

### Option A: Hybrid Google Colab Native R + Local Figure Rendering
1. Open `Colab_Native_R_Stages_00_to_04.ipynb` in Google Colab with the **Native R** runtime (`Runtime -> Change runtime type -> R`).
2. Execute Cells `00` through `04` sequentially to run heavy data retrieval, batch harmonization, paired LMM/GSVA/GSEA, and GWAS `2SMR / MVMR / coloc`, then sync `01_clean_data/` and `02_results_tables/` locally.
3. Render publication-grade Figures `1`–`5` locally:
   ```bash
   Rscript scripts/05_publication_figures.R
   ```

### Option B: Full Local Sequential Execution
```bash
Rscript scripts/00_setup_packages.R
Rscript run_all_pipeline.R
```

## Data Sources
- **Cross-Tissue Expression**: GTEx v8 Portal (`https://gtexportal.org`) and Human Protein Atlas (`https://www.proteinatlas.org`).
- **Paired Human Exercise Transcriptomes (NCBI GEO)**: `GSE107934`, `GSE120862`, `GSE28422` (vastus lateralis), and `GSE117070` (whole blood).
- **GWAS Summary Statistics (NHGRI-EBI GWAS Catalog & IEU OpenGWAS)**:
  - Circulating Taurine (CLSA European): `GCST90200420` (Chen et al., 2023)
  - Cardiac Autonomic Recovery (`lnRMSSD`, `lnSDNN`, `pvRSA/HF`, `HRR60`): `GCST90281263`, `GCST90281265` (Tegegne et al., 2023), `GCST004732` (Nolte et al., 2017), `GCST005848` (Verweij et al., 2018)
  - Appendicular Lean Mass (`ALM`): `ebi-a-GCST90000025` / `GCST90000025` (Pei et al., 2020)
  - Quantitative Urinary Solutes & Electrolytes: `GCST90013987` (urinary creatinine), `GCST90013988` (urinary potassium), `GCST90013989` (urinary sodium)
  - Multivariable MR Covariates: `ieu-b-40` / `GCST006900` (BMI; Yengo et al., 2018) and `ebi-a-GCST008059` / `GCST008059` (CKDGen eGFR; Wuttke et al., 2019)

## License
Released under the MIT License (see `LICENSE`).
