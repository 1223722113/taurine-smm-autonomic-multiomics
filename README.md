# Multi-Organ Single-Cell and Single-Nucleus Architecture of `SLC6A6`, Exercise-Induced Sarcolemmal Remodelling, and Human Genetic Dissection of Taurine, Autonomic Recovery, and Athletic Hydration Paradoxes (v6.0.0)

## 1. Key Practical Findings at a Glance

| Applied Scenario | Practical Verdict | Key Multi-Omic & Genetic Evidence |
| :--- | :--- | :--- |
| **Multi-day oral loading (5 g/day × 7 d)** to raise muscle taurine | **Not supported** (unlikely to work) | Human biopsies show zero muscle gain (Galloway et al., 2008); muscle `SLC6A6` is already concentrated in slow Type I fibres (`21.31%`, 6.3-fold above Type II `3.39%`) with null chronic training shift across 20 independent MetaMEx cohorts (`P = 0.515`). |
| **Chronic daily supplementation** to improve resting HRV, routine `HRR50`, or urinary solutes | **No causal benefit** under resting conditions | CLSA plasma taurine 2SMR (all 7 outcomes `P = 0.202–0.955`; `HRR50` MR-PRESSO corrected `P = 0.613`) and `eQTLGen` Whole Blood `SLC6A6` MR (`N = 30,029`, `F = 1,063.2 / 174.5`, 80% power MDE `0.015–0.079 SD`, colocalization `PP.H1 = 0.992–0.995`) are uniformly null. |
| **Single acute pre-exercise dose (1–3 g, 1–2 h pre-bout)** for endurance performance | **Potentially useful** (small-to-moderate acute benefit) | Prior human RCT meta-analyses support single acute pre-exercise dosing without multi-day loading (Waldron et al., 2018); transient high plasma pulses fall outside resting germline MR inference. |
| **Oral taurine during hot-humid exercise-heat dehydration (1.5%–2.0% fluid loss)** | **Plausible mechanism; unproven** for vagal recovery | Full-scale 77,293-cell atlas shows eccrine `SLC6A6`/`NFAT5` localize to reabsorptive ducts (`11.24% / 34.81%`), not `AQP5+` secretory coils (`0.18%` triple+); requires thermally clamped crossover RCTs. |
| **Fixed spot urinary creatinine / USG cutoffs** in tall or muscular athletes | **Misleading** (false-positive dehydration flags) | Standing height jointly drives slower `HRR50` (`MVMR-Qhet β = −0.1525, P = 1.19 × 10⁻⁸`) and higher urinary creatinine (`+0.0346, P = 0.032`) alongside `eGFRcys` (`−0.0818, P = 0.033`), attenuating BIA-ALM by 57%–73%; scale hydration baselines by height & `eGFRcys`. |

---

## 2. Repository Structure
```text
.
├── README.md                            # Project overview & practical verdict summary
├── README_Execution_Guide.md            # Step-by-step reproducible execution guide
├── CITATION.cff                         # Machine-readable citation metadata (v6.0.0)
├── LICENSE                              # MIT License
├── run_all_pipeline.R                   # Sequential R master runner (Stages 00–05, zero curly braces)
├── Colab_Native_R_Stages_00_to_04.R     # Colab Native R runtime flat script (Stages 00–04)
├── Colab_Native_R_Stages_00_to_04.ipynb # Ready-to-run Google Colab Native R notebook
├── 01_clean_data/                       # Harmonized metadata, MetaMEx timeline, volcano & MR summary pairs
├── 02_results_tables/                   # Publication tables (Main Tables 1–9 sources & Supplementary Tables S1–S7)
├── 03_figures/                          # Seven multi-panel publication figures (PDF + 600-DPI PNG + LZW TIFF)
└── scripts/
    ├── 00_setup_packages.R              # Package & Bioconductor environment setup (incl. harmony, MVMR)
    ├── 01_gtex_hpa_baseline.R           # GTEx v8 (9 organs incl. Liver) & HPA v24 bulk/single-cell cross-validation
    ├── 02_geo_paired_scrna_extract.R    # Full-scale Harmony 4-organ snRNA/scRNA atlas (77,293 post-QC cells/nuclei)
    ├── 03_lmm_gsva_network.R            # edgeR/limma-voom, finite-sample t Hedges' g_z, MetaMEx replication, MYH7/MYH2 rmcorr, GSEA
    ├── 04_mr_mvmr_coloc.R               # Symmetric 2SMR, eQTLGen/GTEx tiered cis-eQTL MR, 15-pair coloc, MVMR-Qhet & 0%-UKB MVMR
    ├── 05_publication_figures.R         # Seven Nature/Science-style multi-panel figures (Figures 1–7)
    ├── helper_csv_to_mtx.py             # Sparse matrix converter for single-cell expression tables
    ├── helper_ebi_download.py           # Resumable downloader for EBI GWAS/eQTL resources
    ├── helper_eqtlgen_fetch.py          # Streamed extractor for eQTLGen Phase I SLC6A6 cis-eQTLs
    ├── helper_gwas_filter.py            # Streaming GRCh38 GWAS Catalog filter
    └── helper_remote_tabix.py           # Remote tabix slicer for EBI eQTL Catalogue GTEx v8 cis windows
```

---

## 3. Methodological Architecture (v6.0.0)
1. **Cross-Validated Multi-Organ Bulk Atlas (`Stage 01`)**: Profiles a pre-specified 21-gene functional panel across 54 GTEx v8 tissues (anchored by liver as the canonical endogenous taurine-biosynthesis positive control, with sun-exposed lower-leg and non-sun-exposed suprapubic skin reported separately) and cross-validates against HPA v24 bulk and 21-lineage single-cell consensus atlases (Spearman `ρ = 0.863–0.974`).
2. **Full-Scale Harmony-Integrated 4-Organ `snRNA-seq` / `scRNA-seq` Atlas (`Stage 02`)**: Zero arbitrary donor downsampling (`77,293` post-QC cells/nuclei across 25 lineages), within-organ Q99 doublet exclusion, full 32-library per-donor QC disclosure (`TableS_scRNA_DonorQC_Breakdown.csv`), young-adult vastus lateralis `snRNA-seq` (`GSE167186`, ages 19–22 yr), Harmony cross-study skin + isolated eccrine sweat gland integration (`GSE221927;GSE130973`) plus within-`GSE221927` sensitivity, all three healthy kidney cortex controls (`GSE131882`), and non-circular structural sarcomeric cardiac QC (`GSE109816`, excluding `RYR2`/`ATP2A2` from QC gating).
3. **Native-Platform Exercise Meta-Analysis & Independent MetaMEx Replication (`Stage 03`)**: Zero cross-platform `ComBat` merging. Uses `edgeR::calcNormFactors()` + `limma::voom()` on raw RNA-seq counts and `limma-trend` on microarrays; finite-sample `t(df = ΣN − K)` paired `Hedges' g_z` synthesis for `K = 2` contrasts with BH FDR strictly across tissue-expressed genes; within-cohort mean z-score modules; biopsy `MYH7/MYH2` fibre-ratio partial-correlation `rmcorr` sensitivity (`r_partial = 0.467, q = 3.06 × 10⁻⁴` for `SLC6A6–ATP2A2`); whole-transcriptome 4 h paired meta-volcano (`8,671` genes) and leading-edge-deduplicated GO-BP/Reactome GSEA; and strictly non-overlapping external replication across 66 MetaMEx studies (`Table_MetaMEx_External_Replication.csv`).
4. **Symmetric STROBE-MR 2SMR, Tiered `eQTLGen` + GTEx `cis`-eQTL MR, 15-Pair Colocalization, and `MVMR-Qhet` (`Stage 04`)**: Tests both non-overlapping CLSA plasma taurine (`N = 8,219`; flagging 10/16 low-frequency `MAF < 5%` IVs) and UKB fat-mass-adjusted ALM symmetrically across all seven outcomes (`lnRMSSD`, `lnSDNN`, `HF-HRV/pvRSA`, 50-s post-exercise `HRR50` [`GCST005848`], urinary creatinine, sodium, and potassium) with Brion et al. (2013) 80% statistical power MDEs and positive-oriented MR-Egger/MR-PRESSO diagnostics. Integrates `eQTLGen` Phase I Whole Blood (`N = 30,029`) with six GTEx v8 tissues across 78 tiered `cis`-eQTL MR tests and 15-pair five-posterior colocalization. Harmonizes all MVMR exposures (`ALM`, `Height`, `BMI`, `eGFRcys [1-SD = 0.228 ln units]`, `eGFRcrea`) to per-1-SD scale with overlap-adjusted conditional `F` (`phenocov_mvmr`), weak-instrument-robust `MVMR-Qhet` (Sanderson et al., 2021), and 0%-UKB covariate sensitivity (`Wood 2014`, `Locke 2015`, `Pattaro 2016`).
5. **Seven Publication-Grade Multi-Panel Figures (`Stage 05`)**: Generates vector PDFs, 600-DPI PNGs, and LZW TIFFs in `03_figures/` (`Figure1`–`Figure7`).

---

## 4. Quick-Start Execution
```bash
# Step 1: Verify/install R & Bioconductor packages (R >= 4.4)
Rscript scripts/00_setup_packages.R

# Step 2: Run Stages 01–05 sequentially (or run Stage 04 via Colab_Native_R_Stages_00_to_04.ipynb)
Rscript scripts/01_gtex_hpa_baseline.R
Rscript scripts/02_geo_paired_scrna_extract.R
Rscript scripts/03_lmm_gsva_network.R
Rscript scripts/04_mr_mvmr_coloc.R
Rscript scripts/05_publication_figures.R
```

*Note: All manuscript `.docx` drafts are intentionally excluded from this public code and results repository.*
