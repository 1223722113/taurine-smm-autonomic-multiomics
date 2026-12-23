# Execution Guide — Multi-Omics & Human Genetic Causality Pipeline (v2 Audited)
## Taurine Transport (`SLC6A6`), Skeletal Muscle Mass, Osmotic-Solute Homeostasis, and Cardiac Vagal Recovery

### 1. Pipeline Highlights
1. **Flat Linear R Execution Style**: All R scripts (`scripts/00_setup_packages.R` through `scripts/05_publication_figures.R`, `run_all_pipeline.R`, and `Colab_Native_R_Stages_00_to_04.R`) enforce flat functional pipelines with **strictly zero curly braces**.
2. **Sample-Level GEO Metadata Hygiene**: Restricts `Timepoint_Class` (`PRE`, `ACUTE_POST`, `CHRONIC_POST`) and `Subject_ID` parsing strictly to sample-specific GEO attributes (`title`, `source_name_ch1`, `characteristics_ch1*`), harmonized with `sva::ComBat`.
3. **Cross-Version `GSVA` & `ggridges` Ridgeline Enrichment**: Automatically detects `GSVA` API versions (`<1.50` vs `>=1.50`), computes paired LMMs (`lme4`/`lmerTest`), and exports core-enriched pathway gene `t`-statistics for `ggridges` visualization.
4. **Dual-Build (`GRCh38` / `GRCh37`) `2SMR`, `MVMR`, & `cis`-Colocalization**: Evaluates univariable MR (`TwoSampleMR` + `MR-PRESSO`), multivariable MR (`MVMR` adjusting `ALM` simultaneously for `BMI` and `eGFR`), and `coloc::coloc.abf` across `+/-100 kb` flanking `SLC6A6` and `SLC6A13`, with automated local `1000G EUR PLINK` clumping and EBI FTP/HTTPS resumable streaming helpers.

### 2. Step-by-Step Execution
```bash
# Stage 00: Environment & package verification
Rscript scripts/00_setup_packages.R

# Stage 01: GTEx v8 & HPA baseline expression and Tau specificity
Rscript scripts/01_gtex_hpa_baseline.R

# Stage 02: GEO paired human exercise cohort extraction & ComBat harmonization
Rscript scripts/02_geo_paired_scrna_extract.R

# Stage 03: Paired LMM, ssGSEA pathway scoring, co-expression & GO/Reactome GSEA
Rscript scripts/03_lmm_gsva_network.R

# Stage 04: Univariable 2SMR, MVMR (ALM + BMI + eGFR), and cis-locus colocalization
Rscript scripts/04_mr_mvmr_coloc.R

# Stage 05: Render vector PDF + 600-DPI PNG & LZW TIFF Figures 1-5
Rscript scripts/05_publication_figures.R
```
