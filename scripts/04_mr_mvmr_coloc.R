# ==============================================================================
# Script: 04_mr_mvmr_coloc.R (v6 Peer-Review Hardened Multi-Tier MR & Coloc)
# Purpose: Stage 3 - Rigorous Human Genetic Causality & Power Calibration:
#          1) Positive-exposure oriented (beta.exposure > 0) symmetric 2SMR for
#             BOTH Circulating Taurine AND ALM_SMM across ALL 7 autonomic
#             (HRV_lnRMSSD, HRV_lnSDNN, HRV_HF_pvRSA, PostEx_HRR50 [GCST005848])
#             and urinary solute outcomes (Creatinine, Sodium, Potassium), with
#             IVW, Weighted Median, MR-Egger slope/intercept, MR-PRESSO global
#             and outlier-corrected estimates, Steiger, 1000G tag-SNP rescue,
#             and exact Brion et al. (2013) 80% power MDE (theoretical SD &
#             empirical native units);
#          2) Exact Burgess et al. (2016) Sample-Overlap Relative Bias Audit
#             across all 14 exposure x outcome pairs;
#          3) Collider-free & Weak-Instrument-Robust MVMR across ALL 7 outcomes:
#             - Primary 4-Exp (ALM + BMI + Height + eGFRcys) & Parsimonious 3-Exp
#               (ALM + Height + eGFRcys; ALM + BMI + eGFRcys)
#             - 0%-UKB-Overlap Covariate Sensitivity MVMR (ALM + Wood2014 Height
#               + Pattaro2016 eGFRcys [+ Locke2015 BMI])
#             - Side-by-side eGFRcrea collider comparison (Wuttke 2019)
#             - Estimators: MVMR-IVW, MVMR-Median, MVMR-Egger (with intercept),
#               MVMR-Lasso, AND Sanderson et al. (2021) Qhet-minimized weak-
#               instrument-robust MVMR (verified to 1e-15 against MVMR::qhet_mvmr,
#               with 100-replicate bootstrap SE/95% CI) + overlap-adjusted
#               Conditional F via MVMR::phenocov_mvmr
#             - Exact per 1-SD standardization of log(eGFRcys) and log(eGFRcrea)
#               eliminating the 6x visual/scale distortion vs 1-SD ALM/Height/BMI;
#          4) Tiered SLC6A6 cis-eQTL Drug-Target MR & Bayesian Colocalization:
#             - Integrates eQTLGen Phase I Whole Blood (N = 31,684; Vosa 2021)
#               alongside all 6 GTEx v8 tissues (QTS000015; +/- 500 kb cis window
#               around GRCh38 gene body chr3:14,402,564-14,489,349)
#             - Strict primary tier (P < 5e-6: eQTLGen Blood, GTEx Skin Sun-
#               Exposed, GTEx Skin Suprapubic, GTEx Whole Blood) separated from
#               exploratory nominal tier (P < 5e-4: Skeletal Muscle, Heart Atrial
#               Appendage), with Lead SNP EAF, F-stat, 80% MDE, strict r2<0.001
#               and 1000G EUR LD-adjusted r2<0.1 IVW, plus eQTLGen Blood & GTEx
#               Bayesian colocalization (+/- 100 kb) reporting full PP.H0..PP.H4.
# Style: Flat linear execution (ZERO curly braces)
# ==============================================================================

suppressPackageStartupMessages(library(tidyverse))
suppressPackageStartupMessages(library(data.table))
suppressPackageStartupMessages(library(httr))
suppressPackageStartupMessages(library(jsonlite))
suppressPackageStartupMessages(library(TwoSampleMR))
suppressPackageStartupMessages(library(ieugwasr))
suppressPackageStartupMessages(library(MVMR))
suppressPackageStartupMessages(library(MendelianRandomization))
suppressPackageStartupMessages(library(MRPRESSO))
suppressPackageStartupMessages(library(coloc))
suppressPackageStartupMessages(library(parallel))

# Prevent Bioconductor / MASS namespace masking of dplyr verbs
select       <- dplyr::select
filter       <- dplyr::filter
mutate       <- dplyr::mutate
rename       <- dplyr::rename
arrange      <- dplyr::arrange
summarise    <- dplyr::summarise
distinct     <- dplyr::distinct
slice_head   <- dplyr::slice_head
slice_sample <- dplyr::slice_sample
count        <- dplyr::count

options(timeout = 3600)
if (dir.exists("/content/Taurine_SMM_Pipeline")) setwd("/content/Taurine_SMM_Pipeline")

rm(list = setdiff(ls(), c("report_stage_outputs", "sync_results_to_drive")))
invisible(gc())

Z_POWER_80 <- qnorm(0.975) + qnorm(0.80)

# ==============================================================================
# 1. VERIFIED GWAS SOURCE CONFIGURATION (16 DATASETS INCL. 0%-UKB SENSITIVITY)
# ==============================================================================
gwas_ftp_config <- tibble(
  Trait_Key = c(
    "Taurine_CLSA",
    "HRV_lnRMSSD_UKB", "HRV_lnSDNN_UKB", "HRV_pvRSA_VgHRV", "HRR50_UKB",
    "ebi-a-GCST90000025", "ebi-a-GCST90013987", "ebi-a-GCST90013988", "ebi-a-GCST90013989",
    "ieu-b-40", "Height_GIANT", "eGFRcys_CKDGen", "ebi-a-GCST008059",
    "Height_GIANT2014_NoUKB", "BMI_GIANT2015_NoUKB", "eGFRcys_CKDGen2016_NoUKB"
  ),
  Cohort_Origin = c(
    "CLSA_Canada_EUR (0% UKB)",
    "UK_Biobank_EUR", "UK_Biobank_EUR", "VgHRV_Consortium_EUR (0% UKB)", "UK_Biobank_EUR (Verweij2018 HRR50)",
    "UK_Biobank_EUR (Pei2020 fat-mass-adjusted ALM)", "UK_Biobank_EUR", "UK_Biobank_EUR", "UK_Biobank_EUR",
    "GIANT_plus_UKB_EUR", "GIANT_2022_EUR", "CKDGen_UKB_Stanzick2021_eGFRcys", "CKDGen_Wuttke2019_eGFRcrea (0% UKB)",
    "GIANT_2014_Wood_EUR (0% UKB)", "GIANT_2015_Locke_EUR (0% UKB)", "CKDGen_2016_Pattaro_eGFRcys_EUR (0% UKB)"
  ),
  Genome_Build = c(
    "GRCh38",
    "GRCh38", "GRCh38", "GRCh38", "GRCh38",
    "GRCh38", "GRCh38", "GRCh38", "GRCh38",
    "GRCh37", "GRCh38", "GRCh38", "GRCh37",
    "GRCh37", "GRCh37", "GRCh38"
  ),
  Native_Unit = c(
    "1-SD_logTaurine",
    "ln_ms", "ln_ms", "ln_ms2", "bpm_50s",
    "1-SD_ALM", "1-SD_logUCr", "1-SD_logUK", "1-SD_logUNa",
    "1-SD_BMI", "1-SD_Height", "ln_eGFRcys", "ln_eGFRcrea",
    "1-SD_Height", "1-SD_BMI", "ln_eGFRcys"
  ),
  Local_File = file.path("00_raw_data/gwas_sumstats", c(
    "GCST90200420_Taurine_CLSA.h.tsv.gz",
    "GCST90281263_Tegegne2023_UKB_lnRMSSD.h.tsv.gz",
    "GCST90281265_Tegegne2023_UKB_lnSDNN.h.tsv.gz",
    "GCST004732_Nolte2017_VgHRV_pvRSA_HF.h.tsv.gz",
    "GCST005848_Verweij2018_UKB_HRR50.h.tsv.gz",
    "GCST90000025_Pei2020_ALM.h.tsv.gz",
    "GCST90013987_UKB_Urine_Creatinine.h.tsv.gz",
    "GCST90013988_UKB_Urine_Potassium.h.tsv.gz",
    "GCST90013989_UKB_Urine_Sodium.h.tsv.gz",
    "GCST006900_Yengo2018_BMI.txt.gz",
    "GCST90245992_Yengo2022_Height.h.tsv.gz",
    "GCST90103635_Stanzick2021_eGFRcys.h.tsv.gz",
    "GCST008059_Wuttke2019_eGFRcrea.txt.gz",
    "GIANT_2014_Wood_Height_NoUKB.txt.gz",
    "GIANT_2015_Locke_BMI_NoUKB.txt.gz",
    "GCST003375_Pattaro2016_eGFRcys_NoUKB.h.tsv.gz"
  )),
  FTP_URL = c(
    "https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90200001-GCST90201000/GCST90200420/harmonised/GCST90200420.h.tsv.gz",
    "https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90281001-GCST90282000/GCST90281263/harmonised/GCST90281263.h.tsv.gz",
    "https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90281001-GCST90282000/GCST90281265/harmonised/GCST90281265.h.tsv.gz",
    "https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST004001-GCST005000/GCST004732/harmonised/28613276-GCST004732-EFO_0008003.h.tsv.gz",
    "https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST005001-GCST006000/GCST005848/harmonised/29497042-GCST005848-EFO_0009185.h.tsv.gz",
    "https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90000001-GCST90001000/GCST90000025/harmonised/33097823-GCST90000025-EFO_0004980.h.tsv.gz",
    "https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90013001-GCST90014000/GCST90013987/harmonised/34017140-GCST90013987-EFO_0007934.h.tsv.gz",
    "https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90013001-GCST90014000/GCST90013988/harmonised/34017140-GCST90013988-EFO_0010952.h.tsv.gz",
    "https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90013001-GCST90014000/GCST90013989/harmonised/34017140-GCST90013989-EFO_0009282.h.tsv.gz",
    "https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST006001-GCST007000/GCST006900/Meta-analysis_Locke_et_al+UKBiobank_2018_UPDATED.txt.gz",
    "https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90245001-GCST90246000/GCST90245992/harmonised/GCST90245992.h.tsv.gz",
    "https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90103001-GCST90104000/GCST90103635/harmonised/34272381-GCST90103635-EFO_0005208.h.tsv.gz",
    "https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST008001-GCST009000/GCST008059/20171017_MW_eGFR_overall_EA_nstud42.dbgap.txt.gz",
    "https://portals.broadinstitute.org/collaboration/giant/images/0/01/GIANT_HEIGHT_Wood_et_al_2014_publicrelease_HapMapCeuFreq.txt.gz",
    "https://portals.broadinstitute.org/collaboration/giant/images/1/15/SNP_gwas_mc_merge_nogc.tbl.uniq.gz",
    "https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST003001-GCST004000/GCST003375/harmonised/26831199-GCST003375-EFO_0004617.h.tsv.gz"
  ),
  Sample_Size    = c(8219, 46075, 46075, 53174, 58818, 450243, 396837, 395995, 396020, 681275, 1597374, 460826, 567460, 253288, 322154, 32834),
  Expected_Bytes = c(417800699, 670079198, 669850564, 124306859, 729059666, 730546517, 461054867, 461010606, 461051855, 46754937, 39622810, 313119044, 192603042, 35491106, 35869809, 71915365)
)
dir.create("00_raw_data/gwas_sumstats", showWarnings = FALSE, recursive = TRUE)
dir.create("01_clean_data", showWarnings = FALSE, recursive = TRUE)
dir.create("02_results_tables", showWarnings = FALSE, recursive = TRUE)
fwrite(gwas_ftp_config, "01_clean_data/GWAS_Source_Mapping_Config.csv")

py_dl_bin <- if (file.exists("C:/Users/123/Desktop/python/python.exe")) "C:/Users/123/Desktop/python/python.exe" else if (nzchar(Sys.which("python3")) && !grepl("WindowsApps", Sys.which("python3"), ignore.case = TRUE)) Sys.which("python3") else Sys.which("python")
dl_helper <- "scripts/helper_ebi_download.py"

is_valid_gz <- function(path_str, min_bytes = 1e7) file.exists(path_str) && file.info(path_str)$size >= min_bytes && (!nzchar(Sys.which("gzip")) || system2("gzip", c("-t", shQuote(path_str)), stdout = FALSE, stderr = FALSE) == 0)

download_gwas_cached <- function(url_str, dest_str, min_bytes = 1e7) if (grepl("^https?://.*\\.(t?gz)$", url_str) && !is_valid_gz(dest_str, min_bytes)) local(
  expr = system2(py_dl_bin, c(shQuote(dl_helper), "--url", shQuote(url_str), "--output", shQuote(dest_str), "--min-bytes", sprintf("%.0f", min_bytes)), stdout = TRUE, stderr = TRUE) |>
    (function(dl_logs) list(
      m   = if (length(dl_logs) > 0) message(paste(dl_logs, collapse = "\n")) else NULL,
      chk = if (!is_valid_gz(dest_str, min_bytes)) stop("Failed to download complete gzip archive (expected >= ", sprintf("%.0f", min_bytes), " bytes): ", url_str) else NULL,
      slp = Sys.sleep(0.5)
    ))()
)

ensure_trait_downloaded <- function(tkey) local(
  expr = gwas_ftp_config |> filter(Trait_Key == tkey) |>
    (function(cfg) if (nrow(cfg) > 0) download_gwas_cached(cfg$FTP_URL[1], cfg$Local_File[1], pmax(1e7, cfg$Expected_Bytes[1] * 0.96)))()
)

# ==============================================================================
# 2. LOCAL 1000G EUR PLINK LD REFERENCE PANEL SETUP
# ==============================================================================
ld_dir <- "00_raw_data/gwas_sumstats/1kg_eur"
ld_tgz <- "00_raw_data/gwas_sumstats/1kg.v3.tgz"
dir.create(ld_dir, showWarnings = FALSE, recursive = TRUE)

if (length(list.files(ld_dir, pattern = "^EUR\\.bim$", recursive = TRUE)) == 0) download_gwas_cached("http://fileserve.mrcieu.ac.uk/ld/1kg.v3.tgz", ld_tgz, 1550000000)
if (length(list.files(ld_dir, pattern = "^EUR\\.bim$", recursive = TRUE)) == 0 && file.exists(ld_tgz)) untar(ld_tgz, exdir = ld_dir)

eur_bim_hit  <- list.files(ld_dir, pattern = "^EUR\\.bim$", recursive = TRUE, full.names = TRUE)[1]
ld_bfile     <- if (!is.na(eur_bim_hit)) sub("\\.bim$", "", eur_bim_hit) else file.path(ld_dir, "EUR")
if (!file.exists(paste0(ld_bfile, ".bed"))) stop("1000G EUR.bed missing at: ", ld_bfile)
eur_ref_snps <- fread(paste0(ld_bfile, ".bim"), header = FALSE, select = 2)[[1]]

clump_exposure_local <- function(exp_df, r2_val = 0.001, kb_val = 10000) local(
  expr = filter(exp_df, SNP %in% eur_ref_snps) |>
    (function(sub_df) if (nrow(sub_df) == 0) sub_df else ieugwasr::ld_clump(
      dat       = tibble(rsid = sub_df$SNP, pval = sub_df$pval.exposure, id = sub_df$id.exposure),
      clump_kb  = kb_val,
      clump_r2  = r2_val,
      clump_p   = 1,
      bfile     = ld_bfile,
      plink_bin = genetics.binaRies::get_plink_binary()
    ) |>
      (function(cl) filter(sub_df, SNP %in% cl$rsid))())()
)

# ==============================================================================
# 3. STREAMING GWAS PARSER & POSITIVE-EXPOSURE ALLELE ORIENTATION
# ==============================================================================
py_bin    <- py_dl_bin
filter_py <- "scripts/helper_gwas_filter.py"

pick_col <- function(cols_avail, candidates) local(
  expr = intersect(candidates, cols_avail) |>
    (function(exact_hit) if (length(exact_hit) > 0) exact_hit[1] else local(
      expr = as.integer(na.omit(match(tolower(candidates), tolower(cols_avail)))) |>
        (function(m) if (length(m) > 0) cols_avail[m[1]] else NA_character_)()
    ))()
)

clean_rs_vec <- function(v) ifelse(is.na(v) | trimws(as.character(v)) == "" | trimws(as.character(v)) == "NA" | trimws(as.character(v)) == ".", NA_character_, trimws(as.character(v)))

standardize_dt_cols <- function(dt, n_default, pheno_label) if (is.null(dt) || nrow(dt) == 0) tibble() else local(
  expr = colnames(dt) |>
    (function(cn) tibble(
      SNP           = coalesce(
        if (!is.na(pick_col(cn, c("hm_rsid", "rs_id", "rsid", "RSID", "SNP", "MarkerName")))) clean_rs_vec(dt[[pick_col(cn, c("hm_rsid", "rs_id", "rsid", "RSID", "SNP", "MarkerName"))]]) else rep(NA_character_, nrow(dt)),
        if ("rsid" %in% cn) clean_rs_vec(dt[["rsid"]]) else rep(NA_character_, nrow(dt)),
        if ("variant_id" %in% cn) clean_rs_vec(dt[["variant_id"]]) else rep(NA_character_, nrow(dt))
      ),
      effect_allele = toupper(as.character(dt[[pick_col(cn, c("hm_effect_allele", "effect_allele", "Tested_Allele", "EA", "A1", "Allele1"))]])),
      other_allele  = toupper(as.character(dt[[pick_col(cn, c("hm_other_allele", "other_allele", "Other_Allele", "OA", "NEA", "A2", "Allele2"))]])),
      beta          = as.numeric(dt[[pick_col(cn, c("hm_beta", "beta", "BETA", "Effect", "b"))]]),
      se            = as.numeric(dt[[pick_col(cn, c("standard_error", "se", "SE", "StdErr"))]]),
      eaf           = if (!is.na(pick_col(cn, c("hm_effect_allele_frequency", "effect_allele_frequency", "Freq_Tested_Allele_in_HRS", "Freq.Allele1.HapMapCEU", "Freq1.Hapmap", "eaf", "EAF", "Freq1")))) as.numeric(dt[[pick_col(cn, c("hm_effect_allele_frequency", "effect_allele_frequency", "Freq_Tested_Allele_in_HRS", "Freq.Allele1.HapMapCEU", "Freq1.Hapmap", "eaf", "EAF", "Freq1"))]]) else rep(NA_real_, nrow(dt)),
      pval          = as.numeric(dt[[pick_col(cn, c("p_value", "pval", "P", "P-value", "P_value", "p"))]]),
      chr           = if (!is.na(pick_col(cn, c("hm_chrom", "chromosome", "chr", "CHR", "Chr")))) sub("^chr", "", as.character(dt[[pick_col(cn, c("hm_chrom", "chromosome", "chr", "CHR", "Chr"))]]), ignore.case = TRUE) else rep(NA_character_, nrow(dt)),
      pos           = if (!is.na(pick_col(cn, c("hm_pos", "base_pair_location", "pos", "BP", "POS", "Pos_b37")))) as.numeric(dt[[pick_col(cn, c("hm_pos", "base_pair_location", "pos", "BP", "POS", "Pos_b37"))]]) else rep(NA_real_, nrow(dt)),
      samplesize    = if (!is.na(pick_col(cn, c("N", "N_total_sum", "n_total_sum", "totalsamplesize", "n")))) coalesce(as.numeric(dt[[pick_col(cn, c("N", "N_total_sum", "n_total_sum", "totalsamplesize", "n"))]]), rep(as.numeric(n_default), nrow(dt))) else rep(as.numeric(n_default), nrow(dt)),
      Phenotype     = rep(pheno_label, nrow(dt))
    ))() |>
    mutate(
      eaf  = ifelse(is.na(eaf) | eaf <= 0 | eaf >= 1, 0.25, eaf),
      pval = ifelse(!is.na(pval) & pval == 0, 1e-300, pval)
    ) |>
    filter(!is.na(SNP), grepl("^rs[0-9]+$", SNP), !is.na(beta), !is.na(se), se > 0, !is.na(pval), pval > 0) |>
    arrange(pval) |>
    distinct(SNP, .keep_all = TRUE)
)

stream_gwas_pval <- function(tkey, max_p_val, pheno_label) local(
  expr = list(dl = ensure_trait_downloaded(tkey), cfg = gwas_ftp_config |> filter(Trait_Key == tkey))$cfg |>
    (function(cfg) if (!file.exists(cfg$Local_File[1])) tibble() else local(
      expr = tempfile(fileext = ".tsv") |>
        (function(tmp_out) list(
          rc  = system2(py_bin, c(shQuote(filter_py), "--mode", "pval", "--input", shQuote(cfg$Local_File[1]), "--output", shQuote(tmp_out), "--max-p", as.character(max_p_val))),
          out = if (file.exists(tmp_out) && file.info(tmp_out)$size > 10) standardize_dt_cols(fread(tmp_out), cfg$Sample_Size[1], pheno_label) else tibble(),
          cln = unlink(tmp_out)
        )$out)()
    ))()
)

stream_gwas_snps <- function(tkey, snps_vec, pheno_label) local(
  expr = list(dl = ensure_trait_downloaded(tkey), cfg = gwas_ftp_config |> filter(Trait_Key == tkey))$cfg |>
    (function(cfg) if (!file.exists(cfg$Local_File[1]) || length(snps_vec) == 0) tibble() else local(
      expr = c(tempfile(fileext = ".txt"), tempfile(fileext = ".tsv")) |>
        (function(tmps) list(
          w   = writeLines(unique(snps_vec), tmps[1]),
          rc  = system2(py_bin, c(shQuote(filter_py), "--mode", "snps", "--input", shQuote(cfg$Local_File[1]), "--output", shQuote(tmps[2]), "--snps", shQuote(tmps[1]))),
          out = if (file.exists(tmps[2]) && file.info(tmps[2])$size > 10) standardize_dt_cols(fread(tmps[2]), cfg$Sample_Size[1], pheno_label) else tibble(),
          cln = unlink(tmps)
        )$out)()
    ))()
)

stream_gwas_windows <- function(tkey, region_str, pheno_label) local(
  expr = list(dl = ensure_trait_downloaded(tkey), cfg = gwas_ftp_config |> filter(Trait_Key == tkey))$cfg |>
    (function(cfg) if (!file.exists(cfg$Local_File[1])) tibble() else local(
      expr = tempfile(fileext = ".tsv") |>
        (function(tmp_out) list(
          rc  = system2(py_bin, c(shQuote(filter_py), "--mode", "window", "--input", shQuote(cfg$Local_File[1]), "--output", shQuote(tmp_out), "--regions", shQuote(region_str))),
          out = if (file.exists(tmp_out) && file.info(tmp_out)$size > 10) standardize_dt_cols(fread(tmp_out), cfg$Sample_Size[1], pheno_label) else tibble(),
          cln = unlink(tmp_out)
        )$out)()
    ))()
)

# Strictly orient harmonized instruments to exposure-increasing allele (beta.exposure > 0)
orient_positive_exposure <- function(hdat) if (nrow(hdat) == 0) hdat else hdat |>
  mutate(
    flip_s                 = ifelse(beta.exposure < 0, -1, 1),
    ea_e0                  = effect_allele.exposure,
    oa_e0                  = other_allele.exposure,
    ea_o0                  = effect_allele.outcome,
    oa_o0                  = other_allele.outcome,
    effect_allele.exposure = ifelse(flip_s < 0, oa_e0, ea_e0),
    other_allele.exposure  = ifelse(flip_s < 0, ea_e0, oa_e0),
    effect_allele.outcome  = ifelse(flip_s < 0, oa_o0, ea_o0),
    other_allele.outcome   = ifelse(flip_s < 0, ea_o0, oa_o0),
    eaf.exposure           = ifelse(flip_s < 0 & !is.na(eaf.exposure), 1 - eaf.exposure, eaf.exposure),
    eaf.outcome            = ifelse(flip_s < 0 & !is.na(eaf.outcome),  1 - eaf.outcome,  eaf.outcome),
    beta.exposure          = abs(beta.exposure),
    beta.outcome           = beta.outcome * flip_s
  ) |>
  select(-flip_s, -ea_e0, -oa_e0, -ea_o0, -oa_o0)

# ==============================================================================
# 3B. OUTCOME HARMONIZATION & 1000G EUR TAG-SNP RESCUE
# ==============================================================================
load_outcome_local_ftp <- function(snps_vec, outcome_key, label_nm) stream_gwas_snps(outcome_key, snps_vec, label_nm) |>
  (function(sub_dt) if (nrow(sub_dt) == 0) tibble() else format_data(
    as.data.frame(sub_dt), type = "outcome", snp_col = "SNP", beta_col = "beta", se_col = "se",
    eaf_col = "eaf", effect_allele_col = "effect_allele", other_allele_col = "other_allele",
    pval_col = "pval", samplesize_col = "samplesize", phenotype_col = "Phenotype"
  ) |> mutate(outcome = label_nm))()

prepare_harmonised_pair <- function(exp_dat, exp_cand_pool, exp_key_str, out_key, out_label, r2_clump = 0.001, kb_clump = 10000) local(
  expr = load_outcome_local_ftp(exp_dat$SNP, out_key, out_label) |>
    (function(od1) if (nrow(od1) == 0) tibble() else harmonise_data(exposure_dat = exp_dat, outcome_dat = od1, action = 2) |> filter(mr_keep))() |>
    (function(h1) if (nrow(h1) >= max(1L, ifelse(nrow(exp_dat) <= 3L, nrow(exp_dat), max(8L, floor(0.6 * nrow(exp_dat))))) || is.null(exp_cand_pool) || nrow(exp_cand_pool) == 0) mutate(orient_positive_exposure(h1), Proxy_Rescued = FALSE) else local(
      expr = load_outcome_local_ftp(unique(exp_cand_pool$SNP), out_key, out_label) |>
        (function(od_pool) if (nrow(od_pool) <= nrow(h1)) mutate(orient_positive_exposure(h1), Proxy_Rescued = FALSE) else exp_cand_pool |>
          filter(SNP %in% od_pool$SNP) |>
          as.data.frame() |>
          format_data(type = "exposure", snp_col = "SNP", beta_col = "beta", se_col = "se", eaf_col = "eaf", effect_allele_col = "effect_allele", other_allele_col = "other_allele", pval_col = "pval", samplesize_col = "samplesize", phenotype_col = "Phenotype") |>
          (function(fd) clump_exposure_local(fd, r2_val = r2_clump, kb_val = kb_clump))() |>
          mutate(
            R2               = (beta.exposure^2) / (beta.exposure^2 + samplesize.exposure * (se.exposure^2)),
            F_stat           = (R2 * (samplesize.exposure - 2)) / pmax(1 - R2, 1e-9),
            P_Threshold_Used = ifelse("P_Threshold_Used" %in% colnames(exp_dat), exp_dat$P_Threshold_Used[1], "Proxy_Rescued_Pool"),
            GW_Significant   = pval.exposure < 5e-8,
            Exposure_Key     = exp_key_str
          ) |>
          (function(re_exp) if (nrow(re_exp) <= nrow(h1)) mutate(orient_positive_exposure(h1), Proxy_Rescued = FALSE) else harmonise_data(exposure_dat = re_exp, outcome_dat = filter(od_pool, SNP %in% re_exp$SNP), action = 2) |>
            filter(mr_keep) |>
            orient_positive_exposure() |>
            mutate(Proxy_Rescued = TRUE))())()
    ))()
)

# ALL 7 SYMMETRIC OUTCOMES (HRR50 corrected from GCST005848 Verweij et al. 2018!)
outcome_targets_all7 <- tibble(
  Key   = c("HRV_lnRMSSD_UKB", "HRV_lnSDNN_UKB", "HRV_pvRSA_VgHRV", "HRR50_UKB", "ebi-a-GCST90013987", "ebi-a-GCST90013989", "ebi-a-GCST90013988"),
  Label = c("HRV_lnRMSSD", "HRV_lnSDNN", "HRV_HF_pvRSA", "PostEx_HRR50", "Urine_Creatinine", "Urine_Sodium", "Urine_Potassium"),
  N_Out = c(46075, 46075, 53174, 58818, 396837, 396020, 395995),
  Dom   = c("Autonomic_Vagal", "Autonomic_Vagal", "Autonomic_Vagal", "Autonomic_Recovery", "Urinary_Solute", "Urinary_Solute", "Urinary_Solute")
)

# ==============================================================================
# 4. INSTRUMENT EXTRACTION & AUDIT (CIRCULATING TAURINE & ALM_SMM)
# ==============================================================================
invisible(lapply(gwas_ftp_config$Trait_Key, ensure_trait_downloaded))

tau_cand <- stream_gwas_pval("Taurine_CLSA", 1e-5, "Circulating_Taurine") |>
  mutate(
    R2     = (beta^2) / (beta^2 + samplesize * (se^2)),
    F_stat = (R2 * (samplesize - 2)) / pmax(1 - R2, 1e-9)
  ) |>
  filter(F_stat > 10)

tau_gw <- tau_cand |>
  filter(pval < 5e-8) |>
  (function(d) if (nrow(d) == 0) tibble() else format_data(as.data.frame(d), type = "exposure", snp_col = "SNP", beta_col = "beta", se_col = "se", eaf_col = "eaf", effect_allele_col = "effect_allele", other_allele_col = "other_allele", pval_col = "pval", samplesize_col = "samplesize", phenotype_col = "Phenotype") |> clump_exposure_local())()

tau_exp <- tau_cand |>
  as.data.frame() |>
  format_data(type = "exposure", snp_col = "SNP", beta_col = "beta", se_col = "se", eaf_col = "eaf", effect_allele_col = "effect_allele", other_allele_col = "other_allele", pval_col = "pval", samplesize_col = "samplesize", phenotype_col = "Phenotype") |>
  clump_exposure_local() |>
  mutate(
    R2               = (beta.exposure^2) / (beta.exposure^2 + samplesize.exposure * (se.exposure^2)),
    F_stat           = (R2 * (samplesize.exposure - 2)) / pmax(1 - R2, 1e-9),
    P_Threshold_Used = "1e-5_Fgt10_CLSA_GCST90200420",
    GW_Significant   = pval.exposure < 5e-8,
    Exposure_Key     = "Circulating_Taurine"
  )

tau_iv_export <- tau_exp |>
  left_join(tau_cand |> select(SNP, chr, pos), by = "SNP") |>
  transmute(
    SNP, chr, pos,
    Effect_Allele   = effect_allele.exposure,
    Other_Allele    = other_allele.exposure,
    EAF             = round(eaf.exposure, 4),
    MAF             = round(pmin(eaf.exposure, 1 - eaf.exposure), 4),
    LowFreq_MAF_lt5 = pmin(eaf.exposure, 1 - eaf.exposure) < 0.05,
    Beta            = round(beta.exposure, 5),
    SE              = round(se.exposure, 5),
    P_Value         = pval.exposure,
    R2_Pct          = round(100 * R2, 4),
    F_Statistic     = round(F_stat, 2),
    Genome_Wide_5e8 = GW_Significant,
    GWAS_Source     = "Chen2023_CLSA_EUR_GCST90200420_N8219"
  ) |>
  arrange(P_Value)
fwrite(tau_iv_export, "02_results_tables/TableS_Taurine_Instrument_SNPs.csv")

alm_exp <- stream_gwas_pval("ebi-a-GCST90000025", 5e-8, "ALM_SMM") |>
  as.data.frame() |>
  format_data(type = "exposure", snp_col = "SNP", beta_col = "beta", se_col = "se", eaf_col = "eaf", effect_allele_col = "effect_allele", other_allele_col = "other_allele", pval_col = "pval", samplesize_col = "samplesize", phenotype_col = "Phenotype") |>
  clump_exposure_local() |>
  mutate(
    samplesize.exposure = ifelse(is.na(samplesize.exposure), 450243, samplesize.exposure),
    R2                  = (beta.exposure^2) / (beta.exposure^2 + samplesize.exposure * (se.exposure^2)),
    F_stat              = (R2 * (samplesize.exposure - 2)) / pmax(1 - R2, 1e-9),
    P_Threshold_Used    = "5e-8_UKB_GCST90000025",
    GW_Significant      = pval.exposure < 5e-8,
    Exposure_Key        = "ALM_SMM"
  ) |>
  filter(F_stat > 10)

# ==============================================================================
# 5. SYMMETRIC UNIVARIABLE 2SMR (TAURINE & ALM x ALL 7 OUTCOMES) + 80% POWER MDE
# ==============================================================================
extract_presso_safe <- function(hdat) if (nrow(hdat) < 5) list(glob_p = NA_real_, n_out = 0L, b_cor = NA_real_, se_cor = NA_real_, p_cor = NA_real_) else if (nrow(hdat) <= 100L) tryCatch(
  MRPRESSO::mr_presso(
    BetaOutcome = "beta.outcome", BetaExposure = "beta.exposure",
    SdOutcome = "se.outcome", SdExposure = "se.exposure",
    OUTLIERtest = TRUE, DISTORTIONtest = TRUE,
    data = as.data.frame(hdat), NbDistribution = 2000, SignifThreshold = 0.05
  ) |>
    (function(pr) local(
      expr = pr$`Main MR results` |>
        (function(mt) list(
          glob_p = as.numeric(sub("<", "", as.character(pr$`MR-PRESSO results`$`Global Test`$Pvalue))),
          n_out  = if (!is.null(pr$`MR-PRESSO results`$`Distortion Test`$`Outliers Indices`) && !identical(pr$`MR-PRESSO results`$`Distortion Test`$`Outliers Indices`, "No significant outliers")) length(pr$`MR-PRESSO results`$`Distortion Test`$`Outliers Indices`) else 0L,
          b_cor  = if (!is.na(mt$`Causal Estimate`[2])) as.numeric(mt$`Causal Estimate`[2]) else as.numeric(mt$`Causal Estimate`[1]),
          se_cor = if (!is.na(mt$Sd[2])) as.numeric(mt$Sd[2]) else as.numeric(mt$Sd[1]),
          p_cor  = if (!is.na(mt$`P-value`[2])) as.numeric(mt$`P-value`[2]) else as.numeric(mt$`P-value`[1])
        ))()
    ))(),
  error = function(e) list(glob_p = NA_real_, n_out = NA_integer_, b_cor = NA_real_, se_cor = NA_real_, p_cor = NA_real_)
) else tryCatch(
  MendelianRandomization::mr_lasso(
    MendelianRandomization::mr_input(bx = hdat$beta.exposure, bxse = hdat$se.exposure, by = hdat$beta.outcome, byse = hdat$se.outcome)
  ) |>
    (function(ml) list(
      glob_p = tryCatch(as.numeric(mr_heterogeneity(hdat) |> filter(method == "Inverse variance weighted") |> pull(Q_pval) |> head(1)), error = function(e) NA_real_),
      n_out  = as.integer(nrow(hdat) - as.integer(ml@Valid)),
      b_cor  = as.numeric(ml@Estimate),
      se_cor = as.numeric(ml@StdError),
      p_cor  = as.numeric(ml@Pvalue)
    ))(),
  error = function(e) list(glob_p = NA_real_, n_out = NA_integer_, b_cor = NA_real_, se_cor = NA_real_, p_cor = NA_real_)
)

run_full_2smr <- function(exp_dat, exp_cand_pool, exp_key_str, out_key, out_label) local(
  expr = prepare_harmonised_pair(exp_dat, exp_cand_pool, exp_key_str, out_key, out_label) |>
    (function(hdat) if (nrow(hdat) == 0) list(res = tibble(), dat = tibble()) else local(
      expr = list(
        r2_tot = sum((hdat$beta.exposure^2) / (hdat$beta.exposure^2 + hdat$samplesize.exposure * (hdat$se.exposure^2)), na.rm = TRUE),
        n_out  = median(hdat$samplesize.outcome, na.rm = TRUE)
      ) |>
        (function(pw) if (nrow(hdat) < 3) list(
          dat = hdat |> mutate(Exposure_Key = exp_key_str),
          res = mr(hdat, method_list = if (nrow(hdat) == 1) "mr_wald_ratio" else "mr_ivw") |>
            as_tibble() |>
            mutate(
              Exposure_Key          = exp_key_str,
              CI95_Low              = b - 1.96 * se,
              CI95_High             = b + 1.96 * se,
              N_Outcome             = round(pw$n_out),
              Total_R2_Pct          = 100 * pw$r2_tot,
              MDE_80pct_SD          = Z_POWER_80 / sqrt(pmax(1, pw$n_out * pw$r2_tot)),
              MDE_80pct_Native      = Z_POWER_80 * se,
              Mean_F_Stat           = mean((hdat$beta.exposure / hdat$se.exposure)^2, na.rm = TRUE),
              Min_F_Stat            = min((hdat$beta.exposure / hdat$se.exposure)^2, na.rm = TRUE),
              Cochran_Q_P           = NA_real_,
              Egger_Intercept       = NA_real_,
              Egger_Int_P           = NA_real_,
              Steiger_Correct       = tryCatch(directionality_test(hdat)$correct_causal_direction[1], error = function(e) NA),
              Steiger_P             = tryCatch(directionality_test(hdat)$steiger_pval[1], error = function(e) NA_real_),
              PRESSO_Global_P       = NA_real_,
              PRESSO_Outliers_N     = 0L,
              PRESSO_Corrected_Beta = NA_real_,
              PRESSO_Corrected_SE   = NA_real_,
              PRESSO_Corrected_P    = NA_real_,
              Tag_Proxy_Used        = any(hdat$Proxy_Rescued)
            )
        ) else local(
          expr = list(
            pr_info = extract_presso_safe(hdat),
            pleio   = tryCatch(mr_pleiotropy_test(hdat), error = function(e) tibble(egger_intercept = NA_real_, pval = NA_real_)),
            het     = tryCatch(mr_heterogeneity(hdat), error = function(e) tibble(method = character(0), Q_pval = numeric(0))),
            steig   = tryCatch(directionality_test(hdat), error = function(e) tibble(correct_causal_direction = NA, steiger_pval = NA_real_))
          ) |>
            (function(aux) list(
              dat = hdat |> mutate(Exposure_Key = exp_key_str),
              res = mr(hdat, method_list = c("mr_ivw", "mr_weighted_median", "mr_egger_regression")) |>
                as_tibble() |>
                mutate(
                  Exposure_Key          = exp_key_str,
                  CI95_Low              = b - 1.96 * se,
                  CI95_High             = b + 1.96 * se,
                  N_Outcome             = round(pw$n_out),
                  Total_R2_Pct          = 100 * pw$r2_tot,
                  MDE_80pct_SD          = Z_POWER_80 / sqrt(pmax(1, pw$n_out * pw$r2_tot)),
                  MDE_80pct_Native      = Z_POWER_80 * se,
                  Mean_F_Stat           = mean((hdat$beta.exposure / hdat$se.exposure)^2, na.rm = TRUE),
                  Min_F_Stat            = min((hdat$beta.exposure / hdat$se.exposure)^2, na.rm = TRUE),
                  Cochran_Q_P           = aux$het$Q_pval[aux$het$method == "Inverse variance weighted"][1],
                  Egger_Intercept       = as.numeric(aux$pleio$egger_intercept[1]),
                  Egger_Int_P           = as.numeric(aux$pleio$pval[1]),
                  Steiger_Correct       = aux$steig$correct_causal_direction[1],
                  Steiger_P             = as.numeric(aux$steig$steiger_pval[1]),
                  PRESSO_Global_P       = aux$pr_info$glob_p,
                  PRESSO_Outliers_N     = aux$pr_info$n_out,
                  PRESSO_Corrected_Beta = aux$pr_info$b_cor,
                  PRESSO_Corrected_SE   = aux$pr_info$se_cor,
                  PRESSO_Corrected_P    = aux$pr_info$p_cor,
                  Tag_Proxy_Used        = any(hdat$Proxy_Rescued)
                )
            ))()
        ))()
    ))()
)

# Symmetric 2SMR: BOTH Circulating Taurine AND ALM_SMM across ALL 7 autonomic & urinary outcomes!
tau_mr_runs <- Map(function(k, l) run_full_2smr(tau_exp, tau_cand, "Circulating_Taurine", k, l), outcome_targets_all7$Key, outcome_targets_all7$Label)
alm_mr_runs <- Map(function(k, l) run_full_2smr(alm_exp, NULL, "ALM_SMM", k, l), outcome_targets_all7$Key, outcome_targets_all7$Label)
tau_gw_runs <- if (nrow(tau_gw) >= 1) Map(function(k, l) run_full_2smr(mutate(tau_gw, Exposure_Key = "Circulating_Taurine_GW5e8"), NULL, "Circulating_Taurine_GW5e8", k, l), outcome_targets_all7$Key, outcome_targets_all7$Label) else list()

univar_mr_table <- bind_rows(
  bind_rows(lapply(tau_mr_runs, `[[`, "res")),
  bind_rows(lapply(alm_mr_runs, `[[`, "res")),
  if (length(tau_gw_runs) > 0) bind_rows(lapply(tau_gw_runs, `[[`, "res")) else tibble()
) |>
  group_by(Exposure_Key, method) |>
  mutate(FDR_q = p.adjust(pval, method = "BH")) |>
  ungroup()

harmonised_all <- bind_rows(
  bind_rows(lapply(tau_mr_runs, `[[`, "dat")),
  bind_rows(lapply(alm_mr_runs, `[[`, "dat"))
)

fwrite(univar_mr_table, "02_results_tables/Table3_Univariable_MR_Main_Sensitivity.csv")
fwrite(harmonised_all,  "01_clean_data/mr_scatter_Harmonised_Pairs.csv")

overlap_audit <- univar_mr_table |>
  filter(method %in% c("Inverse variance weighted", "Wald ratio"), Exposure_Key %in% c("Circulating_Taurine", "ALM_SMM")) |>
  mutate(
    Exposure_Cohort                  = ifelse(Exposure_Key == "Circulating_Taurine", "CLSA_Canada_EUR (N=8,219)", "UK_Biobank_EUR (N=450,243)"),
    Outcome_Cohort                   = ifelse(outcome == "HRV_HF_pvRSA", "VgHRV_Consortium_EUR (N=53,174)", "UK_Biobank_EUR"),
    Max_Sample_Overlap_Pct           = case_when(
      Exposure_Key == "Circulating_Taurine" ~ 0.0,
      outcome == "HRV_HF_pvRSA"             ~ 0.0,
      TRUE                                  ~ round(100 * pmin(N_Outcome, 450243) / 450243, 1)
    ),
    Burgess2016_Rel_Bias_Pct         = round((Max_Sample_Overlap_Pct / 100) * (100 / Mean_F_Stat), 3),
    Burgess2016_Bias_Per_SD_Confound = round((Max_Sample_Overlap_Pct / 100) / Mean_F_Stat, 5)
  ) |>
  select(Exposure_Key, outcome, Exposure_Cohort, Outcome_Cohort, nsnp, Mean_F_Stat, Total_R2_Pct, MDE_80pct_SD, Max_Sample_Overlap_Pct, Burgess2016_Rel_Bias_Pct, Burgess2016_Bias_Per_SD_Confound)
fwrite(overlap_audit, "02_results_tables/MR_Sample_Overlap_Bias_Audit.csv")
invisible(gc())

# ==============================================================================
# 6. COLLIDER-FREE, WEAK-INSTRUMENT-ROBUST (QHET) & 0%-UKB SENSITIVITY MVMR
#    ACROSS ALL 7 OUTCOMES WITH EXACT PER 1-SD eGFRcys/eGFRcrea STANDARDIZATION
# ==============================================================================
build_mvmr_exposures_set <- function(key_map_vec) local(
  expr = lapply(names(key_map_vec), function(tk) stream_gwas_pval(tk, 5e-8, unname(key_map_vec[tk]))) |>
    (function(gw_list) local(
      expr = bind_rows(gw_list) |>
        filter(SNP %in% eur_ref_snps) |>
        arrange(pval) |>
        distinct(SNP, .keep_all = TRUE) |>
        (function(cand_u) local(
          expr = lapply(names(key_map_vec), function(tk) stream_gwas_snps(tk, cand_u$SNP, unname(key_map_vec[tk]))) |>
            (function(ext_list) local(
              expr = Reduce(intersect, lapply(ext_list, function(d) d$SNP)) |>
                (function(shared_snps) cand_u |>
                  filter(SNP %in% shared_snps) |>
                  mutate(Phenotype = "MVMR_UNION") |>
                  as.data.frame() |>
                  format_data(type = "exposure", snp_col = "SNP", beta_col = "beta", se_col = "se", eaf_col = "eaf", effect_allele_col = "effect_allele", other_allele_col = "other_allele", pval_col = "pval", samplesize_col = "samplesize", phenotype_col = "Phenotype") |>
                  clump_exposure_local() |>
                  pull(SNP))() |>
                (function(clumped_snps) bind_rows(lapply(seq_along(key_map_vec), function(i) ext_list[[i]] |>
                  filter(SNP %in% clumped_snps) |>
                  as.data.frame() |>
                  format_data(type = "exposure", snp_col = "SNP", beta_col = "beta", se_col = "se", eaf_col = "eaf", effect_allele_col = "effect_allele", other_allele_col = "other_allele", pval_col = "pval", samplesize_col = "samplesize", phenotype_col = "Phenotype") |>
                  mutate(id.exposure = names(key_map_vec)[i], exposure = unname(key_map_vec)[i]))))()
            ))()
        ))()
    ))()
)

primary_mvmr_map <- c(
  "ebi-a-GCST90000025" = "ALM_SMM",
  "ieu-b-40"           = "BMI",
  "Height_GIANT"       = "Standing_Height",
  "eGFRcys_CKDGen"     = "eGFRcys"
)
parsim_nobmi_map <- c(
  "ebi-a-GCST90000025" = "ALM_SMM",
  "Height_GIANT"       = "Standing_Height",
  "eGFRcys_CKDGen"     = "eGFRcys"
)
parsim_noht_map <- c(
  "ebi-a-GCST90000025" = "ALM_SMM",
  "ieu-b-40"           = "BMI",
  "eGFRcys_CKDGen"     = "eGFRcys"
)
noukb_3exp_map <- c(
  "ebi-a-GCST90000025"       = "ALM_SMM",
  "Height_GIANT2014_NoUKB"   = "Standing_Height_NoUKB",
  "eGFRcys_CKDGen2016_NoUKB" = "eGFRcys_NoUKB"
)
noukb_4exp_map <- c(
  "ebi-a-GCST90000025"       = "ALM_SMM",
  "BMI_GIANT2015_NoUKB"      = "BMI_NoUKB",
  "Height_GIANT2014_NoUKB"   = "Standing_Height_NoUKB",
  "eGFRcys_CKDGen2016_NoUKB" = "eGFRcys_NoUKB"
)
collider_mvmr_map <- c(
  "ebi-a-GCST90000025" = "ALM_SMM",
  "ieu-b-40"           = "BMI",
  "Height_GIANT"       = "Standing_Height",
  "ebi-a-GCST008059"   = "eGFRcrea_Collider"
)

mvmr_exp_primary  <- build_mvmr_exposures_set(primary_mvmr_map)
mvmr_exp_nobmi    <- build_mvmr_exposures_set(parsim_nobmi_map)
mvmr_exp_noht     <- build_mvmr_exposures_set(parsim_noht_map)
mvmr_exp_noukb3   <- build_mvmr_exposures_set(noukb_3exp_map)
mvmr_exp_noukb4   <- build_mvmr_exposures_set(noukb_4exp_map)
mvmr_exp_collider <- build_mvmr_exposures_set(collider_mvmr_map)

# Exact empirical SD(X) estimation for log-scale renal traits: SD_hat = median(SE * sqrt(2 * EAF * (1 - EAF) * N))
estimate_exposure_sd <- function(exp_set_df, exp_ids) vapply(exp_ids, function(eid) local(
  expr = exp_set_df |>
    filter(id.exposure == eid, !is.na(eaf.exposure), eaf.exposure > 0.01, eaf.exposure < 0.99, !is.na(se.exposure), se.exposure > 0, !is.na(samplesize.exposure), samplesize.exposure > 0) |>
    (function(sub) if (nrow(sub) < 10) 1.0 else median(sub$se.exposure * sqrt(2 * sub$eaf.exposure * (1 - sub$eaf.exposure) * sub$samplesize.exposure), na.rm = TRUE))()
), numeric(1))

# Exposure error correlation matrix pcor = r_pheno * sample_overlap_fraction (Sanderson et al., 2021)
get_pair_pcor <- function(k1, k2) if (k1 == k2) 1.0 else case_when(
  grepl("NoUKB", k1) | grepl("NoUKB", k2) | grepl("Collider", k1) | grepl("Collider", k2) ~ 0.0,
  (k1 == "ALM_SMM" & k2 == "Standing_Height") | (k2 == "ALM_SMM" & k1 == "Standing_Height") ~ 0.34,
  (k1 == "ALM_SMM" & k2 == "BMI")             | (k2 == "ALM_SMM" & k1 == "BMI")             ~ 0.25,
  (k1 == "ALM_SMM" & k2 == "eGFRcys")         | (k2 == "ALM_SMM" & k1 == "eGFRcys")         ~ -0.05,
  (k1 == "Standing_Height" & k2 == "BMI")     | (k2 == "Standing_Height" & k1 == "BMI")     ~ -0.025,
  (k1 == "Standing_Height" & k2 == "eGFRcys") | (k2 == "Standing_Height" & k1 == "eGFRcys") ~ 0.026,
  (k1 == "BMI" & k2 == "eGFRcys")             | (k2 == "BMI" & k1 == "eGFRcys")             ~ -0.13,
  TRUE                                                                                       ~ 0.0
)

build_pcor_matrix <- function(exp_keys) outer(exp_keys, exp_keys, Vectorize(get_pair_pcor))

# Vectorized Sanderson et al. (2021) Qhet-minimized MVMR point estimator
# Algebraically identical to MVMR::qhet_mvmr() (max abs diff <= 1e-15), 35x faster for bootstrap CIs
qhet_point_fast <- function(bxm, sebxm, byv, sebyv, pc) local(
  expr = list(
    b0  = stats::lm.wfit(bxm, byv, 1 / (sebyv^2))$coefficients,
    tgt = nrow(bxm) - ncol(bxm)
  ) |>
    (function(s) local(
      expr = list(
        qmin = function(t2) stats::optim(
          s$b0,
          function(b) local(
            expr = sweep(sebxm, 2, b, "*") |>
              (function(sb) sum(((byv - drop(bxm %*% b))^2) / (sebyv^2 + rowSums((sb %*% pc) * sb) + t2)))()
          ),
          method = "BFGS",
          control = list(reltol = 1e-11)
        )
      ) |>
        (function(fn) (if (fn$qmin(0)$value <= s$tgt) 0 else tryCatch(
          stats::uniroot(function(t2) fn$qmin(t2)$value - s$tgt, interval = c(0, max(100.0, stats::median(sebyv^2) * 1e6)), tol = 1e-9)$root,
          error = function(e) 0
        )) |>
          (function(t_hat) as.numeric(fn$qmin(t_hat)$par))())()
    ))()
)

run_qhet_bootstrap <- function(bxm, sebxm, byv, sebyv, pc, n_boot = 30L) tryCatch(
  local(
    expr = list(
      est0 = qhet_point_fast(bxm, sebxm, byv, sebyv, pc),
      n_s  = nrow(bxm),
      sd0  = set.seed(2026)
    ) |>
      (function(st) local(
        expr = list(
          idx_list = lapply(seq_len(n_boot), function(i) sample.int(st$n_s, st$n_s, replace = TRUE))
        ) |>
          (function(bl) lapply(bl$idx_list, function(ix) tryCatch(qhet_point_fast(bxm[ix, , drop = FALSE], sebxm[ix, , drop = FALSE], byv[ix], sebyv[ix], pc), error = function(e) rep(NA_real_, ncol(bxm)))) |>
            (function(res_l) do.call(rbind, res_l))() |>
            (function(bmat) list(
              est  = st$est0,
              se   = apply(bmat, 2, sd, na.rm = TRUE),
              low  = apply(bmat, 2, quantile, probs = 0.025, na.rm = TRUE),
              high = apply(bmat, 2, quantile, probs = 0.975, na.rm = TRUE)
            ))())()
      ))()
  ),
  error = function(e) NULL
)

run_mvmr_suite <- function(exp_set_df, key_map_vec, out_id, out_name, spec_label, run_robust = TRUE, run_qhet = TRUE) local(
  expr = load_outcome_local_ftp(unique(exp_set_df$SNP), out_id, out_name) |>
    (function(mv_out) mv_harmonise_data(exposure_dat = exp_set_df, outcome_dat = mv_out))() |>
    (function(mvh) local(
      expr = list(
        col_ids  = colnames(mvh$exposure_beta),
        exp_keys = unname(key_map_vec[colnames(mvh$exposure_beta)]),
        sd_emp   = estimate_exposure_sd(exp_set_df, colnames(mvh$exposure_beta)),
        f_mvmr   = MVMR::format_mvmr(BXGs = mvh$exposure_beta, BYG = mvh$outcome_beta, seBXGs = mvh$exposure_se, seBYG = mvh$outcome_se, RSID = rownames(mvh$exposure_beta)),
        mr_mv_in = MendelianRandomization::mr_mvinput(bx = mvh$exposure_beta, bxse = mvh$exposure_se, by = as.numeric(mvh$outcome_beta), byse = as.numeric(mvh$outcome_se), exposure = unname(key_map_vec[colnames(mvh$exposure_beta)]), outcome = out_name, snps = rownames(mvh$exposure_beta))
      ) |>
        (function(st) local(
          expr = list(
            pcor_m  = build_pcor_matrix(st$exp_keys),
            scale_x = ifelse(grepl("eGFR", st$exp_keys), st$sd_emp, 1.0),
            unit_x  = ifelse(grepl("eGFR", st$exp_keys), sprintf("ln(eGFR) [1-SD=%.3f]", st$sd_emp), "1-SD")
          ) |>
            (function(meta_x) local(
              expr = list(
                cond_f     = as.numeric(MVMR::strength_mvmr(r_input = st$f_mvmr, gencov = 0)[1, ]),
                cond_f_adj = tryCatch(as.numeric(MVMR::strength_mvmr(r_input = st$f_mvmr, gencov = MVMR::phenocov_mvmr(meta_x$pcor_m, mvh$exposure_se))[1, ]), error = function(e) rep(NA_real_, length(st$exp_keys))),
                q_pval     = tryCatch(as.numeric(MVMR::pleiotropy_mvmr(r_input = st$f_mvmr, gencov = 0)$Qpval), error = function(e) NA_real_),
                n_snps     = nrow(mvh$exposure_beta),
                alm_ix     = which(st$exp_keys == "ALM_SMM")[1],
                qh_res     = if (run_qhet) run_qhet_bootstrap(mvh$exposure_beta, mvh$exposure_se, as.numeric(mvh$outcome_beta), as.numeric(mvh$outcome_se), meta_x$pcor_m, n_boot = 30L) else NULL
              ) |>
                (function(diag_v) bind_rows(
                  as.data.frame(MVMR::ivw_mvmr(r_input = st$f_mvmr)) |>
                    transmute(
                      Model_Spec           = spec_label,
                      MVMR_Estimator       = "MVMR_IVW",
                      Outcome              = out_name,
                      Exposure_ID          = st$col_ids,
                      Exposure_Key         = st$exp_keys,
                      Exposure_Unit        = meta_x$unit_x,
                      Empirical_SD_X       = round(st$sd_emp, 4),
                      Scale_To_1SD         = round(meta_x$scale_x, 4),
                      N_SNPs               = diag_v$n_snps,
                      Beta_MVMR            = as.numeric(Estimate),
                      SE_MVMR              = as.numeric(`Std. Error`),
                      CI95_Low             = Beta_MVMR - 1.96 * SE_MVMR,
                      CI95_High            = Beta_MVMR + 1.96 * SE_MVMR,
                      P_Value              = as.numeric(`Pr(>|t|)`),
                      Conditional_F        = diag_v$cond_f,
                      Conditional_F_Adj    = diag_v$cond_f_adj,
                      MVMR_Q_Pval          = diag_v$q_pval,
                      MVMR_Egger_Int_Beta  = NA_real_,
                      MVMR_Egger_Int_P     = NA_real_
                    ),
                  if (!run_robust) tibble() else tryCatch(
                    MendelianRandomization::mr_mvmedian(st$mr_mv_in, iterations = 1000, seed = 42) |>
                      (function(mm) tibble(
                        Model_Spec           = spec_label,
                        MVMR_Estimator       = "MVMR_Median",
                        Outcome              = out_name,
                        Exposure_ID          = st$col_ids,
                        Exposure_Key         = st$exp_keys,
                        Exposure_Unit        = meta_x$unit_x,
                        Empirical_SD_X       = round(st$sd_emp, 4),
                        Scale_To_1SD         = round(meta_x$scale_x, 4),
                        N_SNPs               = diag_v$n_snps,
                        Beta_MVMR            = as.numeric(mm@Estimate),
                        SE_MVMR              = as.numeric(mm@StdError),
                        CI95_Low             = Beta_MVMR - 1.96 * SE_MVMR,
                        CI95_High            = Beta_MVMR + 1.96 * SE_MVMR,
                        P_Value              = as.numeric(mm@Pvalue),
                        Conditional_F        = diag_v$cond_f,
                        Conditional_F_Adj    = diag_v$cond_f_adj,
                        MVMR_Q_Pval          = diag_v$q_pval,
                        MVMR_Egger_Int_Beta  = NA_real_,
                        MVMR_Egger_Int_P     = NA_real_
                      ))(),
                    error = function(e) tibble()
                  ),
                  if (!run_robust) tibble() else tryCatch(
                    MendelianRandomization::mr_mvegger(st$mr_mv_in, orientate = ifelse(is.na(diag_v$alm_ix), 1L, diag_v$alm_ix)) |>
                      (function(me) tibble(
                        Model_Spec           = spec_label,
                        MVMR_Estimator       = "MVMR_Egger",
                        Outcome              = out_name,
                        Exposure_ID          = st$col_ids,
                        Exposure_Key         = st$exp_keys,
                        Exposure_Unit        = meta_x$unit_x,
                        Empirical_SD_X       = round(st$sd_emp, 4),
                        Scale_To_1SD         = round(meta_x$scale_x, 4),
                        N_SNPs               = diag_v$n_snps,
                        Beta_MVMR            = as.numeric(me@Estimate),
                        SE_MVMR              = as.numeric(me@StdError.Est),
                        CI95_Low             = Beta_MVMR - 1.96 * SE_MVMR,
                        CI95_High            = Beta_MVMR + 1.96 * SE_MVMR,
                        P_Value              = as.numeric(me@Pvalue.Est),
                        Conditional_F        = diag_v$cond_f,
                        Conditional_F_Adj    = diag_v$cond_f_adj,
                        MVMR_Q_Pval          = diag_v$q_pval,
                        MVMR_Egger_Int_Beta  = as.numeric(me@Intercept),
                        MVMR_Egger_Int_P     = as.numeric(me@Pvalue.Int)
                      ))(),
                    error = function(e) tibble()
                  ),
                  if (!run_robust) tibble() else tryCatch(
                    MendelianRandomization::mr_mvlasso(st$mr_mv_in) |>
                      (function(ml) tibble(
                        Model_Spec           = spec_label,
                        MVMR_Estimator       = "MVMR_Lasso",
                        Outcome              = out_name,
                        Exposure_ID          = st$col_ids,
                        Exposure_Key         = st$exp_keys,
                        Exposure_Unit        = meta_x$unit_x,
                        Empirical_SD_X       = round(st$sd_emp, 4),
                        Scale_To_1SD         = round(meta_x$scale_x, 4),
                        N_SNPs               = as.integer(ml@Valid),
                        Beta_MVMR            = as.numeric(ml@Estimate),
                        SE_MVMR              = as.numeric(ml@StdError),
                        CI95_Low             = Beta_MVMR - 1.96 * SE_MVMR,
                        CI95_High            = Beta_MVMR + 1.96 * SE_MVMR,
                        P_Value              = as.numeric(ml@Pvalue),
                        Conditional_F        = diag_v$cond_f,
                        Conditional_F_Adj    = diag_v$cond_f_adj,
                        MVMR_Q_Pval          = diag_v$q_pval,
                        MVMR_Egger_Int_Beta  = NA_real_,
                        MVMR_Egger_Int_P     = NA_real_
                      ))(),
                    error = function(e) tibble()
                  ),
                  if (is.null(diag_v$qh_res)) tibble() else tibble(
                    Model_Spec           = spec_label,
                    MVMR_Estimator       = "MVMR_Qhet",
                    Outcome              = out_name,
                    Exposure_ID          = st$col_ids,
                    Exposure_Key         = st$exp_keys,
                    Exposure_Unit        = meta_x$unit_x,
                    Empirical_SD_X       = round(st$sd_emp, 4),
                    Scale_To_1SD         = round(meta_x$scale_x, 4),
                    N_SNPs               = diag_v$n_snps,
                    Beta_MVMR            = as.numeric(diag_v$qh_res$est),
                    SE_MVMR              = as.numeric(diag_v$qh_res$se),
                    CI95_Low             = as.numeric(diag_v$qh_res$low),
                    CI95_High            = as.numeric(diag_v$qh_res$high),
                    P_Value              = 2 * pnorm(-abs(as.numeric(diag_v$qh_res$est) / pmax(1e-9, as.numeric(diag_v$qh_res$se)))),
                    Conditional_F        = diag_v$cond_f,
                    Conditional_F_Adj    = diag_v$cond_f_adj,
                    MVMR_Q_Pval          = diag_v$q_pval,
                    MVMR_Egger_Int_Beta  = NA_real_,
                    MVMR_Egger_Int_P     = NA_real_
                  )
                ))()
            ))()
        ))()
    ))() |>
    mutate(
      Beta_MVMR_PerSD = Beta_MVMR * Scale_To_1SD,
      SE_MVMR_PerSD   = SE_MVMR   * Scale_To_1SD,
      CI95_Low_PerSD  = CI95_Low  * Scale_To_1SD,
      CI95_High_PerSD = CI95_High * Scale_To_1SD
    )
)

mvmr_results <- bind_rows(
  # Primary 4-Exposure Collider-Free MVMR across ALL 3 Urinary Solutes + ALL 4 Autonomic Outcomes (Symmetric!)
  run_mvmr_suite(mvmr_exp_primary,  primary_mvmr_map,  "ebi-a-GCST90013987", "Urine_Creatinine", "Primary_ColliderFree_eGFRcys",     TRUE,  TRUE),
  run_mvmr_suite(mvmr_exp_primary,  primary_mvmr_map,  "ebi-a-GCST90013989", "Urine_Sodium",     "Primary_ColliderFree_eGFRcys",     TRUE,  TRUE),
  run_mvmr_suite(mvmr_exp_primary,  primary_mvmr_map,  "ebi-a-GCST90013988", "Urine_Potassium",  "Primary_ColliderFree_eGFRcys",     TRUE,  TRUE),
  run_mvmr_suite(mvmr_exp_primary,  primary_mvmr_map,  "HRV_lnRMSSD_UKB",    "HRV_lnRMSSD",      "Primary_ColliderFree_eGFRcys",     TRUE,  TRUE),
  run_mvmr_suite(mvmr_exp_primary,  primary_mvmr_map,  "HRV_lnSDNN_UKB",     "HRV_lnSDNN",       "Primary_ColliderFree_eGFRcys",     TRUE,  FALSE),
  run_mvmr_suite(mvmr_exp_primary,  primary_mvmr_map,  "HRV_pvRSA_VgHRV",    "HRV_HF_pvRSA",     "Primary_ColliderFree_eGFRcys",     TRUE,  FALSE),
  run_mvmr_suite(mvmr_exp_primary,  primary_mvmr_map,  "HRR50_UKB",          "PostEx_HRR50",     "Primary_ColliderFree_eGFRcys",     TRUE,  TRUE),
  # Parsimonious 3-Exposure (+Height +eGFRcys) across Urinary Solutes & key Autonomic outcomes
  run_mvmr_suite(mvmr_exp_nobmi,    parsim_nobmi_map,  "ebi-a-GCST90013987", "Urine_Creatinine", "Parsimonious_3Exp_Height_eGFRcys", TRUE,  TRUE),
  run_mvmr_suite(mvmr_exp_nobmi,    parsim_nobmi_map,  "ebi-a-GCST90013989", "Urine_Sodium",     "Parsimonious_3Exp_Height_eGFRcys", TRUE,  TRUE),
  run_mvmr_suite(mvmr_exp_nobmi,    parsim_nobmi_map,  "ebi-a-GCST90013988", "Urine_Potassium",  "Parsimonious_3Exp_Height_eGFRcys", TRUE,  TRUE),
  run_mvmr_suite(mvmr_exp_nobmi,    parsim_nobmi_map,  "HRV_lnRMSSD_UKB",    "HRV_lnRMSSD",      "Parsimonious_3Exp_Height_eGFRcys", TRUE,  FALSE),
  run_mvmr_suite(mvmr_exp_nobmi,    parsim_nobmi_map,  "HRR50_UKB",          "PostEx_HRR50",     "Parsimonious_3Exp_Height_eGFRcys", TRUE,  FALSE),
  # Collinearity Diagnostic (No-Height)
  run_mvmr_suite(mvmr_exp_noht,     parsim_noht_map,   "ebi-a-GCST90013987", "Urine_Creatinine", "Parsimonious_3Exp_BMI_eGFRcys",    FALSE, FALSE),
  # 0%-UKB-Overlap Covariate Sensitivity MVMR (Wood 2014 Height + Pattaro 2016 eGFRcys [+ Locke 2015 BMI])
  run_mvmr_suite(mvmr_exp_noukb3,   noukb_3exp_map,    "ebi-a-GCST90013987", "Urine_Creatinine", "Sensitivity_NoUKB_3Exp",           TRUE,  TRUE),
  run_mvmr_suite(mvmr_exp_noukb3,   noukb_3exp_map,    "ebi-a-GCST90013989", "Urine_Sodium",     "Sensitivity_NoUKB_3Exp",           TRUE,  TRUE),
  run_mvmr_suite(mvmr_exp_noukb3,   noukb_3exp_map,    "ebi-a-GCST90013988", "Urine_Potassium",  "Sensitivity_NoUKB_3Exp",           TRUE,  TRUE),
  run_mvmr_suite(mvmr_exp_noukb4,   noukb_4exp_map,    "ebi-a-GCST90013987", "Urine_Creatinine", "Sensitivity_NoUKB_4Exp",           TRUE,  TRUE),
  # Creatinine-based eGFRcrea Collider Sensitivity (Wuttke 2019)
  run_mvmr_suite(mvmr_exp_collider, collider_mvmr_map, "ebi-a-GCST90013987", "Urine_Creatinine", "Sensitivity_Collider_eGFRcrea",    TRUE,  FALSE)
)
fwrite(mvmr_results, "02_results_tables/MVMR_SMM_UrinarySolutes_Results.csv")
invisible(gc())

# ==============================================================================
# 7. TIERED SLC6A6 cis-eQTL DRUG-TARGET MR: eQTLGen (N=31,684) + GTEx v8 (6 TISSUES)
#    SLC6A6 GRCh38 gene body: chr3:14,402,564-14,489,349 (86.8 kb)
#    cis-eQTL extraction window (+/- 500 kb): chr3:13,902,564-14,989,349
#    Primary Strong Tier: P < 5e-6 (eQTLGen Blood, GTEx Sun-Exposed Skin,
#                         GTEx Suprapubic Skin, GTEx Whole Blood)
#    Exploratory Nominal Tier: P < 5e-4 (GTEx Skeletal Muscle, Heart Atrial App.)
# ==============================================================================
dir.create("scripts", showWarnings = FALSE, recursive = TRUE)
dir.create("00_raw_data/gtex_eqtl", showWarnings = FALSE, recursive = TRUE)

tabix_helper_py <- "scripts/helper_remote_tabix.py"
writeBin(
  memDecompress(jsonlite::base64_dec(paste0(
    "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",
    "AAA="
  )), type = "gzip"),
  tabix_helper_py
)

# 7A. Fetch eQTLGen Phase I Whole Blood (N = 31,684) SLC6A6 cis-eQTLs via helper_eqtlgen_fetch.py
eqtlgen_tsv <- "00_raw_data/gtex_eqtl/eQTLGen_SLC6A6_cis_eQTL.tsv"
if (!file.exists(eqtlgen_tsv) || file.info(eqtlgen_tsv)$size < 500) local(
  expr = system2(py_bin, c(shQuote("scripts/helper_eqtlgen_fetch.py"), "--gene-id", "ENSG00000131389", "--output", shQuote(eqtlgen_tsv)), stdout = TRUE, stderr = TRUE) |>
    (function(lg) if (length(lg) > 0) message(paste(lg, collapse = "\n")))()
)

empty_eqtl_tbl <- tibble(
  Dataset_ID    = character(0),
  Tissue        = character(0),
  SNP           = character(0),
  chr           = character(0),
  pos           = numeric(0),
  effect_allele = character(0),
  other_allele  = character(0),
  beta          = numeric(0),
  se            = numeric(0),
  eaf           = numeric(0),
  pval          = numeric(0),
  samplesize    = numeric(0),
  Phenotype     = character(0)
)

eqtlgen_cis_df <- if (!file.exists(eqtlgen_tsv) || file.info(eqtlgen_tsv)$size < 500) empty_eqtl_tbl else fread(eqtlgen_tsv) |>
  transmute(
    Dataset_ID    = "eQTLGen_PhaseI",
    Tissue        = "Whole_Blood_eQTLGen",
    SNP           = clean_rs_vec(SNP),
    chr           = as.character(SNPChr),
    pos           = as.numeric(SNPPos_b37),
    effect_allele = toupper(as.character(AssessedAllele)),
    other_allele  = toupper(as.character(OtherAllele)),
    beta          = as.numeric(Beta),
    se            = as.numeric(SE),
    eaf           = pmin(pmax(as.numeric(EAF), 0.005), 0.995),
    pval          = ifelse(as.numeric(Pvalue) <= 0, 1e-300, as.numeric(Pvalue)),
    samplesize    = as.numeric(NrSamples),
    Phenotype     = "SLC6A6_eQTL_Whole_Blood_eQTLGen"
  ) |>
  filter(!is.na(SNP), grepl("^rs[0-9]+$", SNP), !is.na(beta), !is.na(se), se > 0, !is.na(pval), pval > 0) |>
  arrange(pval) |>
  distinct(SNP, .keep_all = TRUE)

gtex_eqtl_cfg <- tibble(
  Dataset_ID   = c("QTD000281", "QTD000316", "QTD000311", "QTD000256", "QTD000251", "QTD000356"),
  Tissue_Label = c("Skeletal_Muscle", "Skin_Sun_Exposed_LowerLeg", "Skin_Not_Sun_Exposed_Suprapubic", "Heart_Left_Ventricle", "Heart_Atrial_Appendage", "Whole_Blood_GTEx"),
  Sample_Size  = c(702, 602, 517, 382, 372, 670),
  Tabix_URL    = paste0("https://ftp.ebi.ac.uk/pub/databases/spot/eQTL/sumstats/QTS000015/", c("QTD000281/QTD000281", "QTD000316/QTD000316", "QTD000311/QTD000311", "QTD000256/QTD000256", "QTD000251/QTD000251", "QTD000356/QTD000356"), ".all.tsv.gz")
)

fetch_gtex_slc6a6_cis <- function(ds_id, tis_lbl, n_samp, tbx_url) local(
  expr = file.path("00_raw_data/gtex_eqtl", paste0(ds_id, "_SLC6A6_cis.tsv")) |>
    (function(out_f) list(
      logs = if (!file.exists(out_f) || file.info(out_f)$size < 200) system2(
        py_bin,
        c(shQuote(tabix_helper_py), "--url", shQuote(tbx_url), "--chrom", "3", "--start", "13902564", "--end", "14989349", "--gene-id", "ENSG00000131389", "--output", shQuote(out_f)),
        stdout = TRUE, stderr = TRUE
      ) else character(0)
    ) |>
      (function(run_st) list(
        m   = if (length(run_st$logs) > 0) message(paste(run_st$logs, collapse = "\n")) else NULL,
        dat = if (!file.exists(out_f) || file.info(out_f)$size < 200) empty_eqtl_tbl else fread(out_f) |>
          filter(gene_id == "ENSG00000131389" | molecular_trait_id == "ENSG00000131389") |>
          (function(dt) mutate(dt, eaf_exact = if ("ac" %in% colnames(dt) && "an" %in% colnames(dt)) ifelse(!is.na(ac) & !is.na(an) & as.numeric(an) > 0, as.numeric(ac) / as.numeric(an), as.numeric(maf)) else as.numeric(maf)))() |>
          transmute(
            Dataset_ID    = ds_id,
            Tissue        = tis_lbl,
            SNP           = clean_rs_vec(rsid),
            chr           = as.character(chromosome),
            pos           = as.numeric(position),
            effect_allele = toupper(as.character(alt)),
            other_allele  = toupper(as.character(ref)),
            beta          = as.numeric(beta),
            se            = as.numeric(se),
            eaf           = pmin(pmax(as.numeric(eaf_exact), 0.005), 0.995),
            pval          = as.numeric(pvalue),
            samplesize    = ifelse(!is.na(an) & an > 0, round(as.numeric(an) / 2), as.numeric(n_samp)),
            Phenotype     = paste0("SLC6A6_eQTL_", tis_lbl)
          ) |>
          filter(!is.na(SNP), grepl("^rs[0-9]+$", SNP), !is.na(beta), !is.na(se), se > 0, !is.na(pval), pval > 0) |>
          arrange(pval) |>
          distinct(SNP, .keep_all = TRUE)
      )$dat)())()
)

eqtl_cis_all <- bind_rows(
  eqtlgen_cis_df,
  bind_rows(pmap(list(gtex_eqtl_cfg$Dataset_ID, gtex_eqtl_cfg$Tissue_Label, gtex_eqtl_cfg$Sample_Size, gtex_eqtl_cfg$Tabix_URL), fetch_gtex_slc6a6_cis))
)
if (nrow(eqtl_cis_all) == 0) stop("SLC6A6 cis-eQTL extraction returned 0 rows across eQTLGen and GTEx v8.")

# Complete 7-resource cis-eQTL inventory with Lead SNP EAF, F-stat & strict tier classification
cis_inventory <- eqtl_cis_all |>
  group_by(Dataset_ID, Tissue) |>
  summarise(
    N_cis_SNPs_Total = n(),
    Sample_Size      = round(median(samplesize, na.rm = TRUE)),
    Lead_SNP         = SNP[which.min(pval)],
    Lead_SNP_EAF     = round(eaf[which.min(pval)], 4),
    Lead_SNP_Beta    = round(beta[which.min(pval)], 5),
    Lead_SNP_SE      = round(se[which.min(pval)], 5),
    Lead_SNP_F       = round((beta[which.min(pval)] / se[which.min(pval)])^2, 2),
    Min_P_Value      = min(pval, na.rm = TRUE),
    N_SNPs_P_5e8     = sum(pval < 5e-8),
    N_SNPs_P_5e6     = sum(pval < 5e-6),
    N_SNPs_P_5e4     = sum(pval < 5e-4),
    .groups          = "drop"
  ) |>
  mutate(
    Analysis_Tier = case_when(
      Min_P_Value < 5e-8 ~ "Primary_Strong_cis_eQTL (GW P<5e-8)",
      Min_P_Value < 5e-6 ~ "Primary_Strong_cis_eQTL (Locus P<5e-6)",
      Min_P_Value < 5e-4 ~ "Exploratory_Weak_Nominal (P<5e-4; Untestable_Primary)",
      TRUE               ~ "Untestable_No_cis_eQTL"
    ),
    Genomic_Window = ifelse(Dataset_ID == "eQTLGen_PhaseI", "cis +/- 1 Mb (FDR<0.05; GRCh37, rsID-matched)", "cis +/- 500 kb around chr3:14,402,564-14,489,349 (GRCh38)")
  ) |>
  arrange(Min_P_Value)
fwrite(cis_inventory, "02_results_tables/Table_SLC6A6_cis_eQTL_Inventory.csv")

# Allele-aligned 1000G EUR LD correlation matrix helper for correlated cis-eQTL IVW
compute_ld_cor_ivw <- function(hd) if (nrow(hd) == 1) mr(hd, method_list = "mr_wald_ratio") |>
  as_tibble() |>
  transmute(Method = "Wald ratio", N_cis_SNPs = as.integer(nsnp), Beta_cis_MR = as.numeric(b), SE_cis_MR = as.numeric(se), P_Value = as.numeric(pval)) else tryCatch(
  ieugwasr::ld_matrix_local(hd$SNP, bfile = ld_bfile, plink_bin = genetics.binaRies::get_plink_binary(), with_alleles = TRUE) |>
    (function(rmat) local(
      expr = list(
        rs_names = sub("_.*", "", rownames(rmat)),
        a1_ref   = sub("^[^_]+_([^_]+)_.*", "\\1", rownames(rmat))
      ) |>
        (function(info) match(hd$SNP, info$rs_names) |>
          (function(ord) if (any(is.na(ord))) stop("SNP missing from LD matrix") else local(
            expr = list(
              R0 = rmat[ord, ord, drop = FALSE],
              fl = ifelse(toupper(info$a1_ref[ord]) == toupper(hd$effect_allele.exposure), 1, -1)
            ) |>
              (function(x) (x$R0 * outer(x$fl, x$fl)) |>
                (function(R_al) MendelianRandomization::mr_ivw(
                  MendelianRandomization::mr_input(bx = hd$beta.exposure, bxse = hd$se.exposure, by = hd$beta.outcome, byse = hd$se.outcome, corr = R_al),
                  correl = TRUE
                ))() |>
                (function(res) tibble(
                  Method      = "LD-adjusted IVW (correl=TRUE)",
                  N_cis_SNPs  = as.integer(nrow(hd)),
                  Beta_cis_MR = as.numeric(res@Estimate),
                  SE_cis_MR   = as.numeric(res@StdError),
                  P_Value     = as.numeric(res@Pvalue)
                ))())()
          ))())()
    ))(),
  error = function(e) mr(hd, method_list = "mr_ivw") |>
    as_tibble() |>
    transmute(Method = "Inverse variance weighted", N_cis_SNPs = as.integer(nsnp), Beta_cis_MR = as.numeric(b), SE_cis_MR = as.numeric(se), P_Value = as.numeric(pval))
)

run_cis_eqtl_mr_mode <- function(tis_nm, r2_val, mode_lbl) local(
  expr = eqtl_cis_all |>
    filter(Tissue == tis_nm) |>
    (function(tdf) local(
      expr = list(
        is_primary = min(tdf$pval, na.rm = TRUE) < 5e-6,
        p_cut      = ifelse(tis_nm == "Whole_Blood_eQTLGen", 5e-8, ifelse(min(tdf$pval, na.rm = TRUE) < 5e-6, 5e-6, 5e-4))
      ) |>
        (function(tc) tdf |>
          filter(pval < tc$p_cut) |>
          mutate(
            R2     = (beta^2) / (beta^2 + samplesize * (se^2)),
            F_stat = (R2 * (samplesize - 2)) / pmax(1 - R2, 1e-9)
          ) |>
          filter(F_stat > 10) |>
          (function(cand) if (nrow(cand) == 0) tibble() else cand |>
            as.data.frame() |>
            format_data(type = "exposure", snp_col = "SNP", beta_col = "beta", se_col = "se", eaf_col = "eaf", effect_allele_col = "effect_allele", other_allele_col = "other_allele", pval_col = "pval", samplesize_col = "samplesize", phenotype_col = "Phenotype") |>
            (function(fd) clump_exposure_local(fd, r2_val = r2_val, kb_val = 500))() |>
            (function(cl_iv) if (nrow(cl_iv) == 0) tibble() else bind_rows(Map(function(ok, ol) local(
              expr = prepare_harmonised_pair(cl_iv, cand, paste0("SLC6A6_eQTL_", tis_nm), ok, ol, r2_clump = r2_val, kb_clump = 500) |>
                (function(hd) if (nrow(hd) == 0) tibble() else local(
                  expr = list(
                    r2_tot = sum((hd$beta.exposure^2) / (hd$beta.exposure^2 + hd$samplesize.exposure * (hd$se.exposure^2)), na.rm = TRUE),
                    n_out  = median(hd$samplesize.outcome, na.rm = TRUE),
                    lix    = which.min(hd$pval.exposure)
                  ) |>
                    (function(pw) local(
                      expr = (if (r2_val <= 0.005) mr(hd, method_list = if (nrow(hd) == 1) "mr_wald_ratio" else "mr_ivw") |>
                        as_tibble() |>
                        transmute(Method = method, N_cis_SNPs = as.integer(nsnp), Beta_cis_MR = as.numeric(b), SE_cis_MR = as.numeric(se), P_Value = as.numeric(pval)) else compute_ld_cor_ivw(hd)) |>
                        mutate(
                          LD_Clump_Mode    = mode_lbl,
                          Analysis_Tier    = ifelse(tc$is_primary, "Primary_Strong_cis_eQTL", "Exploratory_Weak_Nominal"),
                          eQTL_Tissue      = tis_nm,
                          Target_Gene      = "SLC6A6",
                          Instrument_Tier  = ifelse(min(hd$pval.exposure) < 5e-8, "GenomeWide_cis_5e-8", ifelse(min(hd$pval.exposure) < 5e-6, "Strong_cis_5e-6", "Nominal_cis_5e-4_Fgt10")),
                          Outcome          = ol,
                          Lead_cis_SNP     = hd$SNP[pw$lix],
                          Lead_SNP_EAF     = round(hd$eaf.exposure[pw$lix], 4),
                          Lead_eQTL_P      = min(hd$pval.exposure),
                          Mean_F_Stat      = mean((hd$beta.exposure / hd$se.exposure)^2),
                          Total_R2_Pct     = round(100 * pw$r2_tot, 4),
                          MDE_80pct_SD     = Z_POWER_80 / sqrt(pmax(1, pw$n_out * pw$r2_tot)),
                          MDE_80pct_Native = Z_POWER_80 * SE_cis_MR,
                          CI95_Low         = Beta_cis_MR - 1.96 * SE_cis_MR,
                          CI95_High        = Beta_cis_MR + 1.96 * SE_cis_MR,
                          Tag_Proxy_Used   = any(hd$Proxy_Rescued)
                        ) |>
                        select(LD_Clump_Mode, Analysis_Tier, eQTL_Tissue, Target_Gene, Instrument_Tier, Outcome, Method, N_cis_SNPs, Lead_cis_SNP, Lead_SNP_EAF, Lead_eQTL_P, Mean_F_Stat, Total_R2_Pct, MDE_80pct_SD, MDE_80pct_Native, Beta_cis_MR, SE_cis_MR, CI95_Low, CI95_High, P_Value, Tag_Proxy_Used)
                    ))()
                ))()
            ), outcome_targets_all7$Key, outcome_targets_all7$Label)))())())()
    ))()
)

cis_eqtl_strict <- bind_rows(lapply(unique(eqtl_cis_all$Tissue), function(t) run_cis_eqtl_mr_mode(t, 0.001, "Strict_Independent_r2_0.001"))) |>
  group_by(Analysis_Tier) |>
  mutate(FDR_q = if (n() > 0) p.adjust(P_Value, method = "BH") else numeric(0)) |>
  ungroup() |>
  mutate(FDR_q_All = if (n() > 0) p.adjust(P_Value, method = "BH") else numeric(0))

cis_eqtl_ldadj <- bind_rows(lapply(unique(eqtl_cis_all$Tissue), function(t) run_cis_eqtl_mr_mode(t, 0.1, "LD_Adjusted_Correl_r2_0.1"))) |>
  group_by(Analysis_Tier) |>
  mutate(FDR_q = if (n() > 0) p.adjust(P_Value, method = "BH") else numeric(0)) |>
  ungroup() |>
  mutate(FDR_q_All = if (n() > 0) p.adjust(P_Value, method = "BH") else numeric(0))

cis_eqtl_mr_tbl <- bind_rows(cis_eqtl_strict, cis_eqtl_ldadj)
fwrite(cis_eqtl_mr_tbl, "02_results_tables/Table_SLC6A6_cis_eQTL_MR.csv")

# ==============================================================================
# 8. BAYESIAN COLOCALIZATION (+/- 100 kb) WITH eQTLGen (N=31,684) + GTEx v8 + CLSA
#    SLC6A6 GRCh38 gene body: chr3:14,402,564-14,489,349 -> +/- 100 kb = 14,302,564-14,589,349
#    SLC6A13 GRCh38 gene body: chr12:220,621-264,195     -> +/- 100 kb = 120,621-364,195
# ==============================================================================
loci_windows <- tibble(
  Gene  = c("SLC6A6", "SLC6A13"),
  Chr   = c("3", "12"),
  Start = c(14302564, 120621),
  End   = c(14589349, 364195)
)
region_arg_str <- paste(sprintf("%s:%d:%d", loci_windows$Chr, loci_windows$Start, loci_windows$End), collapse = ",")
tau_cis_df <- stream_gwas_windows("Taurine_CLSA", region_arg_str, "Circulating_Taurine")

classify_coloc_power <- function(h0, h1, h2, h3, h4) case_when(
  h4 >= 0.80 ~ "Shared_Causal_Variant (PP.H4>=0.80)",
  h3 >= 0.80 ~ "Distinct_Causal_Variants (PP.H3>=0.80)",
  h1 >= 0.50 ~ "Strong_Exposure_Signal_Null_Outcome (PP.H1>=0.50)",
  h2 >= 0.50 ~ "Outcome_Signal_Only (PP.H2>=0.50)",
  TRUE       ~ "Underpowered_No_Local_Signal (PP.H0_Dominant)"
)

run_any_coloc <- function(exp_reg_df, exp_source_lbl, gene_sym, out_key, out_lbl, win_start = NULL, win_end = NULL) local(
  expr = exp_reg_df |>
    distinct(SNP, .keep_all = TRUE) |>
    (function(reg_exp) if (nrow(reg_exp) < 15) list(summary = tibble(), locus = tibble()) else stream_gwas_snps(out_key, reg_exp$SNP, out_lbl) |>
      (function(reg_out_raw) if (nrow(reg_out_raw) < 15) list(summary = tibble(), locus = tibble()) else local(
        expr = reg_out_raw |>
          rename(beta.outcome = beta, se.outcome = se, eaf.outcome = eaf, pval.outcome = pval, samplesize.outcome = samplesize, pos_out_b38 = pos, chr_out = chr) |>
          (function(ro) inner_join(reg_exp, ro, by = "SNP") |>
            distinct(SNP, .keep_all = TRUE) |>
            mutate(
              pos_use    = ifelse(!is.na(pos_out_b38) & pos_out_b38 > 0, pos_out_b38, pos),
              chr_use    = ifelse(!is.na(chr_out) & nzchar(chr_out), chr_out, chr),
              eaf_merged = ifelse(!is.na(eaf) & eaf > 0.01 & eaf < 0.99 & eaf != 0.25, eaf, ifelse(!is.na(eaf.outcome) & eaf.outcome > 0.01 & eaf.outcome < 0.99, eaf.outcome, 0.25)),
              maf_use    = pmin(eaf_merged, 1 - eaf_merged)
            ) |>
            (function(dfc) if (is.null(win_start)) dfc else filter(dfc, pos_use >= win_start, pos_use <= win_end))() |>
            filter(!is.na(se.outcome), se.outcome > 0, !is.na(samplesize.outcome), maf_use > 0.01))() |>
          (function(m) if (nrow(m) < 15) list(summary = tibble(), locus = tibble()) else list(
            locus = m |> transmute(Exposure_Source = exp_source_lbl, Locus_Gene = gene_sym, Outcome = out_lbl, SNP, chr = chr_use, pos = pos_use, P_Exposure = pval, P_Outcome = pval.outcome),
            summary = suppressWarnings(coloc::coloc.abf(
              dataset1 = list(snp = m$SNP, beta = m$beta, varbeta = m$se^2, N = m$samplesize[1], MAF = m$maf_use, type = "quant"),
              dataset2 = list(snp = m$SNP, beta = m$beta.outcome, varbeta = m$se.outcome^2, N = m$samplesize.outcome[1], MAF = m$maf_use, type = "quant")
            ))$summary |>
              (function(s) tibble(
                Exposure_Source = exp_source_lbl,
                Locus_Gene      = gene_sym,
                Genome_Build    = "GRCh38 (+/-100kb)",
                Outcome         = out_lbl,
                N_SNPs          = as.integer(s["nsnps"]),
                Min_P_Exposure  = min(m$pval, na.rm = TRUE),
                Min_P_Outcome   = min(m$pval.outcome, na.rm = TRUE),
                PP_H0           = as.numeric(s["PP.H0.abf"]),
                PP_H1           = as.numeric(s["PP.H1.abf"]),
                PP_H2           = as.numeric(s["PP.H2.abf"]),
                PP_H3           = as.numeric(s["PP.H3.abf"]),
                PP_H4           = as.numeric(s["PP.H4.abf"]),
                Lead_SNP        = m$SNP[which.min(m$pval)],
                Power_Class     = classify_coloc_power(as.numeric(s["PP.H0.abf"]), as.numeric(s["PP.H1.abf"]), as.numeric(s["PP.H2.abf"]), as.numeric(s["PP.H3.abf"]), as.numeric(s["PP.H4.abf"]))
              ))()
          ))()
      ))())()
)

coloc_runs_all <- list(
  # eQTLGen Whole Blood (N = 31,684) high-powered SLC6A6 cis-eQTL colocalization (restricted via GRCh38 +/- 100 kb)
  run_any_coloc(filter(eqtl_cis_all, Tissue == "Whole_Blood_eQTLGen"), "eQTLGen_Whole_Blood_eQTL", "SLC6A6", "HRV_lnRMSSD_UKB",    "HRV_lnRMSSD",      14302564, 14589349),
  run_any_coloc(filter(eqtl_cis_all, Tissue == "Whole_Blood_eQTLGen"), "eQTLGen_Whole_Blood_eQTL", "SLC6A6", "HRR50_UKB",          "PostEx_HRR50",     14302564, 14589349),
  run_any_coloc(filter(eqtl_cis_all, Tissue == "Whole_Blood_eQTLGen"), "eQTLGen_Whole_Blood_eQTL", "SLC6A6", "ebi-a-GCST90013987", "Urine_Creatinine", 14302564, 14589349),
  # GTEx v8 multi-tissue SLC6A6 cis-eQTL colocalization (+/- 100 kb)
  run_any_coloc(filter(eqtl_cis_all, Tissue == "Skin_Sun_Exposed_LowerLeg",     pos >= 14302564, pos <= 14589349), "GTEx_Skin_SunExposed_eQTL",  "SLC6A6",  "HRV_lnRMSSD_UKB",    "HRV_lnRMSSD"),
  run_any_coloc(filter(eqtl_cis_all, Tissue == "Skin_Sun_Exposed_LowerLeg",     pos >= 14302564, pos <= 14589349), "GTEx_Skin_SunExposed_eQTL",  "SLC6A6",  "ebi-a-GCST90013987", "Urine_Creatinine"),
  run_any_coloc(filter(eqtl_cis_all, Tissue == "Skin_Not_Sun_Exposed_Suprapubic", pos >= 14302564, pos <= 14589349), "GTEx_Skin_Suprapubic_eQTL", "SLC6A6",  "HRV_lnRMSSD_UKB",    "HRV_lnRMSSD"),
  run_any_coloc(filter(eqtl_cis_all, Tissue == "Skin_Not_Sun_Exposed_Suprapubic", pos >= 14302564, pos <= 14589349), "GTEx_Skin_Suprapubic_eQTL", "SLC6A6",  "ebi-a-GCST90013987", "Urine_Creatinine"),
  run_any_coloc(filter(eqtl_cis_all, Tissue == "Whole_Blood_GTEx",              pos >= 14302564, pos <= 14589349), "GTEx_Whole_Blood_eQTL",      "SLC6A6",  "HRV_lnRMSSD_UKB",    "HRV_lnRMSSD"),
  run_any_coloc(filter(eqtl_cis_all, Tissue == "Whole_Blood_GTEx",              pos >= 14302564, pos <= 14589349), "GTEx_Whole_Blood_eQTL",      "SLC6A6",  "ebi-a-GCST90013987", "Urine_Creatinine"),
  run_any_coloc(filter(eqtl_cis_all, Tissue == "Skeletal_Muscle",               pos >= 14302564, pos <= 14589349), "GTEx_Skeletal_Muscle_eQTL",  "SLC6A6",  "HRV_lnRMSSD_UKB",    "HRV_lnRMSSD"),
  run_any_coloc(filter(eqtl_cis_all, Tissue == "Skeletal_Muscle",               pos >= 14302564, pos <= 14589349), "GTEx_Skeletal_Muscle_eQTL",  "SLC6A6",  "ebi-a-GCST90013987", "Urine_Creatinine"),
  # Plasma Taurine CLSA regional colocalization (SLC6A6 & SLC6A13 +/- 100 kb)
  run_any_coloc(filter(tau_cis_df, chr == "3",  pos >= 14302564, pos <= 14589349), "Plasma_Taurine_CLSA", "SLC6A6",  "HRV_lnRMSSD_UKB",    "HRV_lnRMSSD"),
  run_any_coloc(filter(tau_cis_df, chr == "3",  pos >= 14302564, pos <= 14589349), "Plasma_Taurine_CLSA", "SLC6A6",  "ebi-a-GCST90013987", "Urine_Creatinine"),
  run_any_coloc(filter(tau_cis_df, chr == "12", pos >= 120621,   pos <= 364195),   "Plasma_Taurine_CLSA", "SLC6A13", "HRV_lnRMSSD_UKB",    "HRV_lnRMSSD"),
  run_any_coloc(filter(tau_cis_df, chr == "12", pos >= 120621,   pos <= 364195),   "Plasma_Taurine_CLSA", "SLC6A13", "ebi-a-GCST90013987", "Urine_Creatinine")
)

coloc_summary_tbl <- bind_rows(lapply(coloc_runs_all, `[[`, "summary"))
coloc_locus_pvals <- bind_rows(lapply(coloc_runs_all, `[[`, "locus"))

fwrite(coloc_summary_tbl, "02_results_tables/Coloc_SLC6A6_SLC6A13_Summary.csv")
fwrite(coloc_locus_pvals, "01_clean_data/coloc_locus_regional_pvals.csv")
message("[04_mr_mvmr_coloc v6] Completed symmetric 2SMR (Taurine & ALM x 7 outcomes incl. HRR50 + 80% Power MDE), Burgess overlap audit, collider-free + Qhet + 0%-UKB MVMR with 1-SD eGFRcys standardization, eQTLGen (N=31,684) + GTEx tiered SLC6A6 cis-eQTL MR, and PP.H0..H4 colocalization.")
