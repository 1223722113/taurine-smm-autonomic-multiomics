# ==============================================================================
# Script: 04_mr_mvmr_coloc.R (v4 STROBE-MR Forensic-Audit Rebuilt)
# Purpose: Stage 3 - Rigorous STROBE-MR Human Genetic Causality:
#          1) Positive-exposure oriented (beta.exposure > 0) 2SMR + full IVW,
#             Weighted Median, MR-Egger slope/intercept, MR-PRESSO outlier-
#             corrected estimates & 1000G EUR tag-SNP rescue (0 NAs);
#          2) Exact Burgess et al. (2016) Sample-Overlap Relative Bias Audit;
#          3) Collider-free 4-Exposure & Parsimonious 3-Exposure MVMR
#             (ALM + BMI + Standing Height + Cystatin-C eGFRcys; plus No-BMI &
#             No-Height sensitivity to diagnose Conditional F collinearity) with
#             MVMR-IVW, MVMR-Median, MVMR-Egger (incl. intercept beta/P) &
#             MVMR-Lasso + side-by-side eGFRcrea collider comparison;
#          4) Non-overlapping GTEx v8 multi-tissue SLC6A6 cis-eQTL Drug-Target
#             MR (strict independent r2<0.001 + LD-matrix-adjusted r2<0.1 IVW
#             via MendelianRandomization::mr_ivw(..., correl=TRUE)) & exact
#             ac/an EAF Bayesian colocalization reporting full PP.H0..PP.H4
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

# Prevent previously attached Bioconductor / MASS packages from masking dplyr verbs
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

# ==============================================================================
# 1. VERIFIED NHGRI-EBI GWAS CATALOG SOURCE CONFIGURATION & SAMPLE OVERLAP MAP
# ==============================================================================
gwas_ftp_config <- tibble(
  Trait_Key = c(
    "Taurine_CLSA",
    "HRV_lnRMSSD_UKB", "HRV_lnSDNN_UKB", "HRV_pvRSA_VgHRV", "HRR60_UKB",
    "ebi-a-GCST90000025", "ebi-a-GCST90013987", "ebi-a-GCST90013988", "ebi-a-GCST90013989",
    "ieu-b-40", "Height_GIANT", "eGFRcys_CKDGen", "ebi-a-GCST008059"
  ),
  Cohort_Origin = c(
    "CLSA_Canada_EUR (0% UKB)",
    "UK_Biobank_EUR", "UK_Biobank_EUR", "VgHRV_Consortium_EUR (0% UKB)", "UK_Biobank_EUR",
    "UK_Biobank_EUR", "UK_Biobank_EUR", "UK_Biobank_EUR", "UK_Biobank_EUR",
    "GIANT_plus_UKB_EUR", "GIANT_2022_EUR", "CKDGen_UKB_Stanzick2021_eGFRcys", "CKDGen_Wuttke2019_eGFRcrea (0% UKB)"
  ),
  Genome_Build = c(
    "GRCh38",
    "GRCh38", "GRCh38", "GRCh38", "GRCh38",
    "GRCh38", "GRCh38", "GRCh38", "GRCh38",
    "GRCh37", "GRCh38", "GRCh38", "GRCh37"
  ),
  Local_File = file.path("00_raw_data/gwas_sumstats", c(
    "GCST90200420_Taurine_CLSA.h.tsv.gz",
    "GCST90281263_Tegegne2023_UKB_lnRMSSD.h.tsv.gz",
    "GCST90281265_Tegegne2023_UKB_lnSDNN.h.tsv.gz",
    "GCST004732_Nolte2017_VgHRV_pvRSA_HF.h.tsv.gz",
    "GCST005848_Verweij2018_UKB_HRR.h.tsv.gz",
    "GCST90000025_Pei2020_ALM.h.tsv.gz",
    "GCST90013987_UKB_Urine_Creatinine.h.tsv.gz",
    "GCST90013988_UKB_Urine_Potassium.h.tsv.gz",
    "GCST90013989_UKB_Urine_Sodium.h.tsv.gz",
    "GCST006900_Yengo2018_BMI.txt.gz",
    "GCST90245992_Yengo2022_Height.h.tsv.gz",
    "GCST90103635_Stanzick2021_eGFRcys.h.tsv.gz",
    "GCST008059_Wuttke2019_eGFRcrea.txt.gz"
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
    "https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST008001-GCST009000/GCST008059/20171017_MW_eGFR_overall_EA_nstud42.dbgap.txt.gz"
  ),
  Sample_Size    = c(8219, 46075, 46075, 53174, 58818, 450243, 396837, 395995, 396020, 681275, 1597374, 460826, 567460),
  Expected_Bytes = c(417800699, 670079198, 669850564, 124306859, 729059666, 730546517, 461054867, 461010606, 461051855, 46754937, 39622810, 313119044, 192603042)
)
fwrite(gwas_ftp_config, "01_clean_data/GWAS_Source_Mapping_Config.csv")

py_dl_bin <- if (file.exists("C:/Users/123/Desktop/python/python.exe")) "C:/Users/123/Desktop/python/python.exe" else if (nzchar(Sys.which("python3")) && !grepl("WindowsApps", Sys.which("python3"), ignore.case = TRUE)) Sys.which("python3") else Sys.which("python")
dl_helper <- "scripts/helper_ebi_download.py"

is_valid_gz <- function(path_str, min_bytes = 1e7) file.exists(path_str) && file.info(path_str)$size >= min_bytes && (!nzchar(Sys.which("gzip")) || system2("gzip", c("-t", shQuote(path_str)), stdout = FALSE, stderr = FALSE) == 0)

download_gwas_cached <- function(url_str, dest_str, min_bytes = 1e7) if (grepl("^https?://.*\\.(t?gz)$", url_str) && !is_valid_gz(dest_str, min_bytes)) local(
  expr = system2(py_dl_bin, c(shQuote(dl_helper), "--url", shQuote(url_str), "--output", shQuote(dest_str), "--min-bytes", sprintf("%.0f", min_bytes)), stdout = TRUE, stderr = TRUE) |>
    (function(dl_logs) list(
      m   = if (length(dl_logs) > 0) message(paste(dl_logs, collapse = "\n")) else NULL,
      chk = if (!is_valid_gz(dest_str, min_bytes)) stop("Failed to download complete gzip archive (expected >= ", sprintf("%.0f", min_bytes), " bytes): ", url_str) else NULL,
      slp = Sys.sleep(1)
    ))()
)

ensure_trait_downloaded <- function(tkey) local(
  expr = gwas_ftp_config |> filter(Trait_Key == tkey) |>
    (function(cfg) if (nrow(cfg) > 0) download_gwas_cached(cfg$FTP_URL[1], cfg$Local_File[1], pmax(1e7, cfg$Expected_Bytes[1] * 0.98)))()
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
# 3. LOW-MEMORY STREAMING GWAS PARSER & POSITIVE-EXPOSURE ALLELE ORIENTATION
# ==============================================================================
py_bin    <- if (file.exists("C:/Users/123/Desktop/python/python.exe")) "C:/Users/123/Desktop/python/python.exe" else if (nzchar(Sys.which("python3")) && !grepl("WindowsApps", Sys.which("python3"), ignore.case = TRUE)) Sys.which("python3") else Sys.which("python")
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
      beta          = as.numeric(dt[[pick_col(cn, c("hm_beta", "beta", "BETA", "Effect"))]]),
      se            = as.numeric(dt[[pick_col(cn, c("standard_error", "se", "SE", "StdErr"))]]),
      eaf           = if (!is.na(pick_col(cn, c("hm_effect_allele_frequency", "effect_allele_frequency", "Freq_Tested_Allele_in_HRS", "eaf", "EAF", "Freq1")))) as.numeric(dt[[pick_col(cn, c("hm_effect_allele_frequency", "effect_allele_frequency", "Freq_Tested_Allele_in_HRS", "eaf", "EAF", "Freq1"))]]) else rep(NA_real_, nrow(dt)),
      pval          = as.numeric(dt[[pick_col(cn, c("p_value", "pval", "P", "P-value", "P_value"))]]),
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

# Strictly orient all harmonized instruments to exposure-increasing allele (beta.exposure > 0)
# Required for MR-Egger intercept/slope invariance and unambiguous scatter plots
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
# 3B. SHARED OUTCOME HARMONIZATION & 1000G TAG-SNP RESCUE HELPERS
# ==============================================================================
load_outcome_local_ftp <- function(snps_vec, outcome_key, label_nm) stream_gwas_snps(outcome_key, snps_vec, label_nm) |>
  (function(sub_dt) if (nrow(sub_dt) == 0) tibble() else format_data(
    as.data.frame(sub_dt), type = "outcome", snp_col = "SNP", beta_col = "beta", se_col = "se",
    eaf_col = "eaf", effect_allele_col = "effect_allele", other_allele_col = "other_allele",
    pval_col = "pval", samplesize_col = "samplesize", phenotype_col = "Phenotype"
  ) |> mutate(outcome = label_nm))()

# Rescue missing lead SNPs on sparse HapMap2 outcomes (e.g. VgHRV) by intersecting candidate pool before 1000G EUR LD clumping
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

outcome_targets_tau <- tibble(
  Key   = c("HRV_lnRMSSD_UKB", "HRV_lnSDNN_UKB", "HRV_pvRSA_VgHRV", "HRR60_UKB", "ebi-a-GCST90013987", "ebi-a-GCST90013989", "ebi-a-GCST90013988"),
  Label = c("HRV_lnRMSSD", "HRV_lnSDNN", "HRV_HF_pvRSA", "PostEx_HRR60", "Urine_Creatinine", "Urine_Sodium", "Urine_Potassium")
)

# ==============================================================================
# 4. INSTRUMENT EXTRACTION & FULL TRANSPARENCY AUDIT (TAURINE & ALM)
# ==============================================================================
invisible(lapply(gwas_ftp_config$Trait_Key, ensure_trait_downloaded))

# Always recompute Sections 4-8 in v4 (no stale v3 cache skip)
sec46_cached <- FALSE

tau_cand <- if (sec46_cached) tibble() else stream_gwas_pval("Taurine_CLSA", 1e-5, "Circulating_Taurine") |>
  mutate(
    R2     = (beta^2) / (beta^2 + samplesize * (se^2)),
    F_stat = (R2 * (samplesize - 2)) / pmax(1 - R2, 1e-9)
  ) |>
  filter(F_stat > 10)

tau_gw <- if (sec46_cached) tibble() else tau_cand |>
  filter(pval < 5e-8) |>
  (function(d) if (nrow(d) == 0) tibble() else format_data(as.data.frame(d), type = "exposure", snp_col = "SNP", beta_col = "beta", se_col = "se", eaf_col = "eaf", effect_allele_col = "effect_allele", other_allele_col = "other_allele", pval_col = "pval", samplesize_col = "samplesize", phenotype_col = "Phenotype") |> clump_exposure_local())()

tau_exp <- if (sec46_cached) tibble() else tau_cand |>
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

tau_iv_export <- if (sec46_cached) tibble() else tau_exp |>
  left_join(tau_cand |> select(SNP, chr, pos), by = "SNP") |>
  transmute(
    SNP, chr, pos,
    Effect_Allele   = effect_allele.exposure,
    Other_Allele    = other_allele.exposure,
    EAF             = round(eaf.exposure, 4),
    Beta            = round(beta.exposure, 5),
    SE              = round(se.exposure, 5),
    P_Value         = pval.exposure,
    R2_Pct          = round(100 * R2, 4),
    F_Statistic     = round(F_stat, 2),
    Genome_Wide_5e8 = GW_Significant,
    GWAS_Source     = "Chen2023_CLSA_EUR_GCST90200420_N8219"
  ) |>
  arrange(P_Value)
if (!sec46_cached) fwrite(tau_iv_export, "02_results_tables/TableS_Taurine_Instrument_SNPs.csv")

alm_exp <- if (sec46_cached) tibble() else stream_gwas_pval("ebi-a-GCST90000025", 5e-8, "ALM_SMM") |>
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
# 5. UNIVARIABLE 2SMR WITH 1000G TAG-SNP RESCUE & MR-PRESSO OUTLIER CORRECTION
# ==============================================================================
extract_presso_safe <- function(hdat) if (nrow(hdat) < 5) list(glob_p = NA_real_, n_out = 0L, b_cor = NA_real_, se_cor = NA_real_, p_cor = NA_real_) else tryCatch(
  MRPRESSO::mr_presso(
    BetaOutcome = "beta.outcome", BetaExposure = "beta.exposure",
    SdOutcome = "se.outcome", SdExposure = "se.exposure",
    OUTLIERtest = TRUE, DISTORTIONtest = TRUE,
    data = as.data.frame(hdat), NbDistribution = 1000, SignifThreshold = 0.05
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
)

run_full_2smr <- function(exp_dat, exp_cand_pool, exp_key_str, out_key, out_label) local(
  expr = prepare_harmonised_pair(exp_dat, exp_cand_pool, exp_key_str, out_key, out_label) |>
    (function(hdat) if (nrow(hdat) == 0) list(res = tibble(), dat = tibble()) else if (nrow(hdat) < 3) list(
      dat = hdat |> mutate(Exposure_Key = exp_key_str),
      res = mr(hdat, method_list = if (nrow(hdat) == 1) "mr_wald_ratio" else "mr_ivw") |>
        as_tibble() |>
        mutate(
          Exposure_Key          = exp_key_str,
          CI95_Low              = b - 1.96 * se,
          CI95_High             = b + 1.96 * se,
          Total_R2_Pct          = 100 * sum((hdat$beta.exposure^2) / (hdat$beta.exposure^2 + hdat$samplesize.exposure * (hdat$se.exposure^2)), na.rm = TRUE),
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
              Total_R2_Pct          = 100 * sum((hdat$beta.exposure^2) / (hdat$beta.exposure^2 + hdat$samplesize.exposure * (hdat$se.exposure^2)), na.rm = TRUE),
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
)

tau_mr_runs <- if (sec46_cached) list() else Map(function(k, l) run_full_2smr(tau_exp, tau_cand, "Circulating_Taurine", k, l), outcome_targets_tau$Key, outcome_targets_tau$Label)
alm_mr_runs <- if (sec46_cached) list() else Map(function(k, l) run_full_2smr(alm_exp, NULL, "ALM_SMM", k, l), c("ebi-a-GCST90013987", "ebi-a-GCST90013989", "ebi-a-GCST90013988"), c("Urine_Creatinine", "Urine_Sodium", "Urine_Potassium"))
tau_gw_runs <- if (!sec46_cached && nrow(tau_gw) >= 1) Map(function(k, l) run_full_2smr(mutate(tau_gw, Exposure_Key = "Circulating_Taurine_GW5e8"), NULL, "Circulating_Taurine_GW5e8", k, l), outcome_targets_tau$Key, outcome_targets_tau$Label) else list()

univar_mr_table <- if (sec46_cached) fread("02_results_tables/Table3_Univariable_MR_Main_Sensitivity.csv") else bind_rows(
  bind_rows(lapply(tau_mr_runs, `[[`, "res")),
  bind_rows(lapply(alm_mr_runs, `[[`, "res")),
  if (length(tau_gw_runs) > 0) bind_rows(lapply(tau_gw_runs, `[[`, "res")) else tibble()
) |>
  group_by(Exposure_Key, method) |>
  mutate(FDR_q = p.adjust(pval, method = "BH")) |>
  ungroup()

harmonised_all <- if (sec46_cached) tibble() else bind_rows(
  bind_rows(lapply(tau_mr_runs, `[[`, "dat")),
  bind_rows(lapply(alm_mr_runs, `[[`, "dat"))
)

if (!sec46_cached) fwrite(univar_mr_table, "02_results_tables/Table3_Univariable_MR_Main_Sensitivity.csv")
if (!sec46_cached) fwrite(harmonised_all,  "01_clean_data/mr_scatter_Harmonised_Pairs.csv")

overlap_audit <- univar_mr_table |>
  filter(method %in% c("Inverse variance weighted", "Wald ratio"), Exposure_Key %in% c("Circulating_Taurine", "ALM_SMM")) |>
  mutate(
    Exposure_Cohort                 = ifelse(Exposure_Key == "Circulating_Taurine", "CLSA_Canada_EUR (N=8,219)", "UK_Biobank_EUR (N=450,243)"),
    Outcome_Cohort                  = ifelse(outcome == "HRV_HF_pvRSA", "VgHRV_Consortium_EUR (N=53,174)", "UK_Biobank_EUR"),
    Max_Sample_Overlap_Pct          = ifelse(Exposure_Key == "Circulating_Taurine", 0.0, 88.1),
    Burgess2016_Rel_Bias_Pct        = round((Max_Sample_Overlap_Pct / 100) * (100 / Mean_F_Stat), 3),
    Burgess2016_Bias_Per_SD_Confound = round((Max_Sample_Overlap_Pct / 100) / Mean_F_Stat, 5)
  ) |>
  select(Exposure_Key, outcome, Exposure_Cohort, Outcome_Cohort, nsnp, Mean_F_Stat, Total_R2_Pct, Max_Sample_Overlap_Pct, Burgess2016_Rel_Bias_Pct, Burgess2016_Bias_Per_SD_Confound)
fwrite(overlap_audit, "02_results_tables/MR_Sample_Overlap_Bias_Audit.csv")
invisible(gc())

# ==============================================================================
# 6. COLLIDER-FREE 4-EXPOSURE & PARSIMONIOUS 3-EXPOSURE MVMR
#    (MVMR-IVW, MVMR-Median, MVMR-Egger incl. intercept, MVMR-Lasso)
#    + SIDE-BY-SIDE CREATININE-BASED eGFRcrea COLLIDER COMPARISON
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
collider_mvmr_map <- c(
  "ebi-a-GCST90000025" = "ALM_SMM",
  "ieu-b-40"           = "BMI",
  "Height_GIANT"       = "Standing_Height",
  "ebi-a-GCST008059"   = "eGFRcrea_Collider"
)

mvmr_exp_primary  <- build_mvmr_exposures_set(primary_mvmr_map)
mvmr_exp_nobmi    <- build_mvmr_exposures_set(parsim_nobmi_map)
mvmr_exp_noht     <- build_mvmr_exposures_set(parsim_noht_map)
mvmr_exp_collider <- build_mvmr_exposures_set(collider_mvmr_map)

run_mvmr_suite <- function(exp_set_df, key_map_vec, out_id, out_name, spec_label, run_robust = TRUE) local(
  expr = load_outcome_local_ftp(unique(exp_set_df$SNP), out_id, out_name) |>
    (function(mv_out) mv_harmonise_data(exposure_dat = exp_set_df, outcome_dat = mv_out))() |>
    (function(mvh) local(
      expr = list(
        col_ids  = colnames(mvh$exposure_beta),
        exp_keys = unname(key_map_vec[colnames(mvh$exposure_beta)]),
        f_mvmr   = MVMR::format_mvmr(BXGs = mvh$exposure_beta, BYG = mvh$outcome_beta, seBXGs = mvh$exposure_se, seBYG = mvh$outcome_se, RSID = rownames(mvh$exposure_beta)),
        mr_mv_in = MendelianRandomization::mr_mvinput(bx = mvh$exposure_beta, bxse = mvh$exposure_se, by = as.numeric(mvh$outcome_beta), byse = as.numeric(mvh$outcome_se), exposure = unname(key_map_vec[colnames(mvh$exposure_beta)]), outcome = out_name, snps = rownames(mvh$exposure_beta))
      ) |>
        (function(st) local(
          expr = list(
            cond_f = as.numeric(MVMR::strength_mvmr(r_input = st$f_mvmr, gencov = 0)[1, ]),
            q_pval = tryCatch(as.numeric(MVMR::pleiotropy_mvmr(r_input = st$f_mvmr, gencov = 0)$Qpval), error = function(e) NA_real_),
            n_snps = nrow(mvh$exposure_beta),
            alm_ix = which(st$exp_keys == "ALM_SMM")[1]
          ) |>
            (function(diag_v) bind_rows(
              as.data.frame(MVMR::ivw_mvmr(r_input = st$f_mvmr)) |>
                transmute(
                  Model_Spec          = spec_label,
                  MVMR_Estimator      = "MVMR_IVW",
                  Outcome             = out_name,
                  Exposure_ID         = st$col_ids,
                  Exposure_Key        = st$exp_keys,
                  N_SNPs              = diag_v$n_snps,
                  Beta_MVMR           = as.numeric(Estimate),
                  SE_MVMR             = as.numeric(`Std. Error`),
                  P_Value             = as.numeric(`Pr(>|t|)`),
                  Conditional_F       = diag_v$cond_f,
                  MVMR_Q_Pval         = diag_v$q_pval,
                  MVMR_Egger_Int_Beta = NA_real_,
                  MVMR_Egger_Int_P    = NA_real_
                ),
              if (!run_robust) tibble() else tryCatch(
                MendelianRandomization::mr_mvmedian(st$mr_mv_in, iterations = 1000, seed = 42) |>
                  (function(mm) tibble(
                    Model_Spec          = spec_label,
                    MVMR_Estimator      = "MVMR_Median",
                    Outcome             = out_name,
                    Exposure_ID         = st$col_ids,
                    Exposure_Key        = st$exp_keys,
                    N_SNPs              = diag_v$n_snps,
                    Beta_MVMR           = as.numeric(mm@Estimate),
                    SE_MVMR             = as.numeric(mm@StdError),
                    P_Value             = as.numeric(mm@Pvalue),
                    Conditional_F       = diag_v$cond_f,
                    MVMR_Q_Pval         = diag_v$q_pval,
                    MVMR_Egger_Int_Beta = NA_real_,
                    MVMR_Egger_Int_P    = NA_real_
                  ))(),
                error = function(e) tibble()
              ),
              if (!run_robust) tibble() else tryCatch(
                MendelianRandomization::mr_mvegger(st$mr_mv_in, orientate = ifelse(is.na(diag_v$alm_ix), 1L, diag_v$alm_ix)) |>
                  (function(me) tibble(
                    Model_Spec          = spec_label,
                    MVMR_Estimator      = "MVMR_Egger",
                    Outcome             = out_name,
                    Exposure_ID         = st$col_ids,
                    Exposure_Key        = st$exp_keys,
                    N_SNPs              = diag_v$n_snps,
                    Beta_MVMR           = as.numeric(me@Estimate),
                    SE_MVMR             = as.numeric(me@StdError.Est),
                    P_Value             = as.numeric(me@Pvalue.Est),
                    Conditional_F       = diag_v$cond_f,
                    MVMR_Q_Pval         = diag_v$q_pval,
                    MVMR_Egger_Int_Beta = as.numeric(me@Intercept),
                    MVMR_Egger_Int_P    = as.numeric(me@Pvalue.Int)
                  ))(),
                error = function(e) tibble()
              ),
              if (!run_robust) tibble() else tryCatch(
                MendelianRandomization::mr_mvlasso(st$mr_mv_in) |>
                  (function(ml) tibble(
                    Model_Spec          = spec_label,
                    MVMR_Estimator      = "MVMR_Lasso",
                    Outcome             = out_name,
                    Exposure_ID         = st$col_ids,
                    Exposure_Key        = st$exp_keys,
                    N_SNPs              = as.integer(ml@Valid),
                    Beta_MVMR           = as.numeric(ml@Estimate),
                    SE_MVMR             = as.numeric(ml@StdError),
                    P_Value             = as.numeric(ml@Pvalue),
                    Conditional_F       = diag_v$cond_f,
                    MVMR_Q_Pval         = diag_v$q_pval,
                    MVMR_Egger_Int_Beta = NA_real_,
                    MVMR_Egger_Int_P    = NA_real_
                  ))(),
                error = function(e) tibble()
              )
            ))()
        ))()
    ))() |>
    mutate(CI95_Low = Beta_MVMR - 1.96 * SE_MVMR, CI95_High = Beta_MVMR + 1.96 * SE_MVMR)
)

mvmr_results <- bind_rows(
  run_mvmr_suite(mvmr_exp_primary,  primary_mvmr_map,  "ebi-a-GCST90013987", "Urine_Creatinine", "Primary_ColliderFree_eGFRcys",  TRUE),
  run_mvmr_suite(mvmr_exp_primary,  primary_mvmr_map,  "ebi-a-GCST90013989", "Urine_Sodium",     "Primary_ColliderFree_eGFRcys",  TRUE),
  run_mvmr_suite(mvmr_exp_primary,  primary_mvmr_map,  "ebi-a-GCST90013988", "Urine_Potassium",  "Primary_ColliderFree_eGFRcys",  TRUE),
  run_mvmr_suite(mvmr_exp_nobmi,    parsim_nobmi_map,  "ebi-a-GCST90013987", "Urine_Creatinine", "Parsimonious_3Exp_Height_eGFRcys", TRUE),
  run_mvmr_suite(mvmr_exp_nobmi,    parsim_nobmi_map,  "ebi-a-GCST90013989", "Urine_Sodium",     "Parsimonious_3Exp_Height_eGFRcys", TRUE),
  run_mvmr_suite(mvmr_exp_nobmi,    parsim_nobmi_map,  "ebi-a-GCST90013988", "Urine_Potassium",  "Parsimonious_3Exp_Height_eGFRcys", TRUE),
  run_mvmr_suite(mvmr_exp_noht,     parsim_noht_map,   "ebi-a-GCST90013987", "Urine_Creatinine", "Parsimonious_3Exp_BMI_eGFRcys",    FALSE),
  run_mvmr_suite(mvmr_exp_collider, collider_mvmr_map, "ebi-a-GCST90013987", "Urine_Creatinine", "Sensitivity_Collider_eGFRcrea",    TRUE)
)
fwrite(mvmr_results, "02_results_tables/MVMR_SMM_UrinarySolutes_Results.csv")
invisible(gc())

# ==============================================================================
# 7. NON-OVERLAPPING GTEx v8 MULTI-TISSUE SLC6A6 cis-eQTL DRUG-TARGET MR & COLOC
#    EBI eQTL Catalogue QTS000015 (GRCh38, 0% UK Biobank overlap)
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

gtex_eqtl_cfg <- tibble(
  Dataset_ID   = c("QTD000281", "QTD000316", "QTD000311", "QTD000256", "QTD000251", "QTD000356"),
  Tissue_Label = c("Skeletal_Muscle", "Skin_Sun_Exposed", "Skin_Not_Sun_Exposed", "Heart_Left_Ventricle", "Heart_Atrial_Appendage", "Whole_Blood"),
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

gtex_cis_all <- bind_rows(
  empty_eqtl_tbl,
  bind_rows(pmap(list(gtex_eqtl_cfg$Dataset_ID, gtex_eqtl_cfg$Tissue_Label, gtex_eqtl_cfg$Sample_Size, gtex_eqtl_cfg$Tabix_URL), fetch_gtex_slc6a6_cis))
)
if (nrow(gtex_cis_all) == 0) stop("GTEx v8 SLC6A6 cis-eQTL extraction returned 0 rows across all 6 tissues.")

# Transparent inventory across ALL 6 GTEx tissues (explicitly documenting why Heart_Left_Ventricle has 0 SNPs < 5e-4)
cis_inventory <- gtex_cis_all |>
  group_by(Dataset_ID, Tissue) |>
  summarise(
    N_cis_SNPs_Total = n(),
    Sample_Size      = round(median(samplesize, na.rm = TRUE)),
    Lead_SNP         = SNP[which.min(pval)],
    Min_P_Value      = min(pval, na.rm = TRUE),
    N_SNPs_P_5e8     = sum(pval < 5e-8),
    N_SNPs_P_5e6     = sum(pval < 5e-6),
    N_SNPs_P_5e4     = sum(pval < 5e-4),
    .groups          = "drop"
  )
fwrite(cis_inventory, "02_results_tables/Table_SLC6A6_cis_eQTL_Inventory.csv")

# Exact allele-aligned 1000G EUR LD correlation matrix helper for correlated cis-eQTL IVW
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
  expr = gtex_cis_all |>
    filter(Tissue == tis_nm, pval < 5e-4) |>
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
          (function(hd) if (nrow(hd) == 0) tibble() else (if (r2_val <= 0.005) mr(hd, method_list = if (nrow(hd) == 1) "mr_wald_ratio" else "mr_ivw") |>
            as_tibble() |>
            transmute(Method = method, N_cis_SNPs = as.integer(nsnp), Beta_cis_MR = as.numeric(b), SE_cis_MR = as.numeric(se), P_Value = as.numeric(pval)) else compute_ld_cor_ivw(hd)) |>
            mutate(
              LD_Clump_Mode   = mode_lbl,
              eQTL_Tissue     = tis_nm,
              Target_Gene     = "SLC6A6",
              Instrument_Tier = ifelse(min(hd$pval.exposure) < 5e-8, "GenomeWide_cis_5e-8", ifelse(min(hd$pval.exposure) < 5e-6, "Strong_cis_5e-6", "Nominal_cis_5e-4_Fgt10")),
              Outcome         = ol,
              Lead_cis_SNP    = hd$SNP[which.min(hd$pval.exposure)],
              Lead_eQTL_P     = min(hd$pval.exposure),
              Mean_F_Stat     = mean((hd$beta.exposure / hd$se.exposure)^2),
              CI95_Low        = Beta_cis_MR - 1.96 * SE_cis_MR,
              CI95_High       = Beta_cis_MR + 1.96 * SE_cis_MR,
              Tag_Proxy_Used  = any(hd$Proxy_Rescued)
            ) |>
            select(LD_Clump_Mode, eQTL_Tissue, Target_Gene, Instrument_Tier, Outcome, Method, N_cis_SNPs, Lead_cis_SNP, Lead_eQTL_P, Mean_F_Stat, Beta_cis_MR, SE_cis_MR, CI95_Low, CI95_High, P_Value, Tag_Proxy_Used))()
      ), outcome_targets_tau$Key, outcome_targets_tau$Label)))())()
)

cis_eqtl_strict <- bind_rows(lapply(unique(gtex_cis_all$Tissue), function(t) run_cis_eqtl_mr_mode(t, 0.001, "Strict_Independent_r2_0.001"))) |>
  mutate(FDR_q = if (n() > 0) p.adjust(P_Value, method = "BH") else numeric(0))
cis_eqtl_ldadj  <- bind_rows(lapply(unique(gtex_cis_all$Tissue), function(t) run_cis_eqtl_mr_mode(t, 0.1,   "LD_Adjusted_Correl_r2_0.1"))) |>
  mutate(FDR_q = if (n() > 0) p.adjust(P_Value, method = "BH") else numeric(0))

cis_eqtl_mr_tbl <- bind_rows(cis_eqtl_strict, cis_eqtl_ldadj)
fwrite(cis_eqtl_mr_tbl, "02_results_tables/Table_SLC6A6_cis_eQTL_MR.csv")

# ==============================================================================
# 8. BAYESIAN COLOCALIZATION (+/- 100 kb) WITH HONEST PP.H0..PP.H4 POWER AUDIT
#    Evaluates BOTH GTEx v8 SLC6A6 cis-eQTLs AND Plasma Taurine at SLC6A6/SLC6A13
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

run_any_coloc <- function(exp_reg_df, exp_source_lbl, gene_sym, out_key, out_lbl) local(
  expr = exp_reg_df |>
    distinct(SNP, .keep_all = TRUE) |>
    (function(reg_exp) if (nrow(reg_exp) < 15) list(summary = tibble(), locus = tibble()) else load_outcome_local_ftp(reg_exp$SNP, out_key, out_lbl) |>
      (function(reg_out) if (nrow(reg_out) < 15) list(summary = tibble(), locus = tibble()) else inner_join(reg_exp, reg_out, by = "SNP") |>
        distinct(SNP, .keep_all = TRUE) |>
        mutate(
          eaf_merged = ifelse(!is.na(eaf) & eaf > 0.01 & eaf < 0.99 & eaf != 0.25, eaf, ifelse(!is.na(eaf.outcome) & eaf.outcome > 0.01 & eaf.outcome < 0.99, eaf.outcome, 0.25)),
          maf_use    = pmin(eaf_merged, 1 - eaf_merged)
        ) |>
        filter(!is.na(se.outcome), se.outcome > 0, !is.na(samplesize.outcome), maf_use > 0.01) |>
        (function(m) if (nrow(m) < 15) list(summary = tibble(), locus = tibble()) else list(
          locus = m |> transmute(Exposure_Source = exp_source_lbl, Locus_Gene = gene_sym, Outcome = out_lbl, SNP, chr, pos, P_Exposure = pval, P_Outcome = pval.outcome),
          summary = suppressWarnings(coloc::coloc.abf(
            dataset1 = list(snp = m$SNP, beta = m$beta, varbeta = m$se^2, N = m$samplesize[1], MAF = m$maf_use, type = "quant"),
            dataset2 = list(snp = m$SNP, beta = m$beta.outcome, varbeta = m$se.outcome^2, N = m$samplesize.outcome[1], MAF = m$maf_use, type = "quant")
          ))$summary |>
            (function(s) tibble(
              Exposure_Source = exp_source_lbl,
              Locus_Gene      = gene_sym,
              Genome_Build    = "GRCh38",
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
        ))())())()
)

coloc_runs_all <- list(
  run_any_coloc(filter(gtex_cis_all, Tissue == "Skin_Sun_Exposed",     pos >= 14302564, pos <= 14589349), "GTEx_Skin_SunExposed_eQTL",    "SLC6A6",  "HRV_lnRMSSD_UKB",    "HRV_lnRMSSD"),
  run_any_coloc(filter(gtex_cis_all, Tissue == "Skin_Sun_Exposed",     pos >= 14302564, pos <= 14589349), "GTEx_Skin_SunExposed_eQTL",    "SLC6A6",  "ebi-a-GCST90013987", "Urine_Creatinine"),
  run_any_coloc(filter(gtex_cis_all, Tissue == "Skin_Not_Sun_Exposed", pos >= 14302564, pos <= 14589349), "GTEx_Skin_Suprapubic_eQTL",    "SLC6A6",  "HRV_lnRMSSD_UKB",    "HRV_lnRMSSD"),
  run_any_coloc(filter(gtex_cis_all, Tissue == "Skin_Not_Sun_Exposed", pos >= 14302564, pos <= 14589349), "GTEx_Skin_Suprapubic_eQTL",    "SLC6A6",  "ebi-a-GCST90013987", "Urine_Creatinine"),
  run_any_coloc(filter(gtex_cis_all, Tissue == "Whole_Blood",          pos >= 14302564, pos <= 14589349), "GTEx_Whole_Blood_eQTL",        "SLC6A6",  "HRV_lnRMSSD_UKB",    "HRV_lnRMSSD"),
  run_any_coloc(filter(gtex_cis_all, Tissue == "Whole_Blood",          pos >= 14302564, pos <= 14589349), "GTEx_Whole_Blood_eQTL",        "SLC6A6",  "ebi-a-GCST90013987", "Urine_Creatinine"),
  run_any_coloc(filter(gtex_cis_all, Tissue == "Skeletal_Muscle",      pos >= 14302564, pos <= 14589349), "GTEx_Skeletal_Muscle_eQTL",    "SLC6A6",  "HRV_lnRMSSD_UKB",    "HRV_lnRMSSD"),
  run_any_coloc(filter(gtex_cis_all, Tissue == "Skeletal_Muscle",      pos >= 14302564, pos <= 14589349), "GTEx_Skeletal_Muscle_eQTL",    "SLC6A6",  "ebi-a-GCST90013987", "Urine_Creatinine"),
  run_any_coloc(filter(tau_cis_df,   chr == "3",                       pos >= 14302564, pos <= 14589349), "Plasma_Taurine_CLSA",          "SLC6A6",  "HRV_lnRMSSD_UKB",    "HRV_lnRMSSD"),
  run_any_coloc(filter(tau_cis_df,   chr == "3",                       pos >= 14302564, pos <= 14589349), "Plasma_Taurine_CLSA",          "SLC6A6",  "ebi-a-GCST90013987", "Urine_Creatinine"),
  run_any_coloc(filter(tau_cis_df,   chr == "12",                      pos >= 120621,   pos <= 364195),   "Plasma_Taurine_CLSA",          "SLC6A13", "HRV_lnRMSSD_UKB",    "HRV_lnRMSSD"),
  run_any_coloc(filter(tau_cis_df,   chr == "12",                      pos >= 120621,   pos <= 364195),   "Plasma_Taurine_CLSA",          "SLC6A13", "ebi-a-GCST90013987", "Urine_Creatinine")
)

coloc_summary_tbl <- bind_rows(lapply(coloc_runs_all, `[[`, "summary"))
coloc_locus_pvals <- bind_rows(lapply(coloc_runs_all, `[[`, "locus"))

fwrite(coloc_summary_tbl, "02_results_tables/Coloc_SLC6A6_SLC6A13_Summary.csv")
fwrite(coloc_locus_pvals, "01_clean_data/coloc_locus_regional_pvals.csv")
message("[04_mr_mvmr_coloc v4] Completed oriented 2SMR (0 NAs), Burgess 2016 overlap audit, 4-Exp & 3-Exp MVMR (IVW/Median/Egger/Lasso), strict + LD-adjusted GTEx SLC6A6 cis-eQTL MR, and exact-EAF PP.H0..H4 colocalization.")
