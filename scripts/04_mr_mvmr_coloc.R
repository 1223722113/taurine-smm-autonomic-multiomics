# ==============================================================================
# Script: 04_mr_mvmr_coloc.R (v2 Audited - Dual OpenGWAS / Zero-Token EBI FTP)
# Purpose: Stage 3 - Two-Sample MR (Non-UKB Taurine -> HRV/HRR & Urinary Solutes),
#          Multivariable MR (ALM + BMI + eGFR -> Urinary Solutes/USG),
#          and cis-MR / Bayesian Colocalization at SLC6A6 & SLC6A13 (+/- 100 kb)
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

options(timeout = 3600)

# Free large Stage 02/03 transcriptome matrices from RAM before GWAS & PLINK LD clumping
rm(list = intersect(ls(), c("combat_bundle", "skm_combat_mat", "skm_raw_mat", "skm_mat", "skm_acute_mat", "bld_mat", "obj_107934", "obj_120862", "obj_28422", "obj_117070", "cohort_objs", "skm_objs", "fit_limma", "tt_acute", "gsea_go", "gsea_react")))
invisible(gc())

# ==============================================================================
# 1. VERIFIED NHGRI-EBI GWAS CATALOG & OPENGWAS SOURCE CONFIGURATION
# ==============================================================================
# Verified Accessions & Harmonised GRCh38 / GRCh37 Summary Statistics:
#   - Circulating Taurine (Non-UKB Primary 1): Chen et al. 2023 Nat Genet CLSA EUR (GCST90200420, N = 8,219, GRCh38)
#   - Circulating Taurine (Non-UKB Primary 2): Zhou et al. 2026 Funct Integr Genomics 5-Cohort Meta (N = 36,490)
#   - HRV (lnRMSSD):                           Tegegne et al. 2023 Commun Biol UKB EUR (GCST90281263, N = 46,075, PMID 37803156)
#   - HRV (lnSDNN):                            Tegegne et al. 2023 Commun Biol UKB EUR (GCST90281265, N = 46,075, PMID 37803156)
#   - HRV Replication (pvRSA/HF):              Nolte et al. 2017 Nat Commun VgHRV (GCST004732, N = 53,174, PMID 28613276)
#   - Post-Exercise Heart Rate Recovery:       Verweij et al. 2018 Nat Commun UKB (GCST005848, N = 58,818, PMID 29497042)
#   - Appendicular Lean Mass (SMM proxy):      Pei et al. 2020 Commun Biol UKB (ebi-a-GCST90000025 / GCST90000025, N = 450,243)
#   - Urinary Creatinine (enzymatic):          UKB OpenGWAS / EBI (ebi-a-GCST90013987 / GCST90013987, N = 396,837)
#   - Urinary Potassium:                       UKB OpenGWAS / EBI (ebi-a-GCST90013988 / GCST90013988, N = 395,995)
#   - Urinary Sodium:                          UKB OpenGWAS / EBI (ebi-a-GCST90013989 / GCST90013989, N = 396,020)
#   - BMI (adiposity covariate):               Yengo et al. 2018 GIANT+UKB (ieu-b-40 / GCST006900, N = 681,275)
#   - eGFR (non-UKB CKDGen renal covariate):   Wuttke et al. 2019 Nat Genet (ebi-a-GCST008059 / GCST008059, N = 567,460)

opengwas_known_n <- c(
  "ebi-a-GCST90000025" = 450243,
  "ebi-a-GCST90013987" = 396837,
  "ebi-a-GCST90013988" = 395995,
  "ebi-a-GCST90013989" = 396020,
  "ebi-a-GCST90014001" = 389678,
  "ebi-a-GCST008059"   = 567460,
  "ieu-b-40"           = 681275
)

gwas_ftp_config <- tibble(
  Trait_Key    = c(
    "Taurine_CLSA", "Taurine_Meta5",
    "HRV_lnRMSSD_UKB", "HRV_lnSDNN_UKB", "HRV_pvRSA_VgHRV", "HRR60_UKB",
    "ebi-a-GCST90000025", "ebi-a-GCST90013987", "ebi-a-GCST90013988", "ebi-a-GCST90013989",
    "ieu-b-40", "ebi-a-GCST008059"
  ),
  Genome_Build = c(
    "GRCh38", "GRCh37",
    "GRCh38", "GRCh38", "GRCh38", "GRCh38",
    "GRCh38", "GRCh38", "GRCh38", "GRCh38",
    "GRCh37", "GRCh37"
  ),
  Local_File   = file.path("00_raw_data/gwas_sumstats", c(
    "GCST90200420_Taurine_CLSA.h.tsv.gz",
    "Zhou2026_Taurine_5Cohort_EUR_Meta.tsv.gz",
    "GCST90281263_Tegegne2023_UKB_lnRMSSD.h.tsv.gz",
    "GCST90281265_Tegegne2023_UKB_lnSDNN.h.tsv.gz",
    "GCST004732_Nolte2017_VgHRV_pvRSA_HF.h.tsv.gz",
    "GCST005848_Verweij2018_UKB_HRR.h.tsv.gz",
    "GCST90000025_Pei2020_ALM.h.tsv.gz",
    "GCST90013987_UKB_Urine_Creatinine.h.tsv.gz",
    "GCST90013988_UKB_Urine_Potassium.h.tsv.gz",
    "GCST90013989_UKB_Urine_Sodium.h.tsv.gz",
    "GCST006900_Yengo2018_BMI.txt.gz",
    "GCST008059_Wuttke2019_eGFR.txt.gz"
  )),
  FTP_URL      = c(
    "https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90200001-GCST90201000/GCST90200420/harmonised/GCST90200420.h.tsv.gz",
    "LOCAL_SUPPLEMENT_ZHOU2026_PMID_42834262",
    "https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90281001-GCST90282000/GCST90281263/harmonised/GCST90281263.h.tsv.gz",
    "https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90281001-GCST90282000/GCST90281265/harmonised/GCST90281265.h.tsv.gz",
    "https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST004001-GCST005000/GCST004732/harmonised/28613276-GCST004732-EFO_0008003.h.tsv.gz",
    "https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST005001-GCST006000/GCST005848/harmonised/29497042-GCST005848-EFO_0009185.h.tsv.gz",
    "https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90000001-GCST90001000/GCST90000025/harmonised/33097823-GCST90000025-EFO_0004980.h.tsv.gz",
    "https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90013001-GCST90014000/GCST90013987/harmonised/34017140-GCST90013987-EFO_0007934.h.tsv.gz",
    "https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90013001-GCST90014000/GCST90013988/harmonised/34017140-GCST90013988-EFO_0010952.h.tsv.gz",
    "https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90013001-GCST90014000/GCST90013989/harmonised/34017140-GCST90013989-EFO_0009282.h.tsv.gz",
    "https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST006001-GCST007000/GCST006900/Meta-analysis_Locke_et_al+UKBiobank_2018_UPDATED.txt.gz",
    "https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST008001-GCST009000/GCST008059/20171017_MW_eGFR_overall_EA_nstud42.dbgap.txt.gz"
  ),
  Sample_Size    = c(8219, 36490, 46075, 46075, 53174, 58818, 450243, 396837, 395995, 396020, 681275, 567460),
  Expected_Bytes = c(417800699, 0, 670079198, 669850564, 124306859, 729059666, 730546517, 461054867, 461010606, 461051855, 46754937, 192603042)
)
fwrite(gwas_ftp_config, "01_clean_data/GWAS_Source_Mapping_Config.csv")

# Exact Content-Length + BGZF-safe integrity check + dual-protocol (Anonymous FTP port 21 + HTTPS Range) Python downloader
invisible(unlink(list.files("00_raw_data/gwas_sumstats", pattern = "\\.aria2$", full.names = TRUE)))

py_dl_bin <- if (nzchar(Sys.which("python3"))) Sys.which("python3") else Sys.which("python")
dl_helper <- "scripts/helper_ebi_download.py"

is_valid_gz <- function(path_str, min_bytes = 4e7) file.exists(path_str) && file.info(path_str)$size >= min_bytes && (!nzchar(Sys.which("gzip")) || system2("gzip", c("-t", shQuote(path_str)), stdout = FALSE, stderr = FALSE) == 0)

download_gwas_cached <- function(url_str, dest_str, min_bytes = 4e7) if (grepl("^https?://.*\\.(t?gz)$", url_str) && !is_valid_gz(dest_str, min_bytes)) local(
  expr = system2(py_dl_bin, c(shQuote(dl_helper), "--url", shQuote(url_str), "--output", shQuote(dest_str), "--min-bytes", sprintf("%.0f", min_bytes)), stdout = TRUE, stderr = TRUE) |>
    (function(dl_logs) list(
      m   = if (length(dl_logs) > 0) message(paste(dl_logs, collapse = "\n")) else NULL,
      chk = if (!is_valid_gz(dest_str, min_bytes)) stop("Failed to download complete gzip archive (expected >= ", sprintf("%.0f", min_bytes), " bytes): ", url_str) else NULL,
      slp = Sys.sleep(2)
    ))()
)

ensure_trait_downloaded <- function(tkey) local(
  expr = gwas_ftp_config |> filter(Trait_Key == tkey) |>
    (function(cfg) if (nrow(cfg) > 0) download_gwas_cached(cfg$FTP_URL[1], cfg$Local_File[1], pmax(4e7, cfg$Expected_Bytes[1] * 0.99)))()
)

# Check whether OpenGWAS JWT API is configured and operational; otherwise prepare local 1000G EUR PLINK LD panel
has_opengwas_jwt <- nzchar(Sys.getenv("OPENGWAS_JWT"))
use_opengwas_api <- if (!has_opengwas_jwt) FALSE else tryCatch(
  !inherits(ieugwasr::api_status(), "error") && nzchar(as.character(ieugwasr::user()$uid[1])),
  error = function(e) FALSE
)
message("[04_mr_mvmr_coloc v2] OpenGWAS API active = ", use_opengwas_api, " (fallback = EBI FTP + 1000G EUR PLINK).")

ld_dir     <- "00_raw_data/gwas_sumstats/1kg_eur"
ld_tgz     <- "00_raw_data/gwas_sumstats/1kg.v3.tgz"
dir.create(ld_dir, showWarnings = FALSE, recursive = TRUE)

if (!use_opengwas_api && length(list.files(ld_dir, pattern = "^EUR\\.bim$", recursive = TRUE)) == 0) download_gwas_cached("http://fileserve.mrcieu.ac.uk/ld/1kg.v3.tgz", ld_tgz, 1550000000)
if (!use_opengwas_api && length(list.files(ld_dir, pattern = "^EUR\\.bim$", recursive = TRUE)) == 0 && file.exists(ld_tgz)) untar(ld_tgz, exdir = ld_dir)

eur_bim_hit  <- list.files(ld_dir, pattern = "^EUR\\.bim$", recursive = TRUE, full.names = TRUE)[1]
ld_bfile     <- if (!is.na(eur_bim_hit)) sub("\\.bim$", "", eur_bim_hit) else file.path(ld_dir, "EUR")
if (!use_opengwas_api && !file.exists(paste0(ld_bfile, ".bed"))) stop("1000G EUR.bed missing after download/untar at: ", ld_bfile)
eur_ref_snps <- if (file.exists(paste0(ld_bfile, ".bim"))) fread(paste0(ld_bfile, ".bim"), header = FALSE, select = 2)[[1]] else character(0)

clump_exposure_smart <- function(exp_df, r2_val = 0.001, kb_val = 10000) if (nrow(exp_df) == 0) exp_df else if (use_opengwas_api) tryCatch(
  clump_data(exp_df, clump_kb = kb_val, clump_r2 = r2_val, pop = "EUR"),
  error = function(e) clump_exposure_local(exp_df, r2_val, kb_val)
) else clump_exposure_local(exp_df, r2_val, kb_val)

clump_exposure_local <- function(exp_df, r2_val = 0.001, kb_val = 10000) local(
  expr = (if (length(eur_ref_snps) > 0) filter(exp_df, SNP %in% eur_ref_snps) else exp_df) |>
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
# 2. LOW-MEMORY STREAMING GWAS PARSER (compatible with GWAS-SSF, harmonised, GCTA, METAL)
# ==============================================================================
py_bin <- if (nzchar(Sys.which("python3"))) Sys.which("python3") else Sys.which("python")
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

# Download primary non-UKB Taurine + HRV/HRR files upfront (and OpenGWAS fallback traits when running in zero-token EBI mode)
invisible(lapply(c("Taurine_CLSA", "HRV_lnRMSSD_UKB", "HRV_lnSDNN_UKB", "HRV_pvRSA_VgHRV", "HRR60_UKB"), ensure_trait_downloaded))
if (!use_opengwas_api) invisible(lapply(c("ebi-a-GCST90000025", "ebi-a-GCST90013987", "ebi-a-GCST90013988", "ebi-a-GCST90013989", "ieu-b-40", "ebi-a-GCST008059"), ensure_trait_downloaded))

# ==============================================================================
# 3. EXTRACT NON-UKB CIRCULATING TAURINE & UKB ALM (SMM) GENETIC INSTRUMENTS
# ==============================================================================
active_tau_key <- if (file.exists(gwas_ftp_config$Local_File[2])) "Taurine_Meta5" else "Taurine_CLSA"
tau_cfg <- gwas_ftp_config |> filter(Trait_Key == active_tau_key)

tau_cand <- stream_gwas_pval(active_tau_key, 1e-5, "Circulating_Taurine") |>
  mutate(
    R2     = ifelse(!is.na(eaf) & eaf > 0 & eaf < 1, (2 * eaf * (1 - eaf) * beta^2) / (2 * eaf * (1 - eaf) * beta^2 + 2 * eaf * (1 - eaf) * samplesize * se^2), (beta^2) / (beta^2 + samplesize * se^2)),
    F_stat = (R2 * (samplesize - 2)) / pmax(1 - R2, 1e-9)
  ) |>
  filter(F_stat > 10)

tau_gw <- tau_cand |>
  filter(pval < 5e-8) |>
  (function(d) if (nrow(d) == 0) tibble() else format_data(as.data.frame(d), type = "exposure", snp_col = "SNP", beta_col = "beta", se_col = "se", eaf_col = "eaf", effect_allele_col = "effect_allele", other_allele_col = "other_allele", pval_col = "pval", samplesize_col = "samplesize", phenotype_col = "Phenotype") |> clump_exposure_smart())()

tau_exp <- (if (nrow(tau_gw) >= 3) mutate(tau_gw, P_Threshold_Used = "5e-8") else tau_cand |>
  as.data.frame() |>
  format_data(type = "exposure", snp_col = "SNP", beta_col = "beta", se_col = "se", eaf_col = "eaf", effect_allele_col = "effect_allele", other_allele_col = "other_allele", pval_col = "pval", samplesize_col = "samplesize", phenotype_col = "Phenotype") |>
  clump_exposure_smart() |>
  mutate(P_Threshold_Used = "1e-5_Fgt10")) |>
  mutate(Exposure_Key = "Circulating_Taurine")

extract_alm_online_or_local <- function() if (use_opengwas_api) tryCatch(
  extract_instruments(outcomes = "ebi-a-GCST90000025", p1 = 5e-8, clump = TRUE, r2 = 0.001, kb = 10000),
  error = function(e) NULL
) else NULL

alm_raw_api <- extract_alm_online_or_local()
alm_exp <- (if (!is.null(alm_raw_api) && nrow(alm_raw_api) >= 10) alm_raw_api else stream_gwas_pval("ebi-a-GCST90000025", 5e-8, "ALM_SMM") |>
  as.data.frame() |>
  format_data(type = "exposure", snp_col = "SNP", beta_col = "beta", se_col = "se", eaf_col = "eaf", effect_allele_col = "effect_allele", other_allele_col = "other_allele", pval_col = "pval", samplesize_col = "samplesize", phenotype_col = "Phenotype") |>
  clump_exposure_smart()) |>
  mutate(
    samplesize.exposure = ifelse(is.na(samplesize.exposure), 450243, samplesize.exposure),
    F_stat              = (beta.exposure / se.exposure)^2,
    P_Threshold_Used    = "5e-8",
    Exposure_Key        = "ALM_SMM"
  ) |>
  filter(F_stat > 10)

# ==============================================================================
# 4. UNIFIED OUTCOME LOADER & UNIVARIABLE TWO-SAMPLE MR + SENSITIVITY SUITE
# ==============================================================================
load_outcome_local_ftp <- function(snps_vec, outcome_key, label_nm) stream_gwas_snps(outcome_key, snps_vec, label_nm) |>
  (function(sub_dt) if (nrow(sub_dt) == 0) tibble() else format_data(
    as.data.frame(sub_dt), type = "outcome", snp_col = "SNP", beta_col = "beta", se_col = "se",
    eaf_col = "eaf", effect_allele_col = "effect_allele", other_allele_col = "other_allele",
    pval_col = "pval", samplesize_col = "samplesize", phenotype_col = "Phenotype"
  ) |> mutate(outcome = label_nm))()

load_outcome_unified <- function(snps_vec, outcome_id_or_key, label_nm) if (use_opengwas_api && grepl("^ebi-|^ieu-", outcome_id_or_key)) local(
  expr = tryCatch(extract_outcome_data(snps = snps_vec, outcomes = outcome_id_or_key), error = function(e) NULL) |>
    (function(od) if (is.null(od) || nrow(od) == 0) load_outcome_local_ftp(snps_vec, outcome_id_or_key, label_nm) else od |>
      mutate(
        samplesize.outcome = ifelse(is.na(samplesize.outcome), unname(opengwas_known_n[outcome_id_or_key]), samplesize.outcome),
        outcome            = label_nm
      ))()
) else load_outcome_local_ftp(snps_vec, outcome_id_or_key, label_nm)

# If a legacy HapMap2 outcome lacks TOPMed lead SNPs (<3 overlap), select in-panel exposure tag SNPs before LD clumping
prepare_harmonised_pair <- function(exp_dat, exp_cand_pool, exp_key_str, out_key, out_label) local(
  expr = load_outcome_unified(exp_dat$SNP, out_key, out_label) |>
    (function(od1) if (nrow(od1) == 0) tibble() else harmonise_data(exposure_dat = exp_dat, outcome_dat = od1, action = 2) |> filter(mr_keep))() |>
    (function(h1) if (nrow(h1) >= 3 || is.null(exp_cand_pool) || nrow(exp_cand_pool) == 0) h1 else local(
      expr = load_outcome_unified(unique(exp_cand_pool$SNP), out_key, out_label) |>
        (function(od_pool) if (nrow(od_pool) < 3) h1 else exp_cand_pool |>
          filter(SNP %in% od_pool$SNP) |>
          as.data.frame() |>
          format_data(type = "exposure", snp_col = "SNP", beta_col = "beta", se_col = "se", eaf_col = "eaf", effect_allele_col = "effect_allele", other_allele_col = "other_allele", pval_col = "pval", samplesize_col = "samplesize", phenotype_col = "Phenotype") |>
          clump_exposure_smart() |>
          mutate(Exposure_Key = exp_key_str) |>
          (function(re_exp) if (nrow(re_exp) < 3) h1 else harmonise_data(exposure_dat = re_exp, outcome_dat = filter(od_pool, SNP %in% re_exp$SNP), action = 2) |> filter(mr_keep))())()
    ))()
)

run_full_2smr <- function(exp_dat, exp_cand_pool, exp_key_str, out_key, out_label) local(
  expr = prepare_harmonised_pair(exp_dat, exp_cand_pool, exp_key_str, out_key, out_label) |>
    (function(hdat) if (nrow(hdat) < 3) list(res = tibble(), dat = tibble()) else list(
      dat = hdat |> mutate(Exposure_Key = exp_key_str),
      res = mr(hdat, method_list = c("mr_ivw", "mr_weighted_median", "mr_egger_regression")) |>
        as_tibble() |>
        mutate(
          Exposure_Key    = exp_key_str,
          CI95_Low        = b - 1.96 * se,
          CI95_High       = b + 1.96 * se,
          Mean_F_Stat     = mean((hdat$beta.exposure / hdat$se.exposure)^2, na.rm = TRUE),
          Cochran_Q_P     = tryCatch(mr_heterogeneity(hdat)$Q_pval[mr_heterogeneity(hdat)$method == "Inverse variance weighted"][1], error = function(e) NA_real_),
          Egger_Int_P     = tryCatch(mr_pleiotropy_test(hdat)$pval[1], error = function(e) NA_real_),
          Steiger_Correct = tryCatch(directionality_test(hdat)$correct_causal_direction[1], error = function(e) NA),
          Steiger_P       = tryCatch(directionality_test(hdat)$steiger_pval[1], error = function(e) NA_real_),
          PRESSO_Global_P = if (nrow(hdat) >= 5) tryCatch(as.numeric(MRPRESSO::mr_presso(BetaOutcome = "beta.outcome", BetaExposure = "beta.exposure", SdOutcome = "se.outcome", SdExposure = "se.exposure", OUTLIERtest = TRUE, DISTORTIONtest = TRUE, data = as.data.frame(hdat), NbDistribution = 1500, SignifThreshold = 0.05)$`MR-PRESSO results`$`Global Test`$Pvalue), error = function(e) NA_real_) else NA_real_
        )
    ))()
)

outcome_targets_tau <- tibble(
  Key   = c("HRV_lnRMSSD_UKB", "HRV_lnSDNN_UKB", "HRV_pvRSA_VgHRV", "HRR60_UKB", "ebi-a-GCST90013987", "ebi-a-GCST90013989", "ebi-a-GCST90013988"),
  Label = c("HRV_lnRMSSD", "HRV_lnSDNN", "HRV_HF_pvRSA", "PostEx_HRR60", "Urine_Creatinine", "Urine_Sodium", "Urine_Potassium")
)

tau_mr_runs <- Map(function(k, l) run_full_2smr(tau_exp, tau_cand, "Circulating_Taurine", k, l), outcome_targets_tau$Key, outcome_targets_tau$Label)
alm_mr_runs <- Map(function(k, l) run_full_2smr(alm_exp, NULL, "ALM_SMM", k, l), c("ebi-a-GCST90013987", "ebi-a-GCST90013989", "ebi-a-GCST90013988"), c("Urine_Creatinine", "Urine_Sodium", "Urine_Potassium"))

univar_mr_table <- bind_rows(
  bind_rows(lapply(tau_mr_runs, `[[`, "res")),
  bind_rows(lapply(alm_mr_runs, `[[`, "res"))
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
invisible(gc())

# ==============================================================================
# 5. MULTIVARIABLE MR (MVMR): ALM + BMI + Non-UKB eGFR -> URINARY SOLUTES
# ==============================================================================
mvmr_id_map <- c("ebi-a-GCST90000025" = "ALM_SMM", "ieu-b-40" = "BMI", "ebi-a-GCST008059" = "eGFR")

build_mvmr_exposures_local <- function() local(
  expr = list(
    alm  = stream_gwas_pval("ebi-a-GCST90000025", 5e-8, "ALM_SMM"),
    bmi  = stream_gwas_pval("ieu-b-40",           5e-8, "BMI"),
    egfr = stream_gwas_pval("ebi-a-GCST008059",   5e-8, "eGFR")
  ) |>
    (function(gw_list) bind_rows(gw_list) |>
      arrange(pval) |>
      distinct(SNP, .keep_all = TRUE) |>
      mutate(Phenotype = "MVMR_UNION") |>
      as.data.frame() |>
      format_data(type = "exposure", snp_col = "SNP", beta_col = "beta", se_col = "se", eaf_col = "eaf", effect_allele_col = "effect_allele", other_allele_col = "other_allele", pval_col = "pval", samplesize_col = "samplesize", phenotype_col = "Phenotype") |>
      clump_exposure_smart() |>
      pull(SNP))() |>
    (function(union_snps) bind_rows(
      stream_gwas_snps("ebi-a-GCST90000025", union_snps, "ALM_SMM") |> as.data.frame() |> format_data(type = "exposure", snp_col = "SNP", beta_col = "beta", se_col = "se", eaf_col = "eaf", effect_allele_col = "effect_allele", other_allele_col = "other_allele", pval_col = "pval", samplesize_col = "samplesize", phenotype_col = "Phenotype") |> mutate(id.exposure = "ebi-a-GCST90000025", exposure = "ALM_SMM"),
      stream_gwas_snps("ieu-b-40",           union_snps, "BMI")     |> as.data.frame() |> format_data(type = "exposure", snp_col = "SNP", beta_col = "beta", se_col = "se", eaf_col = "eaf", effect_allele_col = "effect_allele", other_allele_col = "other_allele", pval_col = "pval", samplesize_col = "samplesize", phenotype_col = "Phenotype") |> mutate(id.exposure = "ieu-b-40",           exposure = "BMI"),
      stream_gwas_snps("ebi-a-GCST008059",   union_snps, "eGFR")    |> as.data.frame() |> format_data(type = "exposure", snp_col = "SNP", beta_col = "beta", se_col = "se", eaf_col = "eaf", effect_allele_col = "effect_allele", other_allele_col = "other_allele", pval_col = "pval", samplesize_col = "samplesize", phenotype_col = "Phenotype") |> mutate(id.exposure = "ebi-a-GCST008059",   exposure = "eGFR")
    ))()
)

mvmr_exp_api <- if (use_opengwas_api) tryCatch(mv_extract_exposures(id_exposure = names(mvmr_id_map), clump_r2 = 0.001, clump_kb = 10000, pval_threshold = 5e-8), error = function(e) NULL) else NULL
mvmr_exp_dat <- if (!is.null(mvmr_exp_api) && nrow(mvmr_exp_api) >= 30) mvmr_exp_api else build_mvmr_exposures_local()

run_one_mvmr <- function(out_id, out_name) local(
  expr = load_outcome_unified(unique(mvmr_exp_dat$SNP), out_id, out_name) |>
    (function(mv_out) mv_harmonise_data(exposure_dat = mvmr_exp_dat, outcome_dat = mv_out))() |>
    (function(mvh) list(
      col_ids = colnames(mvh$exposure_beta),
      f_mvmr  = MVMR::format_mvmr(BXGs = mvh$exposure_beta, BYG = mvh$outcome_beta, seBXGs = mvh$exposure_se, seBYG = mvh$outcome_se, RSID = rownames(mvh$exposure_beta))
    ))() |>
    (function(st) as.data.frame(MVMR::ivw_mvmr(r_input = st$f_mvmr)) |>
      tibble::rownames_to_column("MVMR_Row") |>
      mutate(
        Exposure_ID   = st$col_ids,
        Exposure_Key  = unname(mvmr_id_map[st$col_ids]),
        Outcome       = out_name,
        Conditional_F = as.numeric(MVMR::strength_mvmr(r_input = st$f_mvmr, gencov = 0)[1, ]),
        MVMR_Q_Pval   = tryCatch(as.numeric(MVMR::pleiotropy_mvmr(r_input = st$f_mvmr, gencov = 0)$Qpval), error = function(e) NA_real_)
      ))()
)

mvmr_results <- bind_rows(
  run_one_mvmr("ebi-a-GCST90013987", "Urine_Creatinine"),
  run_one_mvmr("ebi-a-GCST90013989", "Urine_Sodium"),
  run_one_mvmr("ebi-a-GCST90013988", "Urine_Potassium")
) |>
  rename(Beta_MVMR = Estimate, SE_MVMR = `Std. Error`, t_val = `t value`, P_Value = `Pr(>|t|)`) |>
  mutate(CI95_Low = Beta_MVMR - 1.96 * SE_MVMR, CI95_High = Beta_MVMR + 1.96 * SE_MVMR)

fwrite(mvmr_results, "02_results_tables/MVMR_SMM_UrinarySolutes_Results.csv")
invisible(gc())

# ==============================================================================
# 6. DUAL-BUILD (GRCh38 & GRCh37) cis-LOCUS BAYESIAN COLOCALIZATION (+/- 100 kb)
#    SLC6A6  (ENSG00000131389): GRCh38 chr3:14,402,564-14,489,349 | GRCh37 chr3:14,444,076-14,530,857
#    SLC6A13 (ENSG00000010379): GRCh38 chr12:220,621-264,195      | GRCh37 chr12:329,787-373,361
# ==============================================================================
loci_windows <- if (tau_cfg$Genome_Build == "GRCh38") tibble(
  Gene  = c("SLC6A6", "SLC6A13"),
  Chr   = c("3", "12"),
  Start = c(14302564, 120621),
  End   = c(14589349, 364195)
) else tibble(
  Gene  = c("SLC6A6", "SLC6A13"),
  Chr   = c("3", "12"),
  Start = c(14344076, 229787),
  End   = c(14630857, 473361)
)

region_arg_str <- paste(sprintf("%s:%d:%d", loci_windows$Chr, loci_windows$Start, loci_windows$End), collapse = ",")
tau_cis_df <- stream_gwas_windows(active_tau_key, region_arg_str, "Circulating_Taurine")

run_locus_coloc <- function(gene_sym, chr_str, pos_start, pos_end, out_key, out_lbl) local(
  expr = tau_cis_df |>
    filter(chr == chr_str, pos >= pos_start, pos <= pos_end) |>
    distinct(SNP, .keep_all = TRUE) |>
    (function(reg_exp) if (nrow(reg_exp) < 15) list(summary = tibble(), locus = tibble()) else load_outcome_unified(reg_exp$SNP, out_key, out_lbl) |>
      (function(reg_out) if (nrow(reg_out) < 15) list(summary = tibble(), locus = tibble()) else inner_join(reg_exp, reg_out, by = "SNP") |>
        distinct(SNP, .keep_all = TRUE) |>
        mutate(
          eaf_merged = ifelse(!is.na(eaf) & eaf > 0.01 & eaf < 0.99 & eaf != 0.25, eaf, ifelse(!is.na(eaf.outcome) & eaf.outcome > 0.01 & eaf.outcome < 0.99, eaf.outcome, 0.25)),
          maf_use    = pmin(eaf_merged, 1 - eaf_merged)
        ) |>
        filter(!is.na(se.outcome), se.outcome > 0, !is.na(samplesize.outcome), maf_use > 0.01) |>
        (function(m) if (nrow(m) < 15) list(summary = tibble(), locus = tibble()) else list(
          locus   = m |> transmute(Locus_Gene = gene_sym, Outcome = out_lbl, SNP, chr, pos, P_Exposure = pval, P_Outcome = pval.outcome),
          summary = suppressWarnings(coloc::coloc.abf(
            dataset1 = list(snp = m$SNP, beta = m$beta, varbeta = m$se^2, N = m$samplesize[1], MAF = m$maf_use, type = "quant"),
            dataset2 = list(snp = m$SNP, beta = m$beta.outcome, varbeta = m$se.outcome^2, N = m$samplesize.outcome[1], MAF = m$maf_use, type = "quant")
          ))$summary |>
            (function(s) tibble(Locus_Gene = gene_sym, Genome_Build = tau_cfg$Genome_Build, Outcome = out_lbl, N_SNPs = as.integer(s["nsnps"]), PP_H0 = s["PP.H0.abf"], PP_H1 = s["PP.H1.abf"], PP_H2 = s["PP.H2.abf"], PP_H3 = s["PP.H3.abf"], PP_H4 = s["PP.H4.abf"], Lead_SNP = m$SNP[which.min(m$pval)]))()
        ))())())()
)

coloc_grid <- expand_grid(Locus_Idx = 1:2, Out_Key = c("HRV_lnRMSSD_UKB", "ebi-a-GCST90013987")) |>
  mutate(Out_Lbl = ifelse(Out_Key == "HRV_lnRMSSD_UKB", "HRV_lnRMSSD", "Urine_Creatinine"))

coloc_runs <- pmap(list(
  loci_windows$Gene[coloc_grid$Locus_Idx],
  loci_windows$Chr[coloc_grid$Locus_Idx],
  loci_windows$Start[coloc_grid$Locus_Idx],
  loci_windows$End[coloc_grid$Locus_Idx],
  coloc_grid$Out_Key,
  coloc_grid$Out_Lbl
), run_locus_coloc)

coloc_summary_tbl <- bind_rows(lapply(coloc_runs, `[[`, "summary"))
coloc_locus_pvals <- bind_rows(lapply(coloc_runs, `[[`, "locus"))

fwrite(coloc_summary_tbl, "02_results_tables/Coloc_SLC6A6_SLC6A13_Summary.csv")
fwrite(coloc_locus_pvals, "01_clean_data/coloc_locus_regional_pvals.csv")
message("[04_mr_mvmr_coloc v2] Completed Two-Sample MR, MVMR, and dual-build SLC6A6/SLC6A13 colocalization.")
