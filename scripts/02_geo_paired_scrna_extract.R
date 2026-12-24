# ==============================================================================
# Script: 02_geo_paired_scrna_extract.R (v3 Peer-Review Audited)
# Purpose: Stage 1B - Audited NCBI GEO paired human exercise cohorts (fixing
#          GSE117070 -> Vastus Lateralis HERITAGE 20-wk AE; separating GSE107934
#          AE vs RE and 1h vs 4h; restricting GSE120862 to exercised leg Ex;
#          restricting GSE28422 to Young 18-30 yr Resistance comparator with exact
#          CEL subject pairing; adding genuine paired human circulating leukocyte/
#          PBMC endurance cohorts GSE28498 & GSE111552 without cross-platform
#          ComBat distortion) + Genuine 4-Organ Human scRNA-seq/snRNA-seq Seurat v5
# Style: Flat linear execution (ZERO curly braces)
# ==============================================================================

suppressPackageStartupMessages(library(tidyverse))
suppressPackageStartupMessages(library(data.table))
suppressPackageStartupMessages(library(rentrez))
suppressPackageStartupMessages(library(GEOquery))
suppressPackageStartupMessages(library(Biobase))
suppressPackageStartupMessages(library(edgeR))
suppressPackageStartupMessages(library(limma))
suppressPackageStartupMessages(library(org.Hs.eg.db))
suppressPackageStartupMessages(library(AnnotationDbi))
suppressPackageStartupMessages(library(Matrix))
suppressPackageStartupMessages(library(Seurat))

# Prevent Bioconductor AnnotationDbi / S4Vectors / Biobase from masking dplyr verbs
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
gene_panel <- fread("01_clean_data/locked_21gene_panel.csv")

# ==============================================================================
# 1. AUTOMATED NCBI GEO SEARCH AUDIT & VERIFIED COHORT REGISTRY
# ==============================================================================
query_skm <- '("skeletal muscle"[Title/Abstract] OR "vastus lateralis"[Title/Abstract]) AND ("acute exercise"[Title/Abstract] OR "endurance training"[Title/Abstract]) AND "Homo sapiens"[Organism] AND ("Expression profiling by high throughput sequencing"[DataSet Type] OR "Expression profiling by array"[DataSet Type])'
query_bld <- '("whole blood"[Title/Abstract] OR "white blood cells"[Title/Abstract] OR "PBMC"[Title/Abstract]) AND ("acute exercise"[Title/Abstract] OR "endurance training"[Title/Abstract] OR "treadmill"[Title/Abstract]) AND "Homo sapiens"[Organism] AND ("Expression profiling by high throughput sequencing"[DataSet Type] OR "Expression profiling by array"[DataSet Type])'

res_skm <- tryCatch(entrez_search(db = "gds", term = query_skm, retmax = 80), error = function(e) list(ids = character(0)))
res_bld <- tryCatch(entrez_search(db = "gds", term = query_bld, retmax = 80), error = function(e) list(ids = character(0)))
all_gds_ids <- unique(c(res_skm$ids, res_bld$ids))

extract_gds_row <- function(s) tibble(Accession = s$accession, Title = s$title, N_Samples = as.integer(s$n_samples), Platform = paste(s$gpl, collapse = ";"), PubMed_ID = paste(s$pubmedids, collapse = ";"))
gds_summaries <- if (length(all_gds_ids) > 0) tryCatch(entrez_summary(db = "gds", id = head(all_gds_ids, 60)), error = function(e) list()) else list()
audit_tbl <- if (length(gds_summaries) > 0) bind_rows(lapply(gds_summaries, extract_gds_row)) |> filter(grepl("^GSE", Accession), N_Samples >= 12) |> arrange(desc(N_Samples)) else tibble(Accession = character(0), Title = character(0), N_Samples = integer(0), Platform = character(0), PubMed_ID = character(0))
fwrite(audit_tbl, "02_results_tables/GEO_Automated_Search_Audit.csv")

cohort_registry <- tibble(
  GSE_ID             = c("GSE107934", "GSE120862", "GSE117070", "GSE28422", "GSE28498", "GSE111552"),
  Reference          = c("Dickinson et al., 2018 (J Appl Physiol)", "Popov et al., 2019 (AJP Endocrinol Metab)", "HERITAGE Family Study (Clarke et al., 2019)", "Raue et al., 2012 (J Appl Physiol)", "Buttner/Sakamoto WBC Exercise Study", "Tonevitsky/PBMC Endurance Training Study"),
  Tissue             = c("Vastus_Lateralis", "Vastus_Lateralis", "Vastus_Lateralis", "Vastus_Lateralis", "Circulating_Leukocytes", "Circulating_Leukocytes"),
  Platform           = c("Illumina_HiSeq_GRCh38_RNAseq", "Illumina_HiSeq_GRCh38_RNAseq", "Affymetrix_HG_U133_Plus_2_GPL570", "Affymetrix_HG_U133_Plus_2_GPL570", "Affymetrix_HuGene_1_0_ST_GPL6244", "Affymetrix_HTA_2_0_GPL17586"),
  Primary_Modality   = c("Aerobic_vs_Resistance_Crossover", "Aerobic_1Leg_Acute_and_8wk_Endurance", "Chronic_20wk_Endurance_HERITAGE", "Resistance_Young_18to30yr_Comparator", "Acute_Treadmill_Endurance_WBC", "Chronic_Endurance_Training_PBMC"),
  Hygiene_Exclusion  = c("Separated AE vs RE arms & 1h vs 4h biopsies", "Excluded non-exercised control leg (NE) & trained-acute bouts", "Corrected tissue to Vastus Lateralis (not Whole Blood)", "Excluded octogenarian Old (>=80 yr) arm; isolated Resistance comparator", "Retained exact 1:1 paired t0 vs t1 athlete WBC samples", "Retained exact 1:1 paired Pa baseline vs Pb post-training PBMCs")
)
fwrite(cohort_registry, "01_clean_data/GEO_Included_Cohorts_Registry.csv")

# ==============================================================================
# 2. PLATFORM-NATIVE LOADERS WITH BIOCONDUCTOR CHIP-DB ANNOTATION FALLBACKS
# ==============================================================================
fetch_ncbi_counts_url <- function(gse) paste0("https://www.ncbi.nlm.nih.gov/geo/download/?type=rnaseq_counts&acc=", gse, "&format=file&file=", gse, "_raw_counts_GRCh38.p13_NCBI.tsv.gz")

download_file_robust <- function(url_str, dest_str, min_b = 1000) if (!file.exists(dest_str) || file.info(dest_str)$size < min_b) tryCatch(
  download.file(url_str, dest_str, mode = "wb", quiet = FALSE),
  error = function(e) system2("curl", c("-L", "--retry", "5", "--retry-delay", "5", "-o", shQuote(dest_str), shQuote(url_str)))
)

# Union-align a list of sparse gene x cell matrices onto a shared gene index (missing genes = 0),
# prefixing barcodes with S<k>_ so cells from different samples/datasets never collide
align_sparse_union <- function(mat_list) local(
  expr = sort(unique(unlist(lapply(mat_list, rownames)))) |>
    (function(all_genes) do.call(cbind, Map(function(m, k) as(m, "TsparseMatrix") |>
      (function(tm) Matrix::sparseMatrix(
        i        = match(rownames(m), all_genes)[tm@i + 1L],
        j        = tm@j + 1L,
        x        = as.numeric(tm@x),
        dims     = c(length(all_genes), ncol(m)),
        dimnames = list(all_genes, paste0("S", k, "_", colnames(m)))
      ))(), mat_list, seq_along(mat_list))))()
)

invisible(lapply(c("GSE107934", "GSE120862"), function(g) download_file_robust(fetch_ncbi_counts_url(g), file.path("00_raw_data/geo_bulk", paste0(g, "_raw_counts.tsv.gz")), 50000)))

call_getgeo_list_compat <- function(gse, want_annot) if ("returnType" %in% names(formals(GEOquery::getGEO))) GEOquery::getGEO(gse, destdir = "00_raw_data/geo_bulk", GSEMatrix = TRUE, AnnotGPL = want_annot, returnType = "ExpressionSet") else GEOquery::getGEO(gse, destdir = "00_raw_data/geo_bulk", GSEMatrix = TRUE, AnnotGPL = want_annot)

get_eset_list_safe <- function(gse, want_annot = TRUE) tryCatch(call_getgeo_list_compat(gse, want_annot), error = function(e) call_getgeo_list_compat(gse, FALSE))

get_eset_safe <- function(gse, want_annot = TRUE) get_eset_list_safe(gse, want_annot)[[1]]

get_merged_pdata_safe <- function(gse) local(
  expr = get_eset_list_safe(gse, want_annot = FALSE) |>
    (function(es_list) bind_rows(lapply(es_list, function(es) as.data.frame(Biobase::pData(es)) |> tibble::rownames_to_column("GSM_ID"))) |>
      distinct(GSM_ID, .keep_all = TRUE) |>
      tibble::column_to_rownames("GSM_ID"))()
)

map_probes_via_bioc <- function(probe_ids, gpl_id) if (toupper(gpl_id) == "GPL6244" && requireNamespace("hugene10sttranscriptcluster.db", quietly = TRUE)) tryCatch(
  unname(AnnotationDbi::mapIds(hugene10sttranscriptcluster.db::hugene10sttranscriptcluster.db, keys = as.character(probe_ids), column = "SYMBOL", keytype = "PROBEID", multiVals = "first")),
  error = function(e) rep(NA_character_, length(probe_ids))
) else if (toupper(gpl_id) == "GPL17586" && requireNamespace("hta20transcriptcluster.db", quietly = TRUE)) tryCatch(
  unname(AnnotationDbi::mapIds(hta20transcriptcluster.db::hta20transcriptcluster.db, keys = as.character(probe_ids), column = "SYMBOL", keytype = "PROBEID", multiVals = "first")),
  error = function(e) rep(NA_character_, length(probe_ids))
) else rep(NA_character_, length(probe_ids))

find_symbol_col <- function(fdat) grep("^(Gene symbol|Gene Symbol|Symbol|GENE_SYMBOL|gene_assignment)$", colnames(fdat), ignore.case = TRUE, value = TRUE)[1]

extract_symbol_vec <- function(fdat, probe_ids, gpl_id = "") local(
  expr = find_symbol_col(fdat) |>
    (function(scol) if (!is.na(scol) && tolower(scol) == "gene_assignment") str_trim(sapply(strsplit(as.character(fdat[[scol]]), "//"), function(x) if (length(x) >= 2) x[2] else NA_character_)) else if (!is.na(scol)) sub("[[:space:]]*///.*", "", trimws(as.character(fdat[[scol]]))) else rep(NA_character_, length(probe_ids)))() |>
    (function(sym1) ifelse(is.na(sym1) | sym1 == "" | sym1 == "---", map_probes_via_bioc(probe_ids, gpl_id), sym1))()
)

load_array_native <- function(gse, tissue_lbl) local(
  expr = get_eset_safe(gse, want_annot = TRUE) |>
    (function(eset) local(
      expr = Biobase::exprs(eset) |>
        (function(emat) list(
          GSE_ID   = gse,
          Tissue   = tissue_lbl,
          Platform = annotation(eset),
          Pheno    = Biobase::pData(eset),
          Expr     = data.frame(
            SYMBOL   = extract_symbol_vec(Biobase::fData(eset), rownames(emat), annotation(eset)),
            MeanExpr = rowMeans(emat, na.rm = TRUE),
            (if (quantile(emat, 0.99, na.rm = TRUE) > 35) log2(pmax(emat, 0) + 1) else emat),
            check.names = FALSE
          ) |>
            dplyr::filter(!is.na(SYMBOL), SYMBOL != "", SYMBOL != "---") |>
            dplyr::arrange(dplyr::desc(MeanExpr)) |>
            dplyr::distinct(SYMBOL, .keep_all = TRUE) |>
            dplyr::select(-MeanExpr) |>
            tibble::remove_rownames() |>
            tibble::column_to_rownames("SYMBOL") |>
            as.matrix()
        ))()
    ))()
)

load_rnaseq_native <- function(gse, tissue_lbl) local(
  expr = file.path("00_raw_data/geo_bulk", paste0(gse, "_raw_counts.tsv.gz")) |>
    (function(cpath) if (!file.exists(cpath) || file.info(cpath)$size < 1000) load_array_native(gse, tissue_lbl) else local(
      expr = data.table::fread(cpath) |>
        as.data.frame() |>
        (function(df) tibble::column_to_rownames(df, var = colnames(df)[1]))() |>
        as.matrix() |>
        (function(mat) edgeR::cpm(edgeR::calcNormFactors(edgeR::DGEList(counts = mat)), log = TRUE, prior.count = 1))() |>
        (function(lmat) data.frame(
          SYMBOL   = unname(AnnotationDbi::mapIds(org.Hs.eg.db, keys = as.character(rownames(lmat)), column = "SYMBOL", keytype = "ENTREZID", multiVals = "first")),
          MeanExpr = rowMeans(lmat, na.rm = TRUE),
          lmat,
          check.names = FALSE
        ))() |>
        dplyr::filter(!is.na(SYMBOL), SYMBOL != "") |>
        dplyr::arrange(dplyr::desc(MeanExpr)) |>
        dplyr::distinct(SYMBOL, .keep_all = TRUE) |>
        dplyr::select(-MeanExpr) |>
        tibble::remove_rownames() |>
        tibble::column_to_rownames("SYMBOL") |>
        as.matrix() |>
        (function(smat) list(GSE_ID = gse, Tissue = tissue_lbl, Platform = "Illumina_GRCh38_TMM_log2CPM", Pheno = get_merged_pdata_safe(gse), Expr = smat))()
    ))()
)

# Skip re-parsing 6 bulk cohorts if clean native bundle & characteristics table are already cached on disk
bulk_already_cached <- all(file.exists(c(
  "01_clean_data/geo_cohort_matrices_list.rds",
  "01_clean_data/geo_harmonized_sample_metadata.csv",
  "02_results_tables/Table_GEO_Cohort_Characteristics.csv",
  "01_clean_data/geo_paired_target_long.csv"
)))

if (!bulk_already_cached) local(
  expr = list(
    r107934 = load_rnaseq_native("GSE107934", "Vastus_Lateralis"),
    r120862 = load_rnaseq_native("GSE120862", "Vastus_Lateralis"),
    r117070 = load_array_native("GSE117070",  "Vastus_Lateralis"),
    r28422  = load_array_native("GSE28422",   "Vastus_Lateralis"),
    r28498  = load_array_native("GSE28498",   "Circulating_Leukocytes"),
    r111552 = load_array_native("GSE111552",  "Circulating_Leukocytes")
  ) |>
    (function(ro) local(
      expr = list(
        get_txt = function(pheno_df) apply(
          pheno_df[, grep("^(title|description(\\.[0-9]+)?|source_name_ch1|characteristics_ch1(\\.[0-9]+)?|supplementary_file(\\.[0-9]+)?)$", colnames(pheno_df), value = TRUE), drop = FALSE],
          1, paste, collapse = " | "
        ),
        mk_pair = function(meta_df, pre_cond, post_cond, contrast_nm, modality_cls) inner_join(
          meta_df |> filter(Condition == pre_cond)  |> select(Subject_ID, Pre_Sample = Sample_ID),
          meta_df |> filter(Condition == post_cond) |> select(Subject_ID, Post_Sample = Sample_ID),
          by = "Subject_ID"
        ) |> distinct(Subject_ID, .keep_all = TRUE) |> mutate(Contrast = contrast_nm, Modality_Class = modality_cls),
        pk_obj = function(raw_obj, meta_df, pairs_df, mod_label) list(
          GSE_ID = raw_obj$GSE_ID, Tissue = raw_obj$Tissue, Platform = raw_obj$Platform, Modality = mod_label,
          Sample_Meta = meta_df, Pairs = pairs_df,
          Expr = raw_obj$Expr[, unique(c(pairs_df$Pre_Sample, pairs_df$Post_Sample)), drop = FALSE]
        )
      ) |>
        (function(fn) local(
          expr = list(
            m107 = tibble(Sample_ID = intersect(colnames(ro$r107934$Expr), rownames(ro$r107934$Pheno)), GSE_ID = "GSE107934", Tissue = "Vastus_Lateralis") |>
              mutate(Sample_Text = fn$get_txt(ro$r107934$Pheno[Sample_ID, , drop = FALSE]), Subject_ID = paste0("S107934_", sub(".*Muscle_[A-Za-z0-9_]+_([0-9]+).*", "\\1", Sample_Text)),
                Condition = case_when(grepl("Muscle_Baseline_", Sample_Text) ~ "PRE", grepl("Muscle_AE_1h_", Sample_Text) ~ "AE_1H", grepl("Muscle_AE_4h_", Sample_Text) ~ "AE_4H", grepl("Muscle_RE_1h_", Sample_Text) ~ "RE_1H", grepl("Muscle_RE_4h_", Sample_Text) ~ "RE_4H", TRUE ~ "EXCLUDE")) |> filter(Condition != "EXCLUDE"),
            m120 = tibble(Sample_ID = intersect(colnames(ro$r120862$Expr), rownames(ro$r120862$Pheno)), GSE_ID = "GSE120862", Tissue = "Vastus_Lateralis") |>
              mutate(Sample_Text = fn$get_txt(ro$r120862$Pheno[Sample_ID, , drop = FALSE]), Subject_ID = paste0("S120862_", str_extract(Sample_Text, "(?i)individual:[[:space:]]*[0-9]+") |> str_extract("[0-9]+")),
                Is_Ex_Leg = grepl("exercised \\(Ex\\)|_Ex_", Sample_Text) & !grepl("non-exercised \\(NE\\)|_NE_", Sample_Text),
                Condition = case_when(Is_Ex_Leg & grepl("untrained_baseline_Ex", Sample_Text) ~ "PRE", Is_Ex_Leg & grepl("untrained_\\+1h_Ex", Sample_Text) ~ "AE_1H", Is_Ex_Leg & grepl("untrained_\\+4h_Ex", Sample_Text) ~ "AE_4H", Is_Ex_Leg & grepl("trained_baseline_Ex", Sample_Text) ~ "CHRONIC_8WK_AE", TRUE ~ "EXCLUDE")) |> filter(Condition != "EXCLUDE"),
            m117 = tibble(Sample_ID = intersect(colnames(ro$r117070$Expr), rownames(ro$r117070$Pheno)), GSE_ID = "GSE117070", Tissue = "Vastus_Lateralis") |>
              mutate(Sample_Text = fn$get_txt(ro$r117070$Pheno[Sample_ID, , drop = FALSE]), Subject_ID = paste0("S117070_", sub(".*participant\\.([0-9]+)\\..*", "\\1", Sample_Text)),
                Condition = case_when(grepl("pre\\.training|status:[[:space:]]*pre-training", Sample_Text, ignore.case = TRUE) ~ "PRE", grepl("post\\.training|status:[[:space:]]*post-training", Sample_Text, ignore.case = TRUE) ~ "CHRONIC_20WK_AE", TRUE ~ "EXCLUDE")) |> filter(Condition != "EXCLUDE"),
            m284 = tibble(Sample_ID = intersect(colnames(ro$r28422$Expr), rownames(ro$r28422$Pheno)), GSE_ID = "GSE28422", Tissue = "Vastus_Lateralis") |>
              mutate(Sample_Text = fn$get_txt(ro$r28422$Pheno[Sample_ID, , drop = FALSE]), Is_Young = grepl("age:[[:space:]]*Young", Sample_Text, ignore.case = TRUE) & !grepl("age:[[:space:]]*Old", Sample_Text, ignore.case = TRUE),
                AGEX_Tag = str_extract(Sample_Text, "AGEX_(YM|YF)_T[1-4]_[0-9]+"), Subject_ID = ifelse(!is.na(AGEX_Tag), paste0("S28422_", sub("AGEX_(YM|YF)_T[1-4]_([0-9]+)", "\\1_\\2", AGEX_Tag)), NA_character_),
                Condition = case_when(Is_Young & !is.na(Subject_ID) & grepl("T1_Pre_", Sample_Text) ~ "PRE", Is_Young & !is.na(Subject_ID) & grepl("T2_Post_", Sample_Text) ~ "RE_4H", Is_Young & !is.na(Subject_ID) & grepl("T3_Pre_", Sample_Text) ~ "CHRONIC_12WK_RE", TRUE ~ "EXCLUDE")) |> filter(Condition != "EXCLUDE"),
            m289 = tibble(Sample_ID = intersect(colnames(ro$r28498$Expr), rownames(ro$r28498$Pheno)), GSE_ID = "GSE28498", Tissue = "Circulating_Leukocytes") |>
              mutate(Sample_Text = fn$get_txt(ro$r28498$Pheno[Sample_ID, , drop = FALSE]), Ath_Num = coalesce(str_extract(Sample_Text, "(?i)athlete identifier:[[:space:]]*[0-9]+") |> str_extract("[0-9]+"), sub(".*Athlete([0-9]+)_wbc.*", "\\1", Sample_Text)),
                Subject_ID = paste0("S28498_ATH_", Ath_Num), Condition = case_when(grepl("_t0\\b|treatment time:[[:space:]]*t0", Sample_Text, ignore.case = TRUE) ~ "PRE", grepl("_t1\\b|treatment time:[[:space:]]*t1", Sample_Text, ignore.case = TRUE) ~ "WBC_ACUTE_AE", TRUE ~ "EXCLUDE")) |> filter(Condition != "EXCLUDE", grepl("^[0-9]+$", Ath_Num)),
            m111 = tibble(Sample_ID = intersect(colnames(ro$r111552$Expr), rownames(ro$r111552$Pheno)), GSE_ID = "GSE111552", Tissue = "Circulating_Leukocytes") |>
              mutate(Sample_Text = fn$get_txt(ro$r111552$Pheno[Sample_ID, , drop = FALSE]), Donor_Code = str_extract(Sample_Text, "\\b[0-9]+P[ab]\\b"), Subject_ID = ifelse(!is.na(Donor_Code), paste0("S111552_P", sub("P[ab]$", "", Donor_Code)), NA_character_),
                Condition = case_when(!is.na(Donor_Code) & grepl("Pa\\b|RNA_baseline", Sample_Text) ~ "PRE", !is.na(Donor_Code) & grepl("Pb\\b|RNA_posttraining", Sample_Text) ~ "PBMC_CHRONIC_AE", TRUE ~ "EXCLUDE")) |> filter(Condition != "EXCLUDE")
          ) |>
            (function(md) list(
              GSE107934 = fn$pk_obj(ro$r107934, md$m107, bind_rows(fn$mk_pair(md$m107, "PRE", "AE_1H", "Acute_Aerobic_1h_vs_PRE", "Aerobic_Endurance"), fn$mk_pair(md$m107, "PRE", "AE_4H", "Acute_Aerobic_4h_vs_PRE", "Aerobic_Endurance"), fn$mk_pair(md$m107, "PRE", "RE_1H", "Acute_Resistance_1h_vs_PRE", "Resistance_Comparator"), fn$mk_pair(md$m107, "PRE", "RE_4H", "Acute_Resistance_4h_vs_PRE", "Resistance_Comparator")), "Aerobic_and_Resistance_Split"),
              GSE120862 = fn$pk_obj(ro$r120862, md$m120, bind_rows(fn$mk_pair(md$m120, "PRE", "AE_1H", "Acute_Aerobic_1h_vs_PRE", "Aerobic_Endurance"), fn$mk_pair(md$m120, "PRE", "AE_4H", "Acute_Aerobic_4h_vs_PRE", "Aerobic_Endurance"), fn$mk_pair(md$m120, "PRE", "CHRONIC_8WK_AE", "Chronic_Endurance_vs_PRE", "Aerobic_Endurance")), "Aerobic_Endurance"),
              GSE117070 = fn$pk_obj(ro$r117070, md$m117, fn$mk_pair(md$m117, "PRE", "CHRONIC_20WK_AE", "Chronic_Endurance_vs_PRE", "Aerobic_Endurance"), "Aerobic_Endurance"),
              GSE28422  = fn$pk_obj(ro$r28422,  md$m284, bind_rows(fn$mk_pair(md$m284, "PRE", "RE_4H", "Acute_Resistance_4h_vs_PRE", "Resistance_Comparator"), fn$mk_pair(md$m284, "PRE", "CHRONIC_12WK_RE", "Chronic_Resistance_12wk_vs_PRE", "Resistance_Comparator")), "Resistance_Comparator"),
              GSE28498  = fn$pk_obj(ro$r28498,  md$m289, fn$mk_pair(md$m289, "PRE", "WBC_ACUTE_AE", "Acute_Aerobic_vs_PRE", "Aerobic_Endurance"), "Aerobic_Endurance"),
              GSE111552 = fn$pk_obj(ro$r111552, md$m111, fn$mk_pair(md$m111, "PRE", "PBMC_CHRONIC_AE", "Chronic_Endurance_vs_PRE", "Aerobic_Endurance"), "Aerobic_Endurance")
            ))() |>
            (function(cb) list(
              sv1 = saveRDS(cb, "01_clean_data/geo_cohort_matrices_list.rds"),
              sv2 = fwrite(bind_rows(lapply(cb, `[[`, "Sample_Meta")), "01_clean_data/geo_harmonized_sample_metadata.csv"),
              sv3 = fwrite(bind_rows(lapply(cb, function(cobj) cobj$Pairs |> group_by(Contrast, Modality_Class) |> summarise(GSE_ID = cobj$GSE_ID, Tissue = cobj$Tissue, Platform = cobj$Platform, N_Paired_Subjects = n_distinct(Subject_ID), n_Pre_Samples = n_distinct(Pre_Sample), n_Post_Samples = n_distinct(Post_Sample), Total_Samples = n_distinct(Pre_Sample) + n_distinct(Post_Sample), Panel_Genes_Found = length(intersect(gene_panel$Gene, rownames(cobj$Expr))), .groups = "drop"))) |> left_join(cohort_registry |> select(GSE_ID, Reference, Hygiene_Exclusion), by = "GSE_ID") |> select(GSE_ID, Reference, Tissue, Platform, Modality_Class, Contrast, N_Paired_Subjects, n_Pre_Samples, n_Post_Samples, Total_Samples, Panel_Genes_Found, Hygiene_Exclusion), "02_results_tables/Table_GEO_Cohort_Characteristics.csv"),
              sv4 = fwrite(bind_rows(lapply(cb, function(cobj) local(expr = intersect(gene_panel$Gene, rownames(cobj$Expr)) |> (function(gset) bind_rows(lapply(split(cobj$Pairs, cobj$Pairs$Contrast), function(p_df) bind_rows(as.data.frame(cobj$Expr[gset, p_df$Pre_Sample, drop = FALSE]) |> tibble::rownames_to_column("Gene") |> pivot_longer(cols = -Gene, names_to = "Sample_ID", values_to = "Log2_Expr") |> inner_join(p_df |> select(Subject_ID, Sample_ID = Pre_Sample, Contrast, Modality_Class), by = "Sample_ID") |> mutate(Role = "PRE", Pre_Ref = Log2_Expr), as.data.frame(cobj$Expr[gset, p_df$Post_Sample, drop = FALSE]) |> tibble::rownames_to_column("Gene") |> pivot_longer(cols = -Gene, names_to = "Sample_ID", values_to = "Log2_Expr") |> inner_join(p_df |> select(Subject_ID, Sample_ID = Post_Sample, Pre_Sample, Contrast, Modality_Class), by = "Sample_ID") |> mutate(Role = "POST", Pre_Ref = as.numeric(cobj$Expr[cbind(match(Gene, rownames(cobj$Expr)), match(Pre_Sample, colnames(cobj$Expr)))])) |> select(-Pre_Sample)) |> mutate(GSE_ID = cobj$GSE_ID, Tissue = cobj$Tissue, Platform = cobj$Platform, Delta_From_Pre = Log2_Expr - Pre_Ref, Timepoint_Detail = ifelse(Role == "PRE", "PRE", Contrast)))))()))) |> left_join(gene_panel, by = "Gene"), "01_clean_data/geo_paired_target_long.csv")
            ))()
        ))()
    ))()
)

meta_all <- fread("01_clean_data/geo_harmonized_sample_metadata.csv")
if (!file.exists("02_results_tables/Table_GEO_Cohort_Characteristics.csv") && file.exists("01_clean_data/geo_cohort_matrices_list.rds")) local(
  expr = readRDS("01_clean_data/geo_cohort_matrices_list.rds") |>
    (function(cb) fwrite(bind_rows(lapply(cb, function(cobj) cobj$Pairs |> group_by(Contrast, Modality_Class) |> summarise(GSE_ID = cobj$GSE_ID, Tissue = cobj$Tissue, Platform = cobj$Platform, N_Paired_Subjects = n_distinct(Subject_ID), n_Pre_Samples = n_distinct(Pre_Sample), n_Post_Samples = n_distinct(Post_Sample), Total_Samples = n_distinct(Pre_Sample) + n_distinct(Post_Sample), Panel_Genes_Found = length(intersect(gene_panel$Gene, rownames(cobj$Expr))), .groups = "drop"))) |> left_join(cohort_registry |> select(GSE_ID, Reference, Hygiene_Exclusion), by = "GSE_ID") |> select(GSE_ID, Reference, Tissue, Platform, Modality_Class, Contrast, N_Paired_Subjects, n_Pre_Samples, n_Post_Samples, Total_Samples, Panel_Genes_Found, Hygiene_Exclusion), "02_results_tables/Table_GEO_Cohort_Characteristics.csv"))()
)
invisible(gc())

# ==============================================================================
# 4. GENUINE 4-ORGAN HUMAN scRNA-seq / snRNA-seq SEURAT v5 PIPELINE
#    1) Skeletal Muscle Myofibers & Niche: GSE147457 (adult donors only, scRNA) + GSE143704
#    2) Skin & Eccrine Sweat Gland:        GSE221927 (isolated eccrine 10x h5) + GSE130973
#    3) Adult Human Kidney:                GSE131882 (control adult human kidney snRNA)
#    4) Adult Human Myocardium:            GSE109816 (normal adult human heart scRNA)
# ==============================================================================
get_norm_mat <- function(so) tryCatch(
  SeuratObject::LayerData(so, assay = "RNA", layer = "data"),
  error = function(e) Seurat::GetAssayData(so, assay = "RNA", slot = "data")
)

mean_marker_by_cluster <- function(norm_mat, cl_vec, markers_vec) local(
  expr = intersect(markers_vec, rownames(norm_mat)) |>
    (function(mhit) if (length(mhit) == 0) setNames(rep(0, length(unique(cl_vec))), sort(unique(cl_vec))) else sapply(sort(unique(cl_vec)), function(cid) mean(Matrix::rowMeans(norm_mat[mhit, cl_vec == cid, drop = FALSE]), na.rm = TRUE)))()
)

assign_cluster_labels <- function(so, signature_list) local(
  expr = list(nmat = get_norm_mat(so), cl = as.character(Seurat::Idents(so))) |>
    (function(st) local(
      expr = do.call(rbind, lapply(names(signature_list), function(lbl) mean_marker_by_cluster(st$nmat, st$cl, signature_list[[lbl]]))) |>
        (function(score_mat) setNames(
          names(signature_list)[apply(score_mat, 2, function(col_v) if (max(col_v, na.rm = TRUE) <= 0) 1L else which.max(col_v))],
          sort(unique(st$cl))
        ))() |>
        (function(cmap) unname(cmap[st$cl]))()
    ))()
)

process_seurat_organ <- function(counts_mat, organ_nm, gse_tag, n_donors, sig_list, max_cells_cap = 10000L) local(
  expr = counts_mat |>
    (function(cmat) if (ncol(cmat) > max_cells_cap) cmat[, sort(sample.int(ncol(cmat), max_cells_cap))] else cmat)() |>
    (function(cmat) list(
      raw_n = ncol(counts_mat),
      so    = Seurat::CreateSeuratObject(counts = cmat, project = organ_nm, min.cells = 3, min.features = 300)
    ))() |>
    (function(st) local(
      expr = Seurat::PercentageFeatureSet(st$so, pattern = "^MT-", col.name = "percent.mt") |>
        (function(so1) so1[, which(so1$nFeature_RNA > 300 & (is.na(so1$percent.mt) | so1$percent.mt < 15))])() |>
        Seurat::NormalizeData(verbose = FALSE) |>
        Seurat::FindVariableFeatures(nfeatures = 2000, verbose = FALSE) |>
        Seurat::ScaleData(verbose = FALSE) |>
        Seurat::RunPCA(npcs = 20, verbose = FALSE) |>
        Seurat::FindNeighbors(dims = 1:15, verbose = FALSE) |>
        Seurat::FindClusters(resolution = 0.5, verbose = FALSE) |>
        Seurat::RunUMAP(dims = 1:15, verbose = FALSE) |>
        (function(so2) local(
          expr = assign_cluster_labels(so2, sig_list) |>
            (function(ct_vec) local(
              expr = list(
                so_ann = Seurat::AddMetaData(so2, metadata = factor(ct_vec), col.name = "Cell_Type_Ann"),
                nmat   = get_norm_mat(so2),
                umap_m = Seurat::Embeddings(so2, reduction = "umap")
              ) |>
                (function(res) local(
                  expr = list(
                    qc_row = tibble(
                      Organ             = organ_nm,
                      GSE_ID            = gse_tag,
                      N_Donors          = as.integer(n_donors),
                      Raw_Cells_Loaded  = as.integer(st$raw_n),
                      PostQC_Cells      = as.integer(ncol(res$so_ann)),
                      Median_Genes      = median(res$so_ann$nFeature_RNA, na.rm = TRUE),
                      Median_UMIs       = median(res$so_ann$nCount_RNA, na.rm = TRUE),
                      Median_Mt_Pct     = round(median(res$so_ann$percent.mt, na.rm = TRUE), 2),
                      Annotated_Lineages = paste(sort(unique(ct_vec)), collapse = "; ")
                    ),
                    dot_df = Seurat::DotPlot(res$so_ann, features = intersect(gene_panel$Gene, rownames(res$so_ann)), group.by = "Cell_Type_Ann")$data |>
                      as_tibble() |>
                      mutate(
                        Organ     = organ_nm,
                        GSE_ID    = gse_tag,
                        Cell_Type = as.character(id),
                        Gene      = as.character(features.plot)
                      ) |>
                      left_join(tibble(Cell_Type = ct_vec) |> count(Cell_Type, name = "N_Cells"), by = "Cell_Type"),
                    umap_df = tibble(
                      Organ       = organ_nm,
                      GSE_ID      = gse_tag,
                      Cell_Barcode = colnames(res$so_ann),
                      Cell_Type   = ct_vec,
                      UMAP_1      = as.numeric(res$umap_m[, 1]),
                      UMAP_2      = as.numeric(res$umap_m[, 2]),
                      SLC6A6_Expr = if ("SLC6A6" %in% rownames(res$nmat)) as.numeric(res$nmat["SLC6A6", ]) else 0,
                      AQP5_Expr   = if ("AQP5"   %in% rownames(res$nmat)) as.numeric(res$nmat["AQP5", ])   else 0,
                      NFAT5_Expr  = if ("NFAT5"  %in% rownames(res$nmat)) as.numeric(res$nmat["NFAT5", ])  else 0
                    ) |>
                      slice_sample(n = min(2500L, ncol(res$so_ann))),
                    coexp_df = tibble(
                      Cell_Type = ct_vec,
                      SLC6A6_pos  = if ("SLC6A6"  %in% rownames(res$nmat)) as.numeric(res$nmat["SLC6A6", ])  > 0 else FALSE,
                      SLC6A13_pos = if ("SLC6A13" %in% rownames(res$nmat)) as.numeric(res$nmat["SLC6A13", ]) > 0 else FALSE,
                      CSAD_pos    = if ("CSAD"    %in% rownames(res$nmat)) as.numeric(res$nmat["CSAD", ])    > 0 else FALSE,
                      NFAT5_pos   = if ("NFAT5"   %in% rownames(res$nmat)) as.numeric(res$nmat["NFAT5", ])   > 0 else FALSE,
                      AQP5_pos    = if ("AQP5"    %in% rownames(res$nmat)) as.numeric(res$nmat["AQP5", ])    > 0 else FALSE,
                      ATP2A2_pos  = if ("ATP2A2"  %in% rownames(res$nmat)) as.numeric(res$nmat["ATP2A2", ])  > 0 else FALSE
                    ) |>
                      group_by(Cell_Type) |>
                      summarise(
                        Organ                    = organ_nm,
                        GSE_ID                   = gse_tag,
                        N_Cells                  = n(),
                        Pct_SLC6A6_Pos           = round(100 * mean(SLC6A6_pos), 2),
                        Pct_SLC6A13_Pos          = round(100 * mean(SLC6A13_pos), 2),
                        Pct_CSAD_Pos             = round(100 * mean(CSAD_pos), 2),
                        Pct_NFAT5_Pos            = round(100 * mean(NFAT5_pos), 2),
                        Pct_AQP5_Pos             = round(100 * mean(AQP5_pos), 2),
                        Pct_ATP2A2_Pos           = round(100 * mean(ATP2A2_pos), 2),
                        Pct_SLC6A6_and_AQP5      = round(100 * mean(SLC6A6_pos & AQP5_pos), 2),
                        Pct_SLC6A6_and_NFAT5     = round(100 * mean(SLC6A6_pos & NFAT5_pos), 2),
                        Pct_SLC6A6_AQP5_NFAT5    = round(100 * mean(SLC6A6_pos & AQP5_pos & NFAT5_pos), 2),
                        Pct_SLC6A6_and_ATP2A2    = round(100 * mean(SLC6A6_pos & ATP2A2_pos), 2),
                        .groups                  = "drop"
                      )
                  )
                ))()
            ))()
        ))()
    ))()
)

# 4A. ORGAN 1: Human Skeletal Muscle (GSE147457 adult-donor scRNA (GSM4431299/GSM4431300) + GSE143704 scRNA)
# Adult-only selection: GSE147457 also contains embryonic/fetal/juvenile samples; keep strictly the two adult donors
# GSM4431299 (Adt Yr34, AP20) and GSM4431300 (Adt Yr42, AP28)
mus_cache_rds <- "00_raw_data/geo_scrna/cache_sc_muscle_adult.rds"
sc_muscle <- if (file.exists(mus_cache_rds)) readRDS(mus_cache_rds) else local(
  expr = list(
    d0  = dir.create("00_raw_data/geo_scrna/muscle", showWarnings = FALSE, recursive = TRUE),
    d1  = dir.create("00_raw_data/geo_scrna/muscle/gse147457", showWarnings = FALSE, recursive = TRUE),
    dla = download_file_robust("https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM4431nnn/GSM4431299/suppl/GSM4431299_AP20.collapsed.HUMAN.dge.filtered.tsv.gz", "00_raw_data/geo_scrna/muscle/gse147457/GSM4431299_AP20.collapsed.HUMAN.dge.filtered.tsv.gz", 1e5),
    dlb = download_file_robust("https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM4431nnn/GSM4431300/suppl/GSM4431300_AP28.collapsed.HUMAN.dge.filtered.tsv.gz", "00_raw_data/geo_scrna/muscle/gse147457/GSM4431300_AP28.collapsed.HUMAN.dge.filtered.tsv.gz", 1e5),
    dl2 = download_file_robust("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE143nnn/GSE143704/suppl/GSE143704_DeMicheli_HumanMuscleAtlas_rawdata.txt.gz", "00_raw_data/geo_scrna/muscle/GSE143704_rawdata.txt.gz", 2e7),
    ut  = 0L
  ) |>
    (function(prep) local(
      expr = list(ok = force(prep), fn = function(fpath) fread(fpath) |>
        as.data.frame() |>
        (function(df) df[!is.na(df[[1]]) & as.character(df[[1]]) != "" & !duplicated(as.character(df[[1]])), , drop = FALSE])() |>
        (function(df) tibble::column_to_rownames(df, var = colnames(df)[1]))() |>
        as.matrix() |>
        Matrix::Matrix(sparse = TRUE))$fn
    ))() |>
    (function(rd_fn) local(
      expr = list(
        m143 = rd_fn("00_raw_data/geo_scrna/muscle/GSE143704_rawdata.txt.gz"),
        sn_f = sort(list.files("00_raw_data/geo_scrna/muscle/gse147457", pattern = "^(GSM4431299|GSM4431300)_.*HUMAN\\.dge\\.filtered\\.tsv\\.gz$", full.names = TRUE))
      ) |>
        (function(mm) list(
          sn_f = mm$sn_f,
          cmat = align_sparse_union(c(lapply(mm$sn_f, rd_fn), list(if (ncol(mm$m143) > 4500) mm$m143[, sort(sample.int(ncol(mm$m143), 4500))] else mm$m143)))
        ))() |>
        (function(ub) local(
          expr = list(
            sd  = set.seed(42),
            res = process_seurat_organ(ub$cmat, "Skeletal_Muscle", "GSE147457;GSE143704", length(ub$sn_f) + 3L, list(
              "Type I Myofiber"          = c("MYH7", "TNNT1", "TPM3", "ATP2A2"),
              "Type II Myofiber"         = c("MYH2", "MYH1", "ACTN3", "TNNT3", "ATP2A1"),
              "MuSC / Satellite"         = c("PAX7", "MYF5", "CHODL"),
              "FAP / Fibroblast"         = c("PDGFRA", "DCN", "COL1A1", "LUM"),
              "Vascular Endothelial"     = c("PECAM1", "VWF", "CLDN5"),
              "Pericyte / Smooth Muscle" = c("RGS5", "ACTA2", "MYH11"),
              "Myeloid / Immune"         = c("PTPRC", "C1QA", "CD163", "IL7R")
            ), 8500L)
          ) |> (function(o) list(sv = saveRDS(o$res, mus_cache_rds), out = o$res)$out)()
        ))()
    ))()
)
invisible(gc())

# 4B. ORGAN 2: Human Eccrine Sweat Gland & Skin (GSE221927 isolated eccrine 10x .h5 + GSE130973 skin 10x)
skin_cache_rds <- "00_raw_data/geo_scrna/cache_sc_skin.rds"
sc_skin <- if (file.exists(skin_cache_rds)) readRDS(skin_cache_rds) else local(
  expr = list(
    d1  = dir.create("00_raw_data/geo_scrna/skin_eccrine/gse221927", showWarnings = FALSE, recursive = TRUE),
    d2  = dir.create("00_raw_data/geo_scrna/skin_eccrine/gse130973", showWarnings = FALSE, recursive = TRUE),
    dl0 = download_file_robust("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE221nnn/GSE221927/suppl/GSE221927_RAW.tar", "00_raw_data/geo_scrna/skin_eccrine/GSE221927_RAW.tar", 2e7),
    ut0 = if (length(list.files("00_raw_data/geo_scrna/skin_eccrine/gse221927", pattern = "\\.h5$")) == 0) untar("00_raw_data/geo_scrna/skin_eccrine/GSE221927_RAW.tar", exdir = "00_raw_data/geo_scrna/skin_eccrine/gse221927") else 0L,
    dl1 = download_file_robust("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE130nnn/GSE130973/suppl/GSE130973_barcodes_filtered.tsv.gz", "00_raw_data/geo_scrna/skin_eccrine/gse130973/barcodes.tsv.gz", 1e4),
    dl2 = download_file_robust("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE130nnn/GSE130973/suppl/GSE130973_genes_filtered.tsv.gz",    "00_raw_data/geo_scrna/skin_eccrine/gse130973/genes.tsv.gz",    1e4),
    dl3 = download_file_robust("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE130nnn/GSE130973/suppl/GSE130973_matrix_filtered.mtx.gz",   "00_raw_data/geo_scrna/skin_eccrine/gse130973/matrix.mtx.gz",   4e7)
  ) |>
    (function(prep) local(
      expr = list(
        ok  = force(prep),
        h5f = sort(list.files("00_raw_data/geo_scrna/skin_eccrine/gse221927", pattern = "\\.h5$", full.names = TRUE)),
        mat = as(Matrix::readMM(gzfile("00_raw_data/geo_scrna/skin_eccrine/gse130973/matrix.mtx.gz")), "CsparseMatrix"),
        gen = fread("00_raw_data/geo_scrna/skin_eccrine/gse130973/genes.tsv.gz", header = FALSE),
        bar = fread("00_raw_data/geo_scrna/skin_eccrine/gse130973/barcodes.tsv.gz", header = FALSE)
      ) |>
        (function(x) local(
          expr = as.character(if (ncol(x$gen) >= 2) x$gen[[2]] else x$gen[[1]]) |>
            (function(gvec) which(!is.na(gvec) & gvec != "" & !duplicated(gvec)) |>
              (function(ki) Matrix::summary(x$mat[ki, , drop = FALSE]) |>
                (function(sm) Matrix::sparseMatrix(i = sm$i, j = sm$j, x = sm$x, dims = c(length(ki), ncol(x$mat)), dimnames = list(gvec[ki], as.character(x$bar[[1]]))))())())() |>
            (function(sk10) list(
              n_h5 = length(x$h5f),
              cmat = align_sparse_union(c(
                lapply(x$h5f, function(p) local(expr = Seurat::Read10X_h5(p) |> (function(v) if (is.list(v)) v[[1]] else v)())),
                list(if (ncol(sk10) > 4000) sk10[, sort(sample.int(ncol(sk10), 4000))] else sk10)
              ))
            ))() |>
            (function(ub) list(
              sd  = set.seed(42),
              res = process_seurat_organ(ub$cmat, "Skin_Eccrine_Gland", "GSE221927;GSE130973", ub$n_h5 + 5L, list(
                "Eccrine Secretory Clear/Dark" = c("AQP5", "DCD", "MUCL1", "CA2", "PIP", "KRT7"),
                "Eccrine Ductal"               = c("KRT19", "KRT77", "CEACAM6", "S100P", "ATP1A1"),
                "Eccrine Myoepithelial"        = c("ACTA2", "MYH11", "TAGLN", "CNN1"),
                "Epidermal Keratinocyte"       = c("KRT1", "KRT10", "KRT5", "KRT14", "DSP"),
                "Dermal Fibroblast"            = c("COL1A1", "COL1A2", "DCN", "LUM"),
                "Cutaneous Endothelial"        = c("PECAM1", "VWF", "ACKR1", "CLDN5"),
                "Cutaneous Immune"             = c("PTPRC", "CD3D", "LYZ", "HLA-DRA")
              ), 9000L)
            ) |> (function(o) list(sv = saveRDS(o$res, skin_cache_rds), out = o$res)$out)())()
        ))()
    ))()
)
invisible(gc())

# 4C. ORGAN 3: Adult Human Kidney (GSE131882 healthy control adult human kidney snRNA-seq; sequential low-RAM loader)
kid_cache_rds <- "00_raw_data/geo_scrna/cache_sc_kidney.rds"
read_zumis_kidney_slim <- function(rds_gz_path, max_nuclei = 4200L) local(
  expr = sub("\\.gz$", "", rds_gz_path) |>
    (function(inner_rds) local(
      expr = list(
        uz  = if (!file.exists(inner_rds) || file.info(inner_rds)$size < 1e7) R.utils::gunzip(rds_gz_path, destname = inner_rds, remove = FALSE, overwrite = TRUE) else inner_rds,
        sp0 = readRDS(inner_rds) |>
          (function(dge) if (inherits(dge, "Matrix") || is.matrix(dge)) as(dge, "CsparseMatrix") else if (!is.null(dge$umicount$inex$all)) as(dge$umicount$inex$all, "CsparseMatrix") else as(dge$umicount$exon$all, "CsparseMatrix"))() |>
          (function(m0) m0[, head(order(Matrix::colSums(m0), decreasing = TRUE), min(max_nuclei, sum(Matrix::colSums(m0 > 0) >= 350))), drop = FALSE])(),
        cln = unlink(inner_rds),
        gc0 = gc()
      )$sp0
    ))() |>
    (function(sp) local(
      expr = (if (any(grepl("^ENSG[0-9]+", head(rownames(sp), 50)))) unname(AnnotationDbi::mapIds(org.Hs.eg.db, keys = sub("\\.[0-9]+$", "", rownames(sp)), column = "SYMBOL", keytype = "ENSEMBL", multiVals = "first")) else as.character(rownames(sp))) |>
        (function(syms) which(!is.na(syms) & syms != "" & !duplicated(syms)) |>
          (function(keep_i) Matrix::summary(sp[keep_i, , drop = FALSE]) |>
            (function(sm) Matrix::sparseMatrix(i = sm$i, j = sm$j, x = sm$x, dims = c(length(keep_i), ncol(sp)), dimnames = list(syms[keep_i], colnames(sp))))())())()
    ))()
)

sc_kidney <- if (file.exists(kid_cache_rds)) readRDS(kid_cache_rds) else local(
  expr = list(
    d0  = dir.create("00_raw_data/geo_scrna/kidney", showWarnings = FALSE, recursive = TRUE),
    dl1 = download_file_robust("https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM3823nnn/GSM3823939/suppl/GSM3823939_control.s1.dgecounts.rds.gz", "00_raw_data/geo_scrna/kidney/GSM3823939_control.s1.dgecounts.rds.gz", 2e8),
    dl2 = download_file_robust("https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM3823nnn/GSM3823940/suppl/GSM3823940_control.s2.dgecounts.rds.gz", "00_raw_data/geo_scrna/kidney/GSM3823940_control.s2.dgecounts.rds.gz", 1e8),
    k1  = read_zumis_kidney_slim("00_raw_data/geo_scrna/kidney/GSM3823939_control.s1.dgecounts.rds.gz", 4000L),
    g1  = gc(),
    k2  = read_zumis_kidney_slim("00_raw_data/geo_scrna/kidney/GSM3823940_control.s2.dgecounts.rds.gz", 4000L),
    g2  = gc()
  ) |>
    (function(kl) align_sparse_union(list(kl$k1, kl$k2)))() |>
    (function(kmat) local(
      expr = list(
        sd  = set.seed(42),
        res = process_seurat_organ(kmat, "Kidney", "GSE131882", 2L, list(
          "Proximal Tubule (PT)"       = c("LRP2", "CUBN", "SLC34A1", "ALDOB"),
          "Loop of Henle / TAL"        = c("UMOD", "SLC12A1", "CLDN16"),
          "Distal Convoluted Tubule"   = c("SLC12A3", "TRPM6", "CALB1"),
          "Collecting Duct (PC/IC)"    = c("AQP2", "SCNN1G", "ATP6V1B1", "SLC4A1"),
          "Podocyte / Glomerular"      = c("NPHS1", "NPHS2", "PODXL"),
          "Renal Endothelial / Stroma" = c("PECAM1", "EMCN", "KDR", "PDGFRB")
        ), 8000L)
      ) |> (function(o) list(sv = saveRDS(o$res, kid_cache_rds), out = o$res)$out)()
    ))()
)
invisible(gc())

# 4D. ORGAN 4: Normal Adult Human Heart / Myocardium (GSE109816; low-RAM streaming sparse MatrixMarket conversion)
hrt_cache_rds <- "00_raw_data/geo_scrna/cache_sc_heart.rds"
py_mtx_bin    <- if (nzchar(Sys.which("python3"))) Sys.which("python3") else Sys.which("python")
sc_heart <- if (file.exists(hrt_cache_rds)) readRDS(hrt_cache_rds) else local(
  expr = list(
    d0  = dir.create("00_raw_data/geo_scrna/heart/mtx_conv", showWarnings = FALSE, recursive = TRUE),
    dl1 = download_file_robust("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE109nnn/GSE109816/suppl/GSE109816_normal_heart_umi_matrix.csv.gz", "00_raw_data/geo_scrna/heart/GSE109816_normal_heart_umi_matrix.csv.gz", 2e7),
    wpy = if (!file.exists("scripts/helper_csv_to_mtx.py")) writeBin(jsonlite::base64_dec(paste0(
        "IyEvdXNyL2Jpbi9lbnYgcHl0aG9uMwojIC0qLSBjb2Rpbmc6IHV0Zi04IC0qLQoiIiIKTG93LW1l",
        "bW9yeSAoPDQwIE1CIFJBTSkgc3RyZWFtaW5nIGNvbnZlcnRlciBmcm9tIGRlbnNlIGd6aXBwZWQg",
        "Q1NWL1RTViBVTUkgbWF0cml4CihnZW5lcyB4IGNlbGxzKSB0byBNYXRyaXhNYXJrZXQgKC5tdHgp",
        "ICsgZ2VuZXMudHh0ICsgYmFyY29kZXMudHh0IGZvciBTZXVyYXQuCiIiIgoKaW1wb3J0IGFyZ3Bh",
        "cnNlCmltcG9ydCBnemlwCmltcG9ydCBvcwoKCmRlZiBtYWluKCk6CiAgICBhcCA9IGFyZ3BhcnNl",
        "LkFyZ3VtZW50UGFyc2VyKCkKICAgIGFwLmFkZF9hcmd1bWVudCgiLS1pbnB1dCIsIHJlcXVpcmVk",
        "PVRydWUpCiAgICBhcC5hZGRfYXJndW1lbnQoIi0tb3V0ZGlyIiwgcmVxdWlyZWQ9VHJ1ZSkKICAg",
        "IGFwLmFkZF9hcmd1bWVudCgiLS1tYXgtY2VsbHMiLCB0eXBlPWludCwgZGVmYXVsdD04NTAwKQog",
        "ICAgYXJncyA9IGFwLnBhcnNlX2FyZ3MoKQoKICAgIG9zLm1ha2VkaXJzKGFyZ3Mub3V0ZGlyLCBl",
        "eGlzdF9vaz1UcnVlKQogICAgbXR4X2JvZHkgPSBvcy5wYXRoLmpvaW4oYXJncy5vdXRkaXIsICJ0",
        "cmlwbGV0cy50bXAiKQogICAgbXR4X291dCA9IG9zLnBhdGguam9pbihhcmdzLm91dGRpciwgIm1h",
        "dHJpeC5tdHgiKQogICAgZ2VuZXNfb3V0ID0gb3MucGF0aC5qb2luKGFyZ3Mub3V0ZGlyLCAiZ2Vu",
        "ZXMudHh0IikKICAgIGJhcnNfb3V0ID0gb3MucGF0aC5qb2luKGFyZ3Mub3V0ZGlyLCAiYmFyY29k",
        "ZXMudHh0IikKCiAgICBpZiBvcy5wYXRoLmV4aXN0cyhtdHhfb3V0KSBhbmQgb3MucGF0aC5nZXRz",
        "aXplKG10eF9vdXQpID4gMTAwMDoKICAgICAgICByZXR1cm4KCiAgICBzZWVuX2dlbmVzID0gc2V0",
        "KCkKICAgIGdlbmVzID0gW10KICAgIG5ueiA9IDAKCiAgICB3aXRoIGd6aXAub3BlbihhcmdzLmlu",
        "cHV0LCAicnQiLCBlbmNvZGluZz0idXRmLTgiLCBlcnJvcnM9InJlcGxhY2UiKSBhcyBmaW4sIG9w",
        "ZW4obXR4X2JvZHksICJ3IiwgZW5jb2Rpbmc9InV0Zi04IikgYXMgZmJvZHk6CiAgICAgICAgaGRy",
        "ID0gZmluLnJlYWRsaW5lKCkucnN0cmlwKCJcclxuIikKICAgICAgICBzZXAgPSAiLCIgaWYgaGRy",
        "LmNvdW50KCIsIikgPiBoZHIuY291bnQoIlx0IikgZWxzZSAiXHQiCiAgICAgICAgcGFydHMgPSBb",
        "cC5zdHJpcCgnIicpIGZvciBwIGluIGhkci5zcGxpdChzZXApXQogICAgICAgIGJhcmNvZGVzID0g",
        "cGFydHNbMSA6IDEgKyBhcmdzLm1heF9jZWxsc10KICAgICAgICBuY29scyA9IGxlbihiYXJjb2Rl",
        "cykKCiAgICAgICAgZm9yIGxpbmUgaW4gZmluOgogICAgICAgICAgICBhcnIgPSBsaW5lLnJzdHJp",
        "cCgiXHJcbiIpLnNwbGl0KHNlcCkKICAgICAgICAgICAgaWYgbGVuKGFycikgPCAyOgogICAgICAg",
        "ICAgICAgICAgY29udGludWUKICAgICAgICAgICAgZyA9IGFyclswXS5zdHJpcCgnIicpLnN0cmlw",
        "KCkKICAgICAgICAgICAgaWYgbm90IGcgb3IgZyBpbiBzZWVuX2dlbmVzOgogICAgICAgICAgICAg",
        "ICAgY29udGludWUKICAgICAgICAgICAgc2Vlbl9nZW5lcy5hZGQoZykKICAgICAgICAgICAgZ2Vu",
        "ZXMuYXBwZW5kKGcpCiAgICAgICAgICAgIHJfaWR4ID0gbGVuKGdlbmVzKQogICAgICAgICAgICBs",
        "aW0gPSBtaW4obGVuKGFycikgLSAxLCBuY29scykKICAgICAgICAgICAgZm9yIGNfaWR4IGluIHJh",
        "bmdlKDEsIGxpbSArIDEpOgogICAgICAgICAgICAgICAgdiA9IGFycltjX2lkeF0KICAgICAgICAg",
        "ICAgICAgIGlmIHYgYW5kIHYgIT0gIjAiIGFuZCB2ICE9ICIwLjAiOgogICAgICAgICAgICAgICAg",
        "ICAgIHRyeToKICAgICAgICAgICAgICAgICAgICAgICAgaXYgPSBpbnQoZmxvYXQodikpCiAgICAg",
        "ICAgICAgICAgICAgICAgZXhjZXB0IFZhbHVlRXJyb3I6CiAgICAgICAgICAgICAgICAgICAgICAg",
        "IGNvbnRpbnVlCiAgICAgICAgICAgICAgICAgICAgaWYgaXYgIT0gMDoKICAgICAgICAgICAgICAg",
        "ICAgICAgICAgZmJvZHkud3JpdGUoZiJ7cl9pZHh9IHtjX2lkeH0ge2l2fVxuIikKICAgICAgICAg",
        "ICAgICAgICAgICAgICAgbm56ICs9IDEKCiAgICB3aXRoIG9wZW4oZ2VuZXNfb3V0LCAidyIsIGVu",
        "Y29kaW5nPSJ1dGYtOCIpIGFzIGZnOgogICAgICAgIGZnLndyaXRlKCJcbiIuam9pbihnZW5lcykg",
        "KyAiXG4iKQogICAgd2l0aCBvcGVuKGJhcnNfb3V0LCAidyIsIGVuY29kaW5nPSJ1dGYtOCIpIGFz",
        "IGZiOgogICAgICAgIGZiLndyaXRlKCJcbiIuam9pbihiYXJjb2RlcykgKyAiXG4iKQoKICAgIHdp",
        "dGggb3BlbihtdHhfb3V0LCAidyIsIGVuY29kaW5nPSJ1dGYtOCIpIGFzIGZtLCBvcGVuKG10eF9i",
        "b2R5LCAiciIsIGVuY29kaW5nPSJ1dGYtOCIpIGFzIGZib2R5OgogICAgICAgIGZtLndyaXRlKCIl",
        "JU1hdHJpeE1hcmtldCBtYXRyaXggY29vcmRpbmF0ZSBpbnRlZ2VyIGdlbmVyYWxcbiIpCiAgICAg",
        "ICAgZm0ud3JpdGUoZiJ7bGVuKGdlbmVzKX0ge2xlbihiYXJjb2Rlcyl9IHtubnp9XG4iKQogICAg",
        "ICAgIHdoaWxlIFRydWU6CiAgICAgICAgICAgIGNodW5rID0gZmJvZHkucmVhZCgxMDI0ICogMTAy",
        "NCkKICAgICAgICAgICAgaWYgbm90IGNodW5rOgogICAgICAgICAgICAgICAgYnJlYWsKICAgICAg",
        "ICAgICAgZm0ud3JpdGUoY2h1bmspCgogICAgb3MucmVtb3ZlKG10eF9ib2R5KQogICAgcHJpbnQo",
        "ZiJbaGVscGVyX2Nzdl90b19tdHhdIENvbnZlcnRlZCB7bGVuKGdlbmVzKX0gZ2VuZXMgeCB7bGVu",
        "KGJhcmNvZGVzKX0gY2VsbHMgKHtubnp9IG5vbnplcm9zKSIpCgoKaWYgX19uYW1lX18gPT0gIl9f",
        "bWFpbl9fIjoKICAgIG1haW4oKQo="
      )), "scripts/helper_csv_to_mtx.py") else NULL,
    py1 = if (!file.exists("00_raw_data/geo_scrna/heart/mtx_conv/matrix.mtx")) system2(py_mtx_bin, c("scripts/helper_csv_to_mtx.py", "--input", "00_raw_data/geo_scrna/heart/GSE109816_normal_heart_umi_matrix.csv.gz", "--outdir", "00_raw_data/geo_scrna/heart/mtx_conv", "--max-cells", "8500")) else 0L
  ) |>
    (function(prep) local(
      expr = list(
        ok = force(prep),
        m = as(Matrix::readMM("00_raw_data/geo_scrna/heart/mtx_conv/matrix.mtx"), "CsparseMatrix"),
        g = readLines("00_raw_data/geo_scrna/heart/mtx_conv/genes.txt", warn = FALSE),
        b = readLines("00_raw_data/geo_scrna/heart/mtx_conv/barcodes.txt", warn = FALSE)
      ) |>
        (function(x) Matrix::summary(x$m) |>
          (function(sm) Matrix::sparseMatrix(i = sm$i, j = sm$j, x = sm$x, dims = c(length(x$g), length(x$b)), dimnames = list(x$g, x$b)))())()
    ))() |>
    (function(hmat) local(
      expr = list(
        sd  = set.seed(42),
        res = process_seurat_organ(hmat, "Heart_Myocardium", "GSE109816", 14L, list(
          "Cardiomyocyte"             = c("TNNT2", "ACTN2", "RYR2", "MYH7", "MYL2"),
          "Cardiac Endothelial"       = c("PECAM1", "VWF", "CLDN5"),
          "Cardiac Fibroblast"        = c("DCN", "LUM", "COL1A1", "PDGFRA"),
          "Mural / Smooth Muscle"     = c("ACTA2", "RGS5", "TAGLN", "MYH11"),
          "Cardiac Macrophage/Immune" = c("C1QA", "CD163", "PTPRC", "CD74")
        ), 8500L)
      ) |> (function(o) list(sv = saveRDS(o$res, hrt_cache_rds), out = o$res)$out)()
    ))()
)
invisible(gc())

# Export all 4 genuine multi-organ single-cell outputs
sc_all <- list(sc_muscle, sc_skin, sc_kidney, sc_heart)
fwrite(bind_rows(lapply(sc_all, `[[`, "qc_row")),   "02_results_tables/Table_scRNA_QC_CellCounts.csv")
fwrite(bind_rows(lapply(sc_all, `[[`, "dot_df")),   "01_clean_data/scrna_celltype_dotplot_data.csv")
fwrite(bind_rows(lapply(sc_all, `[[`, "umap_df")),  "01_clean_data/scrna_umap_coordinates.csv")
fwrite(bind_rows(lapply(sc_all, `[[`, "coexp_df")), "02_results_tables/scRNA_Coexpression_Quantification.csv")

message("[02_geo_paired_scrna_extract v3] Completed 6-cohort paired bulk extraction (N = ", nrow(meta_all), " samples) and 4-organ Seurat v5 scRNA/snRNA atlas.")
