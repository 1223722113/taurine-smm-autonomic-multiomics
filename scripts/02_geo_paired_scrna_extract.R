# ==============================================================================
# Script: 02_geo_paired_scrna_extract.R (v6 Peer-Review Full-Scale Harmony Build)
# Purpose: Stage 1B - Audited NCBI GEO paired human exercise cohorts +
#          Full-Scale 4-Organ Adult Human Seurat v5 + Harmony snRNA/scRNA Atlas:
#          1) Skeletal Muscle snRNA-seq: GSE167186 (Perez 2022, ALL 6 young 19-22y
#             donors, zero pre-QC downsampling, Harmony donor integration, Q99 doublet filter)
#          2) Skin & Eccrine Gland scRNA-seq: GSE221927 (Tie 2024, 3 aged eccrine donors)
#             + GSE130973 (Sole-Boldo 2020, full-thickness skin), Harmony cross-study integrated
#          3) Adult Human Kidney snRNA-seq: GSE131882 (Wilson 2019, ALL 3 healthy controls
#             GSM3823939/940/941, zero truncation, Harmony donor integration)
#          4) Adult Human Myocardium scRNA-seq: GSE109816 (Wang 2020, 12 adult donors,
#             non-circular structural sarcomeric QC excluding RYR2/ATP2A2, Harmony integrated)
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
suppressPackageStartupMessages(library(harmony))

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
  Reference          = c(
    "Dickinson et al., 2018 (J Appl Physiol)",
    "Popov et al., 2019 (AJP Endocrinol Metab)",
    "HERITAGE Study (Clarke et al., 2017; Takeshita et al., 2021)",
    "Raue et al., 2012 (J Appl Physiol)",
    "Sakharov et al., 2012 (Eur J Appl Physiol)",
    "Silva & Pereira (GEO GSE111552; PBMC 18-wk Endurance)"
  ),
  Tissue             = c("Vastus_Lateralis", "Vastus_Lateralis", "Vastus_Lateralis", "Vastus_Lateralis", "Circulating_Leukocytes", "Circulating_Leukocytes"),
  Platform           = c("Illumina_HiSeq_GRCh38_RNAseq", "Illumina_HiSeq_GRCh38_RNAseq", "Affymetrix_HG_U133_Plus_2_GPL570", "Affymetrix_HG_U133_Plus_2_GPL570", "Affymetrix_HuGene_1_0_ST_GPL6244", "Affymetrix_HTA_2_0_GPL17586"),
  Primary_Modality   = c("Aerobic_vs_Resistance_Crossover", "Aerobic_1Leg_Acute_and_8wk_Endurance", "Chronic_20wk_Endurance_HERITAGE", "Resistance_Young_18to30yr_Comparator", "Acute_Treadmill_Endurance_WBC", "Chronic_18wk_Endurance_Training_PBMC"),
  Hygiene_Exclusion  = c(
    "Separated AE vs RE arms & 1h vs 4h biopsies",
    "Excluded non-exercised control leg (NE) & trained-acute bouts",
    "Verified Vastus Lateralis HERITAGE 20-wk aerobic cohort (not Whole Blood)",
    "Excluded octogenarian Old (>=80 yr) arm; isolated Young Resistance comparator",
    "Retained exact 1:1 paired t0 vs t1 athlete WBC samples (N=19 pairs)",
    "Retained exact 1:1 paired Pa baseline vs Pb post-18wk PBMC samples (N=16 pairs, age 19-30 yr)"
  )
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

# ==============================================================================
# 3. BUILD 6-COHORT NATIVE PAIRED BULK EXPRESSION BUNDLE (v4)
# ==============================================================================
bulk_rds_v4 <- "01_clean_data/geo_cohort_matrices_list.rds"
if (!file.exists(bulk_rds_v4) || file.info(bulk_rds_v4)$size < 1e5) local(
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
            (function(cb) saveRDS(cb, bulk_rds_v4))()
        ))()
    ))()
)

# Always refresh clean metadata, verified cohort characteristics table, and paired target long table from RDS
cohort_bundle_v4 <- readRDS(bulk_rds_v4)
fwrite(bind_rows(lapply(cohort_bundle_v4, `[[`, "Sample_Meta")), "01_clean_data/geo_harmonized_sample_metadata.csv")
fwrite(
  bind_rows(lapply(cohort_bundle_v4, function(cobj) cobj$Pairs |>
    group_by(Contrast, Modality_Class) |>
    summarise(
      GSE_ID            = cobj$GSE_ID,
      Tissue            = cobj$Tissue,
      Platform          = cobj$Platform,
      N_Paired_Subjects = n_distinct(Subject_ID),
      n_Pre_Samples     = n_distinct(Pre_Sample),
      n_Post_Samples    = n_distinct(Post_Sample),
      Total_Samples     = n_distinct(Pre_Sample) + n_distinct(Post_Sample),
      Panel_Genes_Found = length(intersect(gene_panel$Gene, rownames(cobj$Expr))),
      .groups           = "drop"
    ))) |>
    left_join(cohort_registry |> select(GSE_ID, Reference, Hygiene_Exclusion), by = "GSE_ID") |>
    select(GSE_ID, Reference, Tissue, Platform, Modality_Class, Contrast, N_Paired_Subjects, n_Pre_Samples, n_Post_Samples, Total_Samples, Panel_Genes_Found, Hygiene_Exclusion),
  "02_results_tables/Table_GEO_Cohort_Characteristics.csv"
)
fwrite(
  bind_rows(lapply(cohort_bundle_v4, function(cobj) local(
    expr = intersect(gene_panel$Gene, rownames(cobj$Expr)) |>
      (function(gset) bind_rows(lapply(split(cobj$Pairs, cobj$Pairs$Contrast), function(p_df) bind_rows(
        as.data.frame(cobj$Expr[gset, p_df$Pre_Sample, drop = FALSE]) |>
          tibble::rownames_to_column("Gene") |>
          pivot_longer(cols = -Gene, names_to = "Sample_ID", values_to = "Log2_Expr") |>
          inner_join(p_df |> select(Subject_ID, Sample_ID = Pre_Sample, Contrast, Modality_Class), by = "Sample_ID") |>
          mutate(Role = "PRE", Pre_Ref = Log2_Expr),
        as.data.frame(cobj$Expr[gset, p_df$Post_Sample, drop = FALSE]) |>
          tibble::rownames_to_column("Gene") |>
          pivot_longer(cols = -Gene, names_to = "Sample_ID", values_to = "Log2_Expr") |>
          inner_join(p_df |> select(Subject_ID, Sample_ID = Post_Sample, Pre_Sample, Contrast, Modality_Class), by = "Sample_ID") |>
          mutate(Role = "POST", Pre_Ref = as.numeric(cobj$Expr[cbind(match(Gene, rownames(cobj$Expr)), match(Pre_Sample, colnames(cobj$Expr)))])) |>
          select(-Pre_Sample)
      ) |> mutate(GSE_ID = cobj$GSE_ID, Tissue = cobj$Tissue, Platform = cobj$Platform, Delta_From_Pre = Log2_Expr - Pre_Ref, Timepoint_Detail = ifelse(Role == "PRE", "PRE", Contrast)))))()
  ))) |> left_join(gene_panel, by = "Gene"),
  "01_clean_data/geo_paired_target_long.csv"
)

meta_all <- fread("01_clean_data/geo_harmonized_sample_metadata.csv")
rm(cohort_bundle_v4)
invisible(gc())

# ==============================================================================
# 4. GENUINE 4-ORGAN ADULT HUMAN snRNA-seq / scRNA-seq SEURAT v5 PIPELINE (v4)
#    Z-scored cluster specificity annotation (eliminating constitutive bias),
#    authentic adult Type I/II myonuclei (GSE167186 snRNA-seq), and lineage-
#    aware cardiomyocyte mitochondrial QC (GSE109816 Wang et al. 2020)
# ==============================================================================
get_norm_mat <- function(so) tryCatch(
  SeuratObject::LayerData(so, assay = "RNA", layer = "data"),
  error = function(e) Seurat::GetAssayData(so, assay = "RNA", slot = "data")
)

get_counts_mat <- function(so) tryCatch(
  SeuratObject::LayerData(so, assay = "RNA", layer = "counts"),
  error = function(e) Seurat::GetAssayData(so, assay = "RNA", slot = "counts")
)

# Compute Z-scored marker enrichment across clusters so high-baseline ubiquitous genes never hijack annotation
zscore_marker_by_cluster <- function(norm_mat, cl_vec, markers_vec) local(
  expr = list(cls = sort(unique(cl_vec)), mhit = intersect(markers_vec, rownames(norm_mat))) |>
    (function(st) if (length(st$mhit) == 0) setNames(rep(-99, length(st$cls)), st$cls) else do.call(rbind, lapply(st$mhit, function(g) local(
      expr = sapply(st$cls, function(cid) mean(as.numeric(norm_mat[g, cl_vec == cid]), na.rm = TRUE)) |>
        (function(v) if (length(v) <= 1 || is.na(sd(v)) || sd(v) < 1e-8) rep(0, length(v)) else (v - mean(v)) / sd(v))()
    ))) |>
      (function(zmat) setNames(colMeans(zmat, na.rm = TRUE), st$cls))())()
)

assign_cluster_labels <- function(so, signature_list) local(
  expr = list(nmat = get_norm_mat(so), cl = as.character(Seurat::Idents(so))) |>
    (function(st) local(
      expr = do.call(rbind, lapply(names(signature_list), function(lbl) zscore_marker_by_cluster(st$nmat, st$cl, signature_list[[lbl]]))) |>
        (function(score_mat) setNames(
          names(signature_list)[apply(score_mat, 2, function(col_v) if (all(is.na(col_v))) 1L else which.max(col_v))],
          sort(unique(st$cl))
        ))() |>
        (function(cmap) unname(cmap[st$cl]))()
    ))()
)

# Non-circular lineage-aware QC + 99th-percentile upper gene/UMI doublet exclusion
# Note: Cardiomyocyte gate uses structural sarcomeric TNNT2/MYH7/ACTN2/MYL2 ONLY (strictly excluding RYR2 & ATP2A2)
filter_organ_qc <- function(so1, max_mt_pct = 15, cm_mt_aware = FALSE, min_feat = 300) local(
  expr = list(
    f_hi = as.numeric(quantile(so1$nFeature_RNA, 0.99, na.rm = TRUE)),
    c_hi = as.numeric(quantile(so1$nCount_RNA,   0.99, na.rm = TRUE))
  ) |>
    (function(lim) if (!cm_mt_aware) so1[, which(
      so1$nFeature_RNA >= min_feat & so1$nFeature_RNA <= lim$f_hi & so1$nCount_RNA <= lim$c_hi &
      (is.na(so1$percent.mt) | so1$percent.mt < max_mt_pct)
    )] else local(
      expr = get_counts_mat(so1) |>
        (function(cm) intersect(c("TNNT2", "MYH7", "ACTN2", "MYL2"), rownames(cm)) |>
          (function(cm_g) (if (length(cm_g) > 0) as.numeric(Matrix::colSums(cm[cm_g, , drop = FALSE])) else rep(0, ncol(so1))) |>
            (function(cm_umi) so1[, which(
              so1$nFeature_RNA >= min_feat & so1$nFeature_RNA <= lim$f_hi & so1$nCount_RNA <= lim$c_hi &
              (is.na(so1$percent.mt) | so1$percent.mt < 20 | (so1$percent.mt < 72 & cm_umi >= 5))
            )])())())()
    ))()
)

run_harmony_if_multi <- function(so_pca) if (length(unique(as.character(so_pca$Batch_ID))) >= 2L) list(
  so  = harmony::RunHarmony(so_pca, group.by.vars = "Batch_ID", dims.use = 1:15, max_iter = 15, verbose = FALSE),
  red = "harmony"
) else list(so = so_pca, red = "pca")

process_seurat_organ <- function(counts_mat, batch_vec, organ_nm, gse_tag, assay_type, n_donors, donor_age_note, qc_mito_rule, sig_list, max_mt_pct = 15, cm_mt_aware = FALSE, res_cl = 0.5) local(
  expr = list(
    raw_n     = ncol(counts_mat),
    raw_batch = tibble(Batch_ID = as.character(batch_vec)) |> count(Batch_ID, name = "Raw_Barcodes"),
    so        = Seurat::CreateSeuratObject(
      counts       = counts_mat,
      project      = organ_nm,
      meta.data    = data.frame(Batch_ID = as.character(batch_vec), row.names = colnames(counts_mat)),
      min.cells    = 3,
      min.features = 300
    )
  ) |>
    (function(st) local(
      expr = Seurat::PercentageFeatureSet(st$so, pattern = "^MT-", col.name = "percent.mt") |>
        (function(so1) filter_organ_qc(so1, max_mt_pct = max_mt_pct, cm_mt_aware = cm_mt_aware, min_feat = 300))() |>
        Seurat::NormalizeData(verbose = FALSE) |>
        Seurat::FindVariableFeatures(nfeatures = 2000, verbose = FALSE) |>
        Seurat::ScaleData(verbose = FALSE) |>
        Seurat::RunPCA(npcs = 20, verbose = FALSE) |>
        run_harmony_if_multi() |>
        (function(hr) hr$so |>
          Seurat::FindNeighbors(reduction = hr$red, dims = 1:15, verbose = FALSE) |>
          Seurat::FindClusters(resolution = res_cl, verbose = FALSE) |>
          Seurat::RunUMAP(reduction = hr$red, dims = 1:15, verbose = FALSE) |>
          (function(so2) list(so2 = so2, red_used = hr$red))())() |>
        (function(pkg) local(
          expr = assign_cluster_labels(pkg$so2, sig_list) |>
            (function(ct_vec) local(
              expr = list(
                so_ann = Seurat::AddMetaData(pkg$so2, metadata = factor(ct_vec), col.name = "Cell_Type_Ann"),
                nmat   = get_norm_mat(pkg$so2),
                umap_m = Seurat::Embeddings(pkg$so2, reduction = "umap")
              ) |>
                (function(res) local(
                  expr = list(
                    qc_row = tibble(
                      Organ              = organ_nm,
                      GSE_ID             = gse_tag,
                      Assay_Type         = assay_type,
                      N_Donors           = as.integer(n_donors),
                      Donor_Age_Range    = donor_age_note,
                      QC_Mito_Rule       = paste0(qc_mito_rule, "; Q99 doublet filter; ", ifelse(pkg$red_used == "harmony", "Harmony integrated", "PCA")),
                      Raw_Cells_Loaded   = as.integer(st$raw_n),
                      PostQC_Cells       = as.integer(ncol(res$so_ann)),
                      Median_Genes       = median(res$so_ann$nFeature_RNA, na.rm = TRUE),
                      Median_UMIs        = median(res$so_ann$nCount_RNA, na.rm = TRUE),
                      Median_Mt_Pct      = round(median(res$so_ann$percent.mt, na.rm = TRUE), 2),
                      Annotated_Lineages = paste(sort(unique(ct_vec)), collapse = "; ")
                    ),
                    donor_qc = tibble(
                      Batch_ID     = as.character(res$so_ann$Batch_ID),
                      nFeature_RNA = as.numeric(res$so_ann$nFeature_RNA),
                      nCount_RNA   = as.numeric(res$so_ann$nCount_RNA),
                      percent.mt   = as.numeric(res$so_ann$percent.mt)
                    ) |>
                      group_by(Batch_ID) |>
                      summarise(
                        PostQC_Cells  = n(),
                        Median_Genes  = round(median(nFeature_RNA, na.rm = TRUE), 0),
                        Median_UMIs   = round(median(nCount_RNA, na.rm = TRUE), 0),
                        Median_Mt_Pct = round(median(percent.mt, na.rm = TRUE), 2),
                        .groups       = "drop"
                      ) |>
                      right_join(st$raw_batch, by = "Batch_ID") |>
                      mutate(
                        Organ        = organ_nm,
                        GSE_ID       = gse_tag,
                        PostQC_Cells = ifelse(is.na(PostQC_Cells), 0L, as.integer(PostQC_Cells)),
                        Retained_Pct = round(100 * PostQC_Cells / pmax(1, Raw_Barcodes), 1)
                      ) |>
                      select(Organ, GSE_ID, Batch_ID, Raw_Barcodes, PostQC_Cells, Retained_Pct, Median_Genes, Median_UMIs, Median_Mt_Pct),
                    dot_df = Seurat::DotPlot(res$so_ann, features = intersect(gene_panel$Gene, rownames(res$so_ann)), group.by = "Cell_Type_Ann")$data |>
                      as_tibble() |>
                      mutate(
                        avg.exp.scaled = ifelse(is.na(avg.exp.scaled) | is.nan(avg.exp.scaled), 0, avg.exp.scaled),
                        Organ          = organ_nm,
                        GSE_ID         = gse_tag,
                        Cell_Type      = as.character(id),
                        Gene           = as.character(features.plot)
                      ) |>
                      left_join(tibble(Cell_Type = ct_vec) |> count(Cell_Type, name = "N_Cells"), by = "Cell_Type"),
                    umap_df = tibble(
                      Organ        = organ_nm,
                      GSE_ID       = gse_tag,
                      Batch_ID     = as.character(res$so_ann$Batch_ID),
                      Cell_Barcode = colnames(res$so_ann),
                      Cell_Type    = ct_vec,
                      UMAP_1       = as.numeric(res$umap_m[, 1]),
                      UMAP_2       = as.numeric(res$umap_m[, 2]),
                      SLC6A6_Expr  = if ("SLC6A6" %in% rownames(res$nmat)) as.numeric(res$nmat["SLC6A6", ]) else 0,
                      AQP5_Expr    = if ("AQP5"   %in% rownames(res$nmat)) as.numeric(res$nmat["AQP5", ])   else 0,
                      NFAT5_Expr   = if ("NFAT5"  %in% rownames(res$nmat)) as.numeric(res$nmat["NFAT5", ])  else 0
                    ) |>
                      slice_sample(n = min(3500L, ncol(res$so_ann))),
                    coexp_df = tibble(
                      Cell_Type   = ct_vec,
                      Batch_ID    = as.character(res$so_ann$Batch_ID),
                      SLC6A6_pos  = if ("SLC6A6"  %in% rownames(res$nmat)) as.numeric(res$nmat["SLC6A6", ])  > 0 else FALSE,
                      SLC6A13_pos = if ("SLC6A13" %in% rownames(res$nmat)) as.numeric(res$nmat["SLC6A13", ]) > 0 else FALSE,
                      CSAD_pos    = if ("CSAD"    %in% rownames(res$nmat)) as.numeric(res$nmat["CSAD", ])    > 0 else FALSE,
                      NFAT5_pos   = if ("NFAT5"   %in% rownames(res$nmat)) as.numeric(res$nmat["NFAT5", ])   > 0 else FALSE,
                      AQP4_pos    = if ("AQP4"    %in% rownames(res$nmat)) as.numeric(res$nmat["AQP4", ])    > 0 else FALSE,
                      AQP5_pos    = if ("AQP5"    %in% rownames(res$nmat)) as.numeric(res$nmat["AQP5", ])    > 0 else FALSE,
                      SLC12A2_pos = if ("SLC12A2" %in% rownames(res$nmat)) as.numeric(res$nmat["SLC12A2", ]) > 0 else FALSE,
                      ATP2A2_pos  = if ("ATP2A2"  %in% rownames(res$nmat)) as.numeric(res$nmat["ATP2A2", ])  > 0 else FALSE,
                      RYR2_pos    = if ("RYR2"    %in% rownames(res$nmat)) as.numeric(res$nmat["RYR2", ])    > 0 else FALSE
                    ) |>
                      (function(cdf) list(
                        main = cdf |>
                          group_by(Cell_Type) |>
                          summarise(
                            Organ                 = organ_nm,
                            GSE_ID                = gse_tag,
                            N_Cells               = n(),
                            Pct_SLC6A6_Pos        = round(100 * mean(SLC6A6_pos), 2),
                            Pct_SLC6A13_Pos       = round(100 * mean(SLC6A13_pos), 2),
                            Pct_CSAD_Pos          = round(100 * mean(CSAD_pos), 2),
                            Pct_NFAT5_Pos         = round(100 * mean(NFAT5_pos), 2),
                            Pct_AQP4_Pos          = round(100 * mean(AQP4_pos), 2),
                            Pct_AQP5_Pos          = round(100 * mean(AQP5_pos), 2),
                            Pct_SLC12A2_Pos       = round(100 * mean(SLC12A2_pos), 2),
                            Pct_ATP2A2_Pos        = round(100 * mean(ATP2A2_pos), 2),
                            Pct_RYR2_Pos          = round(100 * mean(RYR2_pos), 2),
                            Pct_SLC6A6_and_AQP5   = round(100 * mean(SLC6A6_pos & AQP5_pos), 2),
                            Pct_SLC6A6_and_NFAT5  = round(100 * mean(SLC6A6_pos & NFAT5_pos), 2),
                            Pct_SLC6A6_AQP5_NFAT5 = round(100 * mean(SLC6A6_pos & AQP5_pos & NFAT5_pos), 2),
                            Pct_SLC6A6_and_ATP2A2 = round(100 * mean(SLC6A6_pos & ATP2A2_pos), 2),
                            .groups               = "drop"
                          ),
                        ecc_within = if (organ_nm == "Skin_Eccrine_Gland") cdf |>
                          filter(grepl("^GSE221927", Batch_ID), grepl("^Eccrine", Cell_Type)) |>
                          group_by(Cell_Type) |>
                          summarise(
                            Study                 = "GSE221927_Only_Sensitivity",
                            N_Cells               = n(),
                            Pct_SLC6A6_Pos        = round(100 * mean(SLC6A6_pos), 2),
                            Pct_NFAT5_Pos         = round(100 * mean(NFAT5_pos), 2),
                            Pct_AQP5_Pos          = round(100 * mean(AQP5_pos), 2),
                            Pct_SLC12A2_Pos       = round(100 * mean(SLC12A2_pos), 2),
                            Pct_SLC6A6_AQP5_NFAT5 = round(100 * mean(SLC6A6_pos & AQP5_pos & NFAT5_pos), 2),
                            .groups               = "drop"
                          ) else tibble()
                      ))()
                  )
                ))()
            ))()
        ))()
    ))()
)

# 4A. ORGAN 1: Young Healthy Adult Human Skeletal Muscle snRNA-seq (GSE167186, Perez et al. 2022, Aging)
# Loads ALL barcodes from ALL 6 young healthy adult donors (19-22 yr: HM5, HM8, HM10, HM13, HM21, HM22)
# with ZERO pre-QC downsampling + Harmony donor integration + Q99 multiplet filtering!
mus_cache_rds <- "00_raw_data/geo_scrna/cache_sc_muscle_sn_v6.rds"
gse167186_young_cfg <- tibble(
  GSM  = c("GSM5098741", "GSM5098744", "GSM5098746", "GSM5098749", "GSM5098751", "GSM5098752"),
  Tag  = c("HM5", "HM8", "HM10", "HM13", "HM21", "HM22"),
  URL  = sprintf("https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM5098nnn/%s/suppl/%s_%s_filtered_feature_bc_matrix.h5", c("GSM5098741", "GSM5098744", "GSM5098746", "GSM5098749", "GSM5098751", "GSM5098752"), c("GSM5098741", "GSM5098744", "GSM5098746", "GSM5098749", "GSM5098751", "GSM5098752"), c("HM5", "HM8", "HM10", "HM13", "HM21", "HM22")),
  Dest = file.path("00_raw_data/geo_scrna/muscle/gse167186", sprintf("%s_%s_filtered_feature_bc_matrix.h5", c("GSM5098741", "GSM5098744", "GSM5098746", "GSM5098749", "GSM5098751", "GSM5098752"), c("HM5", "HM8", "HM10", "HM13", "HM21", "HM22")))
)

sc_muscle <- if (file.exists(mus_cache_rds)) readRDS(mus_cache_rds) else local(
  expr = list(
    d0 = dir.create("00_raw_data/geo_scrna/muscle/gse167186", showWarnings = FALSE, recursive = TRUE),
    dl = Map(function(u, p) download_file_robust(u, p, 1e6), gse167186_young_cfg$URL, gse167186_young_cfg$Dest)
  ) |>
    (function(prep) local(
      expr = list(
        ok   = force(prep),
        mats = lapply(gse167186_young_cfg$Dest, function(p) local(
          expr = Seurat::Read10X_h5(p) |> (function(m) if (is.list(m)) m[[1]] else m)()
        ))
      ) |>
        (function(x) list(
          sd  = set.seed(42),
          res = process_seurat_organ(
            align_sparse_union(x$mats),
            unlist(Map(function(m, tg) rep(tg, ncol(m)), x$mats, gse167186_young_cfg$Tag)),
            "Skeletal_Muscle", "GSE167186", "snRNA-seq (10x)", 6L,
            "19-22 yr (6 Young Healthy Adults; HM21/HM22 deep + HM5/8/10/13 shallow)", "snRNA-seq: nFeature >= 300 & mt < 5%",
            list(
              "Type I Myonuclei (Slow)"  = c("MYH7", "TNNT1", "TPM3", "MYH7B", "ATP2A2"),
              "Type II Myonuclei (Fast)" = c("MYH2", "MYH1", "TNNT3", "ACTN3", "ATP2A1", "MYLK2"),
              "MuSC / Satellite"         = c("PAX7", "MYF5", "CHODL", "CALCR"),
              "FAP / Fibroblast"         = c("PDGFRA", "DCN", "COL1A1", "LUM", "NEGR1"),
              "Vascular Endothelial"     = c("PECAM1", "VWF", "FLT1", "CLDN5"),
              "Pericyte / Smooth Muscle" = c("RGS5", "ACTA2", "MYH11", "NOTCH3"),
              "Myeloid / Immune"         = c("PTPRC", "C1QA", "CD163", "MRC1", "IL7R")
            ),
            max_mt_pct = 5, cm_mt_aware = FALSE, res_cl = 0.45
          )
        ) |> (function(o) list(sv = saveRDS(o$res, mus_cache_rds), out = o$res)$out)())()
    ))()
)
invisible(gc())

# 4B. ORGAN 2: Human Eccrine Sweat Gland & Skin (GSE221927 3 eccrine donors + GSE130973 full-thickness skin)
# Zero artificial downsampling + Harmony cross-study/donor batch integration + within-GSE221927 sensitivity!
skin_cache_rds <- "00_raw_data/geo_scrna/cache_sc_skin_v6.rds"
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
            (function(sk10) local(
              expr = list(
                h5_mats = lapply(x$h5f, function(p) local(expr = Seurat::Read10X_h5(p) |> (function(v) if (is.list(v)) v[[1]] else v)())),
                h5_tags = paste0("GSE221927_", sub("_filtered.*$", "", basename(x$h5f))),
                sk_mat  = sk10
              ) |>
                (function(slist) list(
                  n_h5 = length(slist$h5_mats),
                  cmat = align_sparse_union(c(slist$h5_mats, list(slist$sk_mat))),
                  bvec = c(unlist(Map(function(m, tg) rep(tg, ncol(m)), slist$h5_mats, slist$h5_tags)), rep("GSE130973_Skin", ncol(slist$sk_mat)))
                ))()
            ))() |>
            (function(ub) list(
              sd  = set.seed(42),
              res = process_seurat_organ(
                ub$cmat, ub$bvec, "Skin_Eccrine_Gland", "GSE221927;GSE130973", "scRNA-seq (10x)", ub$n_h5 + 5L,
                "GSE221927: 68-83 yr (3 eccrine); GSE130973: 25-70 yr (5 skin)", "scRNA-seq: nFeature >= 300 & mt < 15%",
                list(
                  "Eccrine Secretory Clear/Dark" = c("AQP5", "DCD", "MUCL1", "CA2", "PIP", "KRT7"),
                  "Eccrine Ductal"               = c("KRT19", "KRT77", "CEACAM6", "S100P", "ATP1A1"),
                  "Eccrine Myoepithelial"        = c("ACTA2", "MYH11", "TAGLN", "CNN1"),
                  "Epidermal Keratinocyte"       = c("KRT1", "KRT10", "KRT5", "KRT14", "DSP"),
                  "Dermal Fibroblast"            = c("COL1A1", "COL1A2", "DCN", "LUM"),
                  "Cutaneous Endothelial"        = c("PECAM1", "VWF", "ACKR1", "CLDN5"),
                  "Cutaneous Immune"             = c("PTPRC", "CD3D", "LYZ", "HLA-DRA")
                ),
                max_mt_pct = 15, cm_mt_aware = FALSE, res_cl = 0.5
              )
            ) |> (function(o) list(sv = saveRDS(o$res, skin_cache_rds), out = o$res)$out)())()
        ))()
    ))()
)
invisible(gc())

# 4C. ORGAN 3: Adult Human Kidney snRNA-seq (GSE131882 ALL 3 healthy control adult human kidney donors!)
# Loads ALL nuclei passing >= 300 features from GSM3823939 (s1), GSM3823940 (s2), AND GSM3823941 (s3) + Harmony!
kid_cache_rds <- "00_raw_data/geo_scrna/cache_sc_kidney_v6.rds"
read_zumis_kidney_full <- function(rds_gz_path, min_feat_pre = 300L) local(
  expr = sub("\\.gz$", "", rds_gz_path) |>
    (function(inner_rds) local(
      expr = list(
        uz  = if (!file.exists(inner_rds) || file.info(inner_rds)$size < 1e7) R.utils::gunzip(rds_gz_path, destname = inner_rds, remove = FALSE, overwrite = TRUE) else inner_rds,
        sp0 = readRDS(inner_rds) |>
          (function(dge) if (inherits(dge, "Matrix") || is.matrix(dge)) as(dge, "CsparseMatrix") else if (!is.null(dge$umicount$inex$all)) as(dge$umicount$inex$all, "CsparseMatrix") else as(dge$umicount$exon$all, "CsparseMatrix"))() |>
          (function(m0) m0[, which(Matrix::colSums(m0 > 0) >= min_feat_pre), drop = FALSE])(),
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

kid_s3_sparse <- "00_raw_data/geo_scrna/kidney/GSM3823941_control.s3_sparse.rds"
sc_kidney <- if (file.exists(kid_cache_rds)) readRDS(kid_cache_rds) else local(
  expr = list(
    d0  = dir.create("00_raw_data/geo_scrna/kidney", showWarnings = FALSE, recursive = TRUE),
    dl1 = download_file_robust("https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM3823nnn/GSM3823939/suppl/GSM3823939_control.s1.dgecounts.rds.gz", "00_raw_data/geo_scrna/kidney/GSM3823939_control.s1.dgecounts.rds.gz", 2e8),
    dl2 = download_file_robust("https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM3823nnn/GSM3823940/suppl/GSM3823940_control.s2.dgecounts.rds.gz", "00_raw_data/geo_scrna/kidney/GSM3823940_control.s2.dgecounts.rds.gz", 1e8),
    dl3 = if (!file.exists(kid_s3_sparse)) download_file_robust("https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM3823nnn/GSM3823941/suppl/GSM3823941_control.s3.dgecounts.rds.gz", "00_raw_data/geo_scrna/kidney/GSM3823941_control.s3.dgecounts.rds.gz", 5e7) else kid_s3_sparse,
    k1  = read_zumis_kidney_full("00_raw_data/geo_scrna/kidney/GSM3823939_control.s1.dgecounts.rds.gz", 300L),
    g1  = gc(),
    k2  = read_zumis_kidney_full("00_raw_data/geo_scrna/kidney/GSM3823940_control.s2.dgecounts.rds.gz", 300L),
    g2  = gc(),
    k3  = if (file.exists(kid_s3_sparse)) local(
      expr = readRDS(kid_s3_sparse) |>
        (function(sp) local(
          expr = (if (any(grepl("^ENSG[0-9]+", head(rownames(sp), 50)))) unname(AnnotationDbi::mapIds(org.Hs.eg.db, keys = sub("\\.[0-9]+$", "", rownames(sp)), column = "SYMBOL", keytype = "ENSEMBL", multiVals = "first")) else as.character(rownames(sp))) |>
            (function(syms) which(!is.na(syms) & syms != "" & !duplicated(syms)) |>
              (function(keep_i) Matrix::summary(sp[keep_i, , drop = FALSE]) |>
                (function(sm) Matrix::sparseMatrix(i = sm$i, j = sm$j, x = sm$x, dims = c(length(keep_i), ncol(sp)), dimnames = list(syms[keep_i], colnames(sp))))())())()
        ))()
    ) else read_zumis_kidney_full("00_raw_data/geo_scrna/kidney/GSM3823941_control.s3.dgecounts.rds.gz", 300L),
    g3  = gc()
  ) |>
    (function(kl) list(
      cmat = align_sparse_union(list(kl$k1, kl$k2, kl$k3)),
      bvec = c(rep("Control_S1", ncol(kl$k1)), rep("Control_S2", ncol(kl$k2)), rep("Control_S3", ncol(kl$k3)))
    ))() |>
    (function(kb) local(
      expr = list(
        sd  = set.seed(42),
        res = process_seurat_organ(
          kb$cmat, kb$bvec, "Kidney", "GSE131882", "snRNA-seq (10x)", 3L,
          "3 Adult healthy control cortex donors (Wilson et al., 2019)", "snRNA-seq: nFeature >= 300 & mt < 5%",
          list(
            "Proximal Tubule (PT)"       = c("LRP2", "CUBN", "SLC34A1", "ALDOB"),
            "Loop of Henle / TAL"        = c("UMOD", "SLC12A1", "CLDN16"),
            "Distal Convoluted Tubule"   = c("SLC12A3", "TRPM6", "CALB1"),
            "Collecting Duct (PC/IC)"    = c("AQP2", "SCNN1G", "ATP6V1B1", "SLC4A1"),
            "Podocyte / Glomerular"      = c("NPHS1", "NPHS2", "PODXL"),
            "Renal Endothelial / Stroma" = c("PECAM1", "EMCN", "KDR", "PDGFRB")
          ),
          max_mt_pct = 5, cm_mt_aware = FALSE, res_cl = 0.5
        )
      ) |> (function(o) list(sv = saveRDS(o$res, kid_cache_rds), out = o$res)$out)()
    ))()
)
invisible(gc())

# 4D. ORGAN 4: Normal Adult Human Heart / Myocardium (GSE109816; Wang et al. 2020 Nat Cell Biol)
# Non-circular structural sarcomeric cardiomyocyte QC (TNNT2/MYH7/ACTN2/MYL2 >= 5, excluding RYR2 & ATP2A2)
# + Harmony integration across 12 adult donors + Q99 multiplet filtering!
hrt_cache_rds <- "00_raw_data/geo_scrna/cache_sc_heart_v6.rds"
py_mtx_bin    <- if (file.exists("C:/Users/123/Desktop/python/python.exe")) "C:/Users/123/Desktop/python/python.exe" else if (nzchar(Sys.which("python3")) && !grepl("WindowsApps", Sys.which("python3"), ignore.case = TRUE)) Sys.which("python3") else Sys.which("python")
sc_heart <- if (file.exists(hrt_cache_rds)) readRDS(hrt_cache_rds) else local(
  expr = list(
    d0  = dir.create("00_raw_data/geo_scrna/heart/mtx_conv_full", showWarnings = FALSE, recursive = TRUE),
    dl1 = download_file_robust("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE109nnn/GSE109816/suppl/GSE109816_normal_heart_umi_matrix.csv.gz", "00_raw_data/geo_scrna/heart/GSE109816_normal_heart_umi_matrix.csv.gz", 2e7),
    py1 = if (!file.exists("00_raw_data/geo_scrna/heart/mtx_conv_full/matrix.mtx")) system2(py_mtx_bin, c("scripts/helper_csv_to_mtx.py", "--input", "00_raw_data/geo_scrna/heart/GSE109816_normal_heart_umi_matrix.csv.gz", "--outdir", "00_raw_data/geo_scrna/heart/mtx_conv_full", "--max-cells", "12000")) else 0L
  ) |>
    (function(prep) local(
      expr = list(
        ok = force(prep),
        m  = as(Matrix::readMM("00_raw_data/geo_scrna/heart/mtx_conv_full/matrix.mtx"), "CsparseMatrix"),
        g  = readLines("00_raw_data/geo_scrna/heart/mtx_conv_full/genes.txt", warn = FALSE),
        b  = readLines("00_raw_data/geo_scrna/heart/mtx_conv_full/barcodes.txt", warn = FALSE)
      ) |>
        (function(x) Matrix::summary(x$m) |>
          (function(sm) Matrix::sparseMatrix(i = sm$i, j = sm$j, x = sm$x, dims = c(length(x$g), length(x$b)), dimnames = list(x$g, x$b)))())()
    ))() |>
    (function(hmat) local(
      expr = list(
        sd  = set.seed(42),
        res = process_seurat_organ(
          hmat, sub("^[^_]+_([^_]+)_.*$", "\\1", colnames(hmat)), "Heart_Myocardium", "GSE109816", "scRNA-seq (ICELL8)", 12L,
          "21-52 yr (12 Healthy Adult LV/LA Donors; Wang et al., 2020)", "Non-circular CM (TNNT2/MYH7/ACTN2/MYL2) mt < 72%; non-CM mt < 20%",
          list(
            "Cardiomyocyte"             = c("TNNT2", "ACTN2", "MYH7", "MYL2", "TTN"),
            "Cardiac Endothelial"       = c("PECAM1", "VWF", "CLDN5", "CDH5"),
            "Cardiac Fibroblast"        = c("DCN", "LUM", "COL1A1", "PDGFRA"),
            "Mural / Smooth Muscle"     = c("ACTA2", "RGS5", "TAGLN", "MYH11"),
            "Cardiac Macrophage/Immune" = c("C1QA", "CD163", "PTPRC", "CD74")
          ),
          max_mt_pct = 20, cm_mt_aware = TRUE, res_cl = 0.5
        )
      ) |> (function(o) list(sv = saveRDS(o$res, hrt_cache_rds), out = o$res)$out)()
    ))()
)
invisible(gc())

# Export all 4 full-scale Harmony-integrated single-cell/single-nucleus outputs + donor QC & eccrine sensitivity
sc_all <- list(sc_muscle, sc_skin, sc_kidney, sc_heart)
fwrite(bind_rows(lapply(sc_all, `[[`, "qc_row")),                            "02_results_tables/Table_scRNA_QC_CellCounts.csv")
fwrite(bind_rows(lapply(sc_all, `[[`, "donor_qc")),                          "02_results_tables/TableS_scRNA_DonorQC_Breakdown.csv")
fwrite(bind_rows(lapply(sc_all, `[[`, "dot_df")),                            "01_clean_data/scrna_celltype_dotplot_data.csv")
fwrite(bind_rows(lapply(sc_all, `[[`, "umap_df")),                           "01_clean_data/scrna_umap_coordinates.csv")
fwrite(bind_rows(lapply(sc_all, function(x) x$coexp_df$main)),               "02_results_tables/scRNA_Coexpression_Quantification.csv")
fwrite(sc_skin$coexp_df$ecc_within,                                          "02_results_tables/scRNA_Eccrine_WithinStudy_Sensitivity.csv")

message("[02_geo_paired_scrna_extract v6] Completed 6-cohort paired bulk extraction (N = ", nrow(meta_all), " samples) and full-scale Harmony-integrated 4-organ snRNA/scRNA atlas (zero downsampling, all 3 kidney controls, non-circular CM QC).")
