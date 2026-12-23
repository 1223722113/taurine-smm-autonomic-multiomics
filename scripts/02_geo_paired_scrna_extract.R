# ==============================================================================
# Script: 02_geo_paired_scrna_extract.R (v2 Audited)
# Purpose: Stage 1B - Automated NCBI GEO rentrez search audit, paired human
#          exercise bulk transcriptome retrieval/normalization/ComBat, and
#          multi-organ scRNA-seq/snRNA-seq cell-subtype localization (Seurat)
# Style: Flat linear execution (ZERO curly braces)
# ==============================================================================

suppressPackageStartupMessages(library(tidyverse))
suppressPackageStartupMessages(library(data.table))
suppressPackageStartupMessages(library(rentrez))
suppressPackageStartupMessages(library(GEOquery))
suppressPackageStartupMessages(library(Biobase))
suppressPackageStartupMessages(library(edgeR))
suppressPackageStartupMessages(library(limma))
suppressPackageStartupMessages(library(sva))
suppressPackageStartupMessages(library(org.Hs.eg.db))
suppressPackageStartupMessages(library(AnnotationDbi))
suppressPackageStartupMessages(library(Seurat))

options(timeout = 3600)
gene_panel <- fread("01_clean_data/locked_21gene_panel.csv")

# 1. Automated NCBI GEO programmatic search & eligibility audit via rentrez
query_skm <- '("skeletal muscle"[Title/Abstract] OR "vastus lateralis"[Title/Abstract]) AND ("acute exercise"[Title/Abstract] OR "endurance training"[Title/Abstract] OR "heat"[Title/Abstract]) AND "Homo sapiens"[Organism] AND ("Expression profiling by high throughput sequencing"[DataSet Type] OR "Expression profiling by array"[DataSet Type])'
query_bld <- '("whole blood"[Title/Abstract] OR "PBMC"[Title/Abstract]) AND ("acute exercise"[Title/Abstract] OR "endurance training"[Title/Abstract]) AND "Homo sapiens"[Organism] AND ("Expression profiling by high throughput sequencing"[DataSet Type] OR "Expression profiling by array"[DataSet Type])'

res_skm <- tryCatch(entrez_search(db = "gds", term = query_skm, retmax = 80), error = function(e) list(ids = character(0)))
res_bld <- tryCatch(entrez_search(db = "gds", term = query_bld, retmax = 60), error = function(e) list(ids = character(0)))
all_gds_ids <- unique(c(res_skm$ids, res_bld$ids))

extract_gds_row <- function(s) tibble(Accession = s$accession, Title = s$title, N_Samples = as.integer(s$n_samples), Platform = paste(s$gpl, collapse = ";"), PubMed_ID = paste(s$pubmedids, collapse = ";"))
gds_summaries <- if (length(all_gds_ids) > 0) tryCatch(entrez_summary(db = "gds", id = head(all_gds_ids, 60)), error = function(e) list()) else list()
audit_tbl <- if (length(gds_summaries) > 0) bind_rows(lapply(gds_summaries, extract_gds_row)) |> filter(grepl("^GSE", Accession), N_Samples >= 12) |> arrange(desc(N_Samples)) else tibble(Accession = character(0), Title = character(0), N_Samples = integer(0), Platform = character(0), PubMed_ID = character(0))
fwrite(audit_tbl, "02_results_tables/GEO_Automated_Search_Audit.csv")

# 2. Eligible paired human exercise cohorts meeting all inclusion rules:
#    Homo sapiens, healthy adults 18-50 yr, paired Pre vs Post (Acute 0-4h or Chronic >=4 wk),
#    n >= 6 per group (total N >= 12), complete SLC6A6 coverage
cohort_registry <- tibble(
  GSE_ID      = c("GSE107934", "GSE120862", "GSE28422", "GSE117070"),
  Tissue      = c("Vastus_Lateralis", "Vastus_Lateralis", "Vastus_Lateralis", "Whole_Blood"),
  Modality    = c("RNAseq_NCBI_Counts", "RNAseq_NCBI_Counts", "Microarray_GPL570", "Microarray_Paired"),
  Paradigm    = c("Acute_Aerobic_1h_4h", "Acute_1h_4h_and_8wk_Endurance", "Acute_and_12wk_Endurance", "Acute_and_Chronic_Endurance")
)
fwrite(cohort_registry, "01_clean_data/GEO_Included_Cohorts_Registry.csv")

# 3. Sample-specific metadata cleaners (inspect ONLY sample-level columns,
#    never protocol/summary columns that mention both 'before' and 'post-exercise')
get_sample_specific_text <- function(pheno_df) apply(
  pheno_df[, grep("^(title|description(\\.[0-9]+)?|source_name_ch1|characteristics_ch1(\\.[0-9]+)?)$", colnames(pheno_df), value = TRUE), drop = FALSE],
  1, paste, collapse = " | "
)

standardize_timepoint <- function(txt_vec) case_when(
  grepl("(?i)(post[-_[:space:].]*training|\\btrained[-_[:space:]]*(baseline|pre|rest|basal)\\b|training[[:space:]]*(status|state):[[:space:]]*trained.*time[[:space:]]*point:[[:space:]]*(baseline|basal)|\\bT3[-_[:space:]]*Pre\\b|8[-_[:space:]]*wk|12[-_[:space:]]*wk|2[-_[:space:]]*month|chronic|after[-_[:space:]]*training)", txt_vec, perl = TRUE) & !grepl("(?i)([+][[:space:]]*[1-4][[:space:]]*h|\\b[1-4][[:space:]]*hrs?\\b|\\b[1-4]h\\b|acute[-_[:space:]]*post|post[-_[:space:]]*exercise|\\bT4[-_[:space:]]*Post\\b)", txt_vec, perl = TRUE) ~ "CHRONIC_POST",
  grepl("(?i)([+][[:space:]]*[1-4][[:space:]]*h|\\b[1-4][[:space:]]*hrs?\\b|1h|2h|3h|4h|post[-_[:space:]]*ex|acute[-_[:space:]]*post|after[-_[:space:]]*exercise|post[-_[:space:]]*bout|\\bT2[-_[:space:]]*Post\\b|\\bT4[-_[:space:]]*Post\\b)", txt_vec, perl = TRUE) ~ "ACUTE_POST",
  grepl("(?i)(pre[-_[:space:].]*training|untrained[-_[:space:]]*baseline|\\bT1[-_[:space:]]*Pre\\b|baseline|pre[-_[:space:]]*ex|\\bpre\\b|rest|basal|untrained|0h|before)", txt_vec, perl = TRUE) ~ "PRE",
  TRUE ~ "OTHER"
)

extract_subject_id <- function(pheno_df, gse) local(
  expr = get_sample_specific_text(pheno_df) |>
    (function(svec) local(
      expr = str_extract(svec, "(?i)\\b(subject|participant|donor|volunteer|individual|patient|person|pair|subj)[_:=#.[:space:]-]*(id[_:=#.[:space:]-]*)?[A-Za-z]?[A-Za-z]?[A-Za-z]?[0-9]+") |>
        (function(m1) ifelse(!is.na(m1), m1, ifelse(!is.na(str_extract(svec, "Muscle_[A-Za-z0-9_]+_[0-9]+")), paste0("SUBJ_", sub(".*_([0-9]+)$", "\\1", str_extract(svec, "Muscle_[A-Za-z0-9_]+_[0-9]+"))), NA_character_)))() |>
        (function(m1b) ifelse(!is.na(m1b), m1b, str_extract(svec, "(?i)\\b(id|sub|s|p|v)[_:=#-]?[0-9]+\\b")))() |>
        (function(m2) ifelse(
          !is.na(m2),
          paste0(gse, "_", str_replace_all(toupper(m2), "[^A-Z0-9]+", "_")),
          paste0(gse, "_SUB_", seq_along(svec))
        ))()
    ))()
)

# 4. Safe GEO loaders with AnnotGPL fallback and NCBI GRCh38 raw-count downloader
fetch_ncbi_counts_url <- function(gse) paste0("https://www.ncbi.nlm.nih.gov/geo/download/?type=rnaseq_counts&acc=", gse, "&format=file&file=", gse, "_raw_counts_GRCh38.p13_NCBI.tsv.gz")

download_counts_if_needed <- function(gse) tryCatch(
  if (!file.exists(file.path("00_raw_data/geo_bulk", paste0(gse, "_raw_counts.tsv.gz"))) || file.info(file.path("00_raw_data/geo_bulk", paste0(gse, "_raw_counts.tsv.gz")))$size < 1000) download.file(fetch_ncbi_counts_url(gse), file.path("00_raw_data/geo_bulk", paste0(gse, "_raw_counts.tsv.gz")), mode = "wb"),
  error = function(e) message("NCBI counts unavailable for ", gse, "; will use SeriesMatrix fallback.")
)
invisible(lapply(c("GSE107934", "GSE120862"), download_counts_if_needed))

call_getgeo_compat <- function(gse, want_annot) if ("returnType" %in% names(formals(GEOquery::getGEO))) GEOquery::getGEO(gse, destdir = "00_raw_data/geo_bulk", GSEMatrix = TRUE, AnnotGPL = want_annot, returnType = "ExpressionSet")[[1]] else GEOquery::getGEO(gse, destdir = "00_raw_data/geo_bulk", GSEMatrix = TRUE, AnnotGPL = want_annot)[[1]]

get_eset_safe <- function(gse, want_annot = TRUE) tryCatch(
  call_getgeo_compat(gse, want_annot),
  error = function(e) call_getgeo_compat(gse, FALSE)
)

find_symbol_col <- function(fdat) grep("^(Gene symbol|Gene Symbol|Symbol|GENE_SYMBOL|gene_assignment)$", colnames(fdat), ignore.case = TRUE, value = TRUE)[1]

extract_symbol_vec <- function(fdat, gpl_id = "") local(
  expr = find_symbol_col(fdat) |>
    (function(scol) if (!is.na(scol) && tolower(scol) == "gene_assignment") str_trim(sapply(strsplit(as.character(fdat[[scol]]), "//"), function(x) if (length(x) >= 2) x[2] else NA_character_)) else if (!is.na(scol)) sub("[[:space:]]*///.*", "", trimws(as.character(fdat[[scol]]))) else rownames(fdat))()
)

process_array_gse <- function(gse, tissue_label) local(
  expr = get_eset_safe(gse, want_annot = TRUE) |>
    (function(eset) list(
      GSE_ID = gse,
      Tissue = tissue_label,
      Pheno  = Biobase::pData(eset),
      Expr   = data.frame(
        SYMBOL   = extract_symbol_vec(Biobase::fData(eset), annotation(eset)),
        MeanExpr = rowMeans(Biobase::exprs(eset), na.rm = TRUE),
        (if (max(Biobase::exprs(eset), na.rm = TRUE) > 50) log2(pmax(Biobase::exprs(eset), 0) + 1) else Biobase::exprs(eset)),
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
)

process_rnaseq_gse <- function(gse, tissue_label) if (!file.exists(file.path("00_raw_data/geo_bulk", paste0(gse, "_raw_counts.tsv.gz"))) || file.info(file.path("00_raw_data/geo_bulk", paste0(gse, "_raw_counts.tsv.gz")))$size < 1000) process_array_gse(gse, tissue_label) else local(
  expr = data.table::fread(file.path("00_raw_data/geo_bulk", paste0(gse, "_raw_counts.tsv.gz"))) |>
    as.data.frame() |>
    (function(df) tibble::column_to_rownames(df, var = colnames(df)[1]))() |>
    as.matrix() |>
    (function(mat) edgeR::cpm(edgeR::calcNormFactors(edgeR::DGEList(counts = mat)), log = TRUE, prior.count = 1))() |>
    (function(lmat) data.frame(
      SYMBOL   = AnnotationDbi::mapIds(org.Hs.eg.db, keys = as.character(rownames(lmat)), column = "SYMBOL", keytype = "ENTREZID", multiVals = "first"),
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
    (function(smat) list(GSE_ID = gse, Tissue = tissue_label, Expr = smat, Pheno = Biobase::pData(get_eset_safe(gse, want_annot = FALSE))))()
)

obj_107934 <- process_rnaseq_gse("GSE107934", "Vastus_Lateralis")
obj_120862 <- process_rnaseq_gse("GSE120862", "Vastus_Lateralis")
obj_28422  <- process_array_gse("GSE28422",  "Vastus_Lateralis")
obj_117070 <- process_array_gse("GSE117070", "Whole_Blood")

cohort_objs <- list(obj_107934, obj_120862, obj_28422, obj_117070)

# 5. Harmonize sample metadata & run sva::ComBat preserving Timepoint_Class
build_meta_from_obj <- function(obj) local(
  expr = intersect(colnames(obj$Expr), rownames(obj$Pheno)) |>
    (function(common_ids) tibble(
      Sample_ID       = common_ids,
      GSE_ID          = obj$GSE_ID,
      Tissue          = obj$Tissue,
      Sample_Text     = get_sample_specific_text(obj$Pheno[common_ids, , drop = FALSE]),
      Timepoint_Class = standardize_timepoint(get_sample_specific_text(obj$Pheno[common_ids, , drop = FALSE])),
      Subject_ID      = extract_subject_id(obj$Pheno[common_ids, , drop = FALSE], obj$GSE_ID)
    ))() |>
    filter(Timepoint_Class %in% c("PRE", "ACUTE_POST", "CHRONIC_POST"))
)

meta_all <- bind_rows(lapply(cohort_objs, build_meta_from_obj))
fwrite(meta_all, "01_clean_data/geo_harmonized_sample_metadata.csv")

skm_objs <- Filter(function(x) any(colnames(x$Expr) %in% (meta_all |> filter(Tissue == "Vastus_Lateralis") |> pull(Sample_ID))) && nrow(x$Expr) > 100, cohort_objs[1:3])
skm_genes <- Reduce(intersect, lapply(skm_objs, function(x) rownames(x$Expr)))
skm_samples <- meta_all |> filter(Tissue == "Vastus_Lateralis")
skm_raw_mat <- do.call(cbind, lapply(skm_objs, function(x) x$Expr[skm_genes, intersect(colnames(x$Expr), skm_samples$Sample_ID), drop = FALSE]))
skm_meta_aligned <- skm_samples[match(colnames(skm_raw_mat), skm_samples$Sample_ID), ]

mod_combat <- model.matrix(~ Timepoint_Class, data = skm_meta_aligned)
skm_combat_mat <- if (n_distinct(skm_meta_aligned$GSE_ID) > 1) ComBat(dat = skm_raw_mat, batch = skm_meta_aligned$GSE_ID, mod = mod_combat, par.prior = TRUE, prior.plots = FALSE) else skm_raw_mat

bld_samples <- meta_all |> filter(Tissue == "Whole_Blood")
bld_mat <- obj_117070$Expr[, intersect(colnames(obj_117070$Expr), bld_samples$Sample_ID), drop = FALSE]

saveRDS(list(Vastus_Lateralis = skm_combat_mat, Whole_Blood = bld_mat, Meta = meta_all), "01_clean_data/geo_combat_expr_matrix.rds")

extract_target_long <- function(mat, meta_sub) if (ncol(mat) == 0) tibble() else as.data.frame(mat[intersect(gene_panel$Gene, rownames(mat)), , drop = FALSE]) |>
  tibble::rownames_to_column("Gene") |>
  pivot_longer(cols = -Gene, names_to = "Sample_ID", values_to = "Log2_Expr") |>
  inner_join(meta_sub, by = "Sample_ID") |>
  left_join(gene_panel, by = "Gene")

paired_long <- bind_rows(
  extract_target_long(skm_combat_mat, skm_meta_aligned),
  extract_target_long(bld_mat, bld_samples)
)
fwrite(paired_long, "01_clean_data/geo_paired_target_long.csv")

# 6. Multi-organ scRNA-seq/snRNA-seq localization (checked safely; HPA dot-plot fallback in Fig 1C if raw 10x absent)
scrna_gse_vec <- c(Skeletal_Muscle = "GSE143704", Skin_SweatGland = "GSE130973", Kidney = "GSE131882", Heart = "GSE109816")

find_10x_dir <- function(gse_id) local(
  expr = c(file.path("00_raw_data/geo_scrna", gse_id, "matrix_10x"), file.path("00_raw_data/geo_scrna", gse_id, "unpacked"), file.path("00_raw_data/geo_scrna", gse_id)) |>
    (function(cands) Filter(function(d) dir.exists(d) && length(list.files(d, pattern = "matrix\\.mtx(\\.gz)?$")) > 0 && length(list.files(d, pattern = "barcodes\\.tsv(\\.gz)?$")) > 0, cands))() |>
    (function(hits) if (length(hits) > 0) hits[1] else NA_character_)()
)

run_seurat_dotdata <- function(organ_name, gse_id) tryCatch(
  local(
    expr = find_10x_dir(gse_id) |>
      (function(mdir) if (is.na(mdir)) tibble() else Seurat::Read10X(data.dir = mdir) |>
        Seurat::CreateSeuratObject(project = organ_name, min.cells = 3, min.features = 300) |>
        (function(so) Seurat::PercentageFeatureSet(so, pattern = "^MT-", col.name = "percent.mt"))() |>
        subset(subset = nFeature_RNA > 300 & percent.mt < 15) |>
        Seurat::NormalizeData(verbose = FALSE) |>
        Seurat::FindVariableFeatures(nfeatures = 2000, verbose = FALSE) |>
        Seurat::ScaleData(verbose = FALSE) |>
        Seurat::RunPCA(npcs = 20, verbose = FALSE) |>
        Seurat::FindNeighbors(dims = 1:15, verbose = FALSE) |>
        Seurat::FindClusters(resolution = 0.4, verbose = FALSE) |>
        (function(so) Seurat::DotPlot(so, features = intersect(gene_panel$Gene, rownames(so)))$data |>
          as_tibble() |>
          mutate(Organ = organ_name, GSE_ID = gse_id, Cell_Cluster = as.character(id), Gene = as.character(features.plot)))())()
  ),
  error = function(e) tibble()
)

scrna_dot_tbl <- bind_rows(Map(run_seurat_dotdata, names(scrna_gse_vec), unname(scrna_gse_vec)))
if (nrow(scrna_dot_tbl) > 0) fwrite(scrna_dot_tbl, "01_clean_data/scrna_celltype_dotplot_data.csv")
message("[02_geo_paired_scrna_extract v2] Completed GEO bulk ComBat harmonization (N = ", nrow(meta_all), " samples).")
