# ==============================================================================
# Script: 02b_refresh_adult_muscle_scrna.R (v3 audit fix)
# Purpose: Rebuild ONLY the skeletal muscle scRNA/snRNA organ using the two ADULT
#          GSE147457 donors (GSM4431299 Adt Yr34, GSM4431300 Adt Yr42) + GSE143704,
#          then splice the refreshed rows into the existing 4-organ output CSVs
#          (skin/eccrine, kidney and heart rows are kept unchanged).
# Note: Auto-composed from scripts/02_geo_paired_scrna_extract.R (same functions).
# Style: Flat linear execution (ZERO curly braces)
# ==============================================================================

suppressPackageStartupMessages(library(tidyverse))
suppressPackageStartupMessages(library(data.table))
suppressPackageStartupMessages(library(Matrix))
suppressPackageStartupMessages(library(Seurat))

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

gene_panel <- fread("01_clean_data/locked_21gene_panel.csv")
set.seed(42)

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

invisible(gc())

# ==============================================================================
# SPLICE REFRESHED ADULT SKELETAL MUSCLE ROWS INTO EXISTING 4-ORGAN OUTPUTS
# ==============================================================================
splice_organ_rows <- function(path_str, new_df) fread(path_str) |>
  as_tibble() |>
  filter(Organ != "Skeletal_Muscle") |>
  (function(old_df) bind_rows(mutate(new_df, across(everything(), identity)), old_df))() |>
  (function(out_df) list(w = fwrite(out_df, path_str), n = nrow(out_df)))()

splice_log <- list(
  qc   = splice_organ_rows("02_results_tables/Table_scRNA_QC_CellCounts.csv",         sc_muscle$qc_row),
  dot  = splice_organ_rows("01_clean_data/scrna_celltype_dotplot_data.csv",           sc_muscle$dot_df),
  umap = splice_organ_rows("01_clean_data/scrna_umap_coordinates.csv",                sc_muscle$umap_df),
  coex = splice_organ_rows("02_results_tables/scRNA_Coexpression_Quantification.csv", sc_muscle$coexp_df)
)
print(sc_muscle$qc_row)
print(sc_muscle$coexp_df)
message("[02b_refresh_adult_muscle_scrna] Spliced adult-only skeletal muscle rows: ", paste(names(splice_log), sapply(splice_log, `[[`, "n"), sep = "=", collapse = ", "))
