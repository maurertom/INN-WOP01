# Export the Yan et al. Nat Genet 2025 Seurat object to plain files for _build_h5ad.py.
#
#   Yan Y, Sun D, Hu J, Chen Y, ... Zhang P. "Multi-omic profiling highlights factors
#   associated with resistance to immuno-chemotherapy in non-small-cell lung cancer."
#   Nat Genet 2025;57:126-139. doi 10.1038/s41588-024-01998-y. Raw data GSA-human HRA002509.
#
#   R --vanilla --no-echo -f _export_rds.R
#
# The slots are exported one by one rather than with SeuratDisk::Convert(), which writes `counts` into `.raw` and
# `data` into X. The object is a plain v3 `Assay` with integer counts, so the dgCMatrix slots can be written as they
# are and rebuilt exactly in Python. Its dimensions and structure are asserted, so a different download stops here
# instead of producing a different h5ad.

suppressPackageStartupMessages({
  library(Matrix)
  library(SeuratObject)
  library(data.table)
  library(tools)
})

DATA_DIR <- Sys.getenv("INNWOP_DATA_DIR")

RDS <- file.path(DATA_DIR, "NSCLC-singlecell-all_new.rds")
OUT <- file.path(DATA_DIR, "INNWOP/HRA002509/export")
N_GENES <- 31272L
N_CELLS <- 232080L

log_msg <- function(...) cat(format(Sys.time(), "[%H:%M:%S]"), ..., "\n")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

log_msg("md5 of", RDS)
md5 <- unname(tools::md5sum(RDS))
log_msg("readRDS ...")
obj <- readRDS(RDS)

# the object
stopifnot(inherits(obj, "Seurat"))
stopifnot(identical(names(obj@assays), "RNA"))
stopifnot(class(obj@assays$RNA)[1] == "Assay")            # v3/v4 Assay, not Assay5
cm <- obj@assays$RNA@counts
dm <- obj@assays$RNA@data
stopifnot(inherits(cm, "dgCMatrix"), inherits(dm, "dgCMatrix"))
stopifnot(all(dim(cm) == c(N_GENES, N_CELLS)), all(dim(dm) == dim(cm)))
stopifnot(identical(rownames(cm), rownames(dm)), identical(colnames(cm), colnames(dm)))
stopifnot(identical(colnames(cm), rownames(slot(obj, "meta.data"))))
stopifnot(!anyDuplicated(rownames(cm)), !anyDuplicated(colnames(cm)))
# counts are integers stored as doubles; int32 is lossless
stopifnot(all(cm@x == round(cm@x)), min(cm@x) >= 1, max(cm@x) < .Machine$integer.max)
stopifnot(length(cm@x) < .Machine$integer.max)            # p fits int32
log_msg(sprintf("counts %d x %d, nnz %s, max %d", nrow(cm), ncol(cm),
                format(length(cm@x), big.mark = ","), as.integer(max(cm@x))))

# the matrix: dgCMatrix slots as they are
wb <- function(v, f) {
  con <- file(file.path(OUT, f), "wb")
  writeBin(as.integer(v), con, size = 4L, endian = "little")
  close(con)
}
wb(cm@i, "counts_i.int32")
wb(cm@p, "counts_p.int32")
wb(cm@x, "counts_x.int32")
writeLines(rownames(cm), file.path(OUT, "features.txt"))
writeLines(colnames(cm), file.path(OUT, "barcodes.txt"))
log_msg("matrix slots written")

# obs, with R's factor level order
md <- slot(obj, "meta.data")
fac <- names(md)[vapply(md, is.factor, logical(1))]
lev <- rbindlist(lapply(fac, function(c)
  data.table(column = c, level = levels(md[[c]]), order = seq_along(levels(md[[c]])))))
fwrite(lev, file.path(OUT, "obs_factor_levels.csv"))
obs <- as.data.table(md, keep.rownames = "cell_id")
for (c in fac) obs[[c]] <- as.character(obs[[c]])
fwrite(obs, file.path(OUT, "obs.csv"))

# tallies the build must reproduce
tab <- rbindlist(lapply(c("Sample", "Patient", "Timepoint", "PathRes", "lineage", "major", "minor"),
  function(c) { t <- table(md[[c]]); data.table(column = c, value = names(t), n = as.integer(t)) }))
fwrite(tab, file.path(OUT, "check_tables.csv"))
log_msg("obs written:", ncol(md), "columns,", length(fac), "factors")

# embeddings
for (r in names(obj@reductions)) {
  e <- obj@reductions[[r]]@cell.embeddings
  # element-wise: identical() fails here on an attribute only (same names, same order, checked)
  stopifnot(length(rownames(e)) == ncol(cm), all(rownames(e) == colnames(cm)))
  fwrite(as.data.table(e), file.path(OUT, paste0("emb_", r, ".csv")))
}
log_msg("embeddings:", paste(names(obj@reductions), collapse = ", "))

# var
writeLines(slot(obj@assays$RNA, "var.features"), file.path(OUT, "var_features.txt"))
fwrite(as.data.table(slot(obj@assays$RNA, "meta.features"), keep.rownames = "gene"),
       file.path(OUT, "meta_features.csv"))

# R's log-normalized `data`, summed per cell: _build_h5ad.py recomputes X from the counts and must match these for
# every cell
fwrite(data.table(cell_id = colnames(dm),
                  counts_sum = Matrix::colSums(cm),
                  data_sum = Matrix::colSums(dm),
                  data_sumsq = Matrix::colSums(dm^2)),
       file.path(OUT, "check_data_colsums.csv"))

# manifest
man <- data.table(
  # column is `item`, not `key`: data.table() takes `key=` as its own argument
  item = c("rds_path", "rds_md5", "rds_bytes", "n_genes", "n_cells", "nnz", "sum_counts",
          "seurat_object_version", "R_version", "SeuratObject_version", "Matrix_version",
          "exported_at"),
  value = c(RDS, md5, file.size(RDS), nrow(cm), ncol(cm), length(cm@x), sum(cm@x),
            as.character(obj@version), R.version.string,
            as.character(packageVersion("SeuratObject")), as.character(packageVersion("Matrix")),
            format(Sys.time(), "%Y-%m-%d %H:%M:%S")))
fwrite(man, file.path(OUT, "manifest.csv"))
log_msg("done ->", OUT)
