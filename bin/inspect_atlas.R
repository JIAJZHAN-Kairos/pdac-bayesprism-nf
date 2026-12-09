#!/usr/bin/env Rscript
# Inspect a Seurat atlas object: structure, cell metadata, and raw-count layers.
# Usage: inspect_atlas.R ATLAS_RDS OUT_DIR COUNTS_DIR
# Writes OUT_DIR/{structure.txt, cell_metadata.tsv.gz, column_summary.tsv, count_check.tsv}
# and one dgCMatrix (genes x cells) per raw-count layer to COUNTS_DIR, plus a cell -> file index.
args <- commandArgs(trailingOnly = TRUE)
rds <- args[[1]]; out <- args[[2]]; cdir <- args[[3]]
dir.create(out, showWarnings = FALSE, recursive = TRUE); dir.create(cdir, showWarnings = FALSE, recursive = TRUE)
suppressPackageStartupMessages({ library(Matrix); library(SeuratObject) })
say <- function(...) { cat(format(Sys.time(), "%F %T"), ..., "\n"); flush(stdout()) }
st <- file(file.path(out, "structure.txt"), "w")
put <- function(...) { line <- paste0(...); writeLines(line, st); flush(st); say(line) }

say("reading", rds); obj <- readRDS(rds); say("loaded")
put("class: ", paste(class(obj), collapse = ","))
if (!inherits(obj, "Seurat")) stop("Expected a Seurat object")
put("object version: ", as.character(obj@version))
put("n cells: ", ncol(obj), "; default assay: ", DefaultAssay(obj))
put("reductions: ", paste(names(obj@reductions), collapse = ","))
for (a in names(obj@assays)) {
  asy <- obj@assays[[a]]
  put("assay ", a, " class ", class(asy)[1])
  if (inherits(asy, "Assay5")) {
    for (l in names(asy@layers)) put("  layer ", l, " dim ", paste(dim(asy@layers[[l]]), collapse = "x"), " class ", class(asy@layers[[l]])[1])
  } else {
    for (s in c("counts", "data", "scale.data")) put("  slot ", s, " dim ", paste(dim(slot(asy, s)), collapse = "x"))
  }
}

meta <- obj@meta.data
data.table_write <- function(x, path) { con <- gzfile(path, "w"); write.table(x, con, sep = "\t", quote = FALSE, row.names = FALSE); close(con) }
data.table_write(data.frame(cell_id = rownames(meta), meta, check.names = FALSE), file.path(out, "cell_metadata.tsv.gz"))
summ <- do.call(rbind, lapply(names(meta), function(cn) {
  v <- meta[[cn]]; tab <- sort(table(v, useNA = "ifany"), decreasing = TRUE)
  data.frame(column = cn, class = class(v)[1], n_unique = length(tab), n_na = sum(is.na(v)),
             top_levels = if (is.numeric(v) && length(tab) > 50) sprintf("range %.3g-%.3g", min(v, na.rm = TRUE), max(v, na.rm = TRUE))
                          else paste(sprintf("%s=%d", names(tab)[seq_len(min(40, length(tab)))], tab[seq_len(min(40, length(tab)))]), collapse = "; "))
}))
write.table(summ, file.path(out, "column_summary.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
say("metadata written:", nrow(meta), "cells,", ncol(meta), "columns")

# Raw counts: prefer the RNA assay; keep each counts layer as its own matrix (joined layers may exceed 2^31 non-zeros).
assay <- if ("RNA" %in% names(obj@assays)) "RNA" else DefaultAssay(obj)
asy <- obj@assays[[assay]]
layers <- if (inherits(asy, "Assay5")) grep("^counts", Layers(asy), value = TRUE) else "counts"
put("counts assay ", assay, "; layers: ", paste(layers, collapse = ","))
idx <- list(); chk <- list()
for (l in layers) {
  m <- if (inherits(asy, "Assay5")) LayerData(asy, layer = l) else slot(asy, "counts")
  if (!inherits(m, "dgCMatrix")) m <- as(as(m, "CsparseMatrix"), "generalMatrix")
  if (ncol(m) == 0) { put("layer ", l, " is empty"); next }
  f <- paste0("counts_", gsub("[^A-Za-z0-9_.-]", "_", l), ".rds")
  s <- m[, seq_len(min(2000, ncol(m))), drop = FALSE]
  chk[[l]] <- data.frame(layer = l, file = f, genes = nrow(m), cells = ncol(m), nnz = length(m@x),
                         integer_valued = all(s@x == round(s@x)), min = min(s@x), max = max(s@x),
                         median_umi = median(colSums(s)), median_genes = median(colSums(s > 0)),
                         first_genes = paste(head(rownames(m), 5), collapse = ","))
  saveRDS(m, file.path(cdir, f), compress = FALSE)
  idx[[l]] <- data.frame(cell_id = colnames(m), file = f)
  say("saved", f, nrow(m), "x", ncol(m)); rm(m, s); gc(verbose = FALSE)
}
write.table(do.call(rbind, chk), file.path(out, "count_check.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
ix <- do.call(rbind, idx)
data.table_write(ix, file.path(cdir, "cell_index.tsv.gz"))
put("cells with raw counts: ", nrow(ix), " of ", nrow(meta), "; all metadata cells covered: ", all(rownames(meta) %in% ix$cell_id))
close(st); say("done")
