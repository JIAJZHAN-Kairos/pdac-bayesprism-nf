#!/usr/bin/env Rscript
# BayesPrism reference v3b: variants of reference v3 that test two failure modes seen in the v3 deconvolution.
#
# Usage: build_reference_v3b.R REFERENCE_V3_RDS OUT_DIR NCORES
#
# v3 problems: (1) non-liver bulk samples received a spurious Hepatocyte fraction (median ~0.03, ~0.07-0.13 at
# the state level) although they barely express ALB; (2) the T_NK fraction was ~0 in every sample and stopped
# tracking T-cell markers (rho 0.26 vs 0.64 in v2); B_cell and Acinar also lost marker agreement.
# Atlas immune cells carry pancreatic ambient RNA (INS, PRSS1, CPA1 at log-means of 0.1-0.7 in T_NK, B and Myeloid),
# which bulk tumour RNA does not have; low-RNA cells (T/NK, B, plasma) are diluted the most.
#
# Variants written (ref_<variant>.rds), all with the v3 cells and genes:
#   A_nohep        v3 without Hepatocyte                                      (tests problem 1 alone)
#   B_dx_nohep     decontX ambient-RNA removal on the atlas cells, no Hepatocyte
#   C_dx_nocyc_nohep  as B without the T_NK_cycling / Myeloid_cycling states
#   B_dx_hep, C_dx_nocyc_hep  as B / C with the Hepatocyte type, for liver biopsies only
# decontX runs per atlas study (batch) with the reference cell types as clusters; the Tabula Sapiens hepatocytes
# are a single cell type from another dataset and are not decontaminated.
suppressPackageStartupMessages({ library(Matrix); library(data.table) })
decontX <- if (requireNamespace("decontX", quietly = TRUE)) decontX::decontX else celda::decontX
decontXcounts <- if (requireNamespace("decontX", quietly = TRUE)) decontX::decontXcounts else celda::decontXcounts
a <- commandArgs(trailingOnly = TRUE)
if (length(a) != 3L) stop("Usage: build_reference_v3b.R REFERENCE_V3_RDS OUT_DIR NCORES")
ref_path <- a[[1]]; out <- a[[2]]; ncores <- as.integer(a[[3]])
qc <- file.path(out, "qc"); dir.create(qc, recursive = TRUE, showWarnings = FALSE)
set.seed(20261210)
say <- function(...) { cat(format(Sys.time(), "%F %T"), ..., "\n"); flush(stdout()) }
wtsv <- function(x, f) fwrite(x, file.path(qc, f), sep = "\t", quote = FALSE, na = "NA")

ref <- readRDS(ref_path)
X <- ref$sc.dat                                  # cells x genes raw counts
cm <- as.data.table(ref$cell.metadata)
stopifnot(identical(rownames(X), cm$cell_id), identical(ref$cell.state.labels, cm$cell_state))
say("reference v3:", nrow(X), "cells x", ncol(X), "genes")

# ---------------------------------------------------------------- decontX on the atlas cells
atlas <- cm$cell_type != "Hepatocyte"
xa <- t(X[atlas, , drop = FALSE])                # genes x cells
dx <- decontX(x = xa, z = cm$cell_type[atlas], batch = cm$study[atlas], seed = 20261210, verbose = TRUE)
dc <- if (is.list(dx)) dx$decontXcounts else decontXcounts(dx)
contam <- if (is.list(dx)) dx$contamination else dx$decontX_contamination
dc <- round(dc); dc <- as(dc, "CsparseMatrix"); dc <- as(dc, "dgCMatrix")
stopifnot(identical(dim(dc), dim(xa)), identical(colnames(dc), colnames(xa)))
cm[atlas, contamination := contam]
Xd <- rbind(t(dc), X[!atlas, , drop = FALSE])[cm$cell_id, ]
Xd <- as(Xd, "dgCMatrix")
stopifnot(identical(rownames(Xd), rownames(X)), identical(colnames(Xd), colnames(X)))
say("decontX done; median contamination", round(median(contam), 3), "; counts kept", round(sum(Xd) / sum(X), 3))
wtsv(cm[atlas, .(cells = .N, contamination_median = median(contamination), contamination_mean = mean(contamination),
                 contamination_q90 = quantile(contamination, 0.9), umi_median = median(umi)), by = cell_state][order(-contamination_median)],
     "decontx_contamination_by_state.tsv")
wtsv(cm[atlas, .(cells = .N, contamination_median = median(contamination)), by = .(study, cell_type)][order(study, cell_type)],
     "decontx_contamination_by_study_type.tsv")

# ---------------------------------------------------------------- QC: ambient gene mass and profile similarity
amb_sets <- list(acinar = c("PRSS1", "PRSS2", "PRSS3", "CPA1", "CPA2", "CPB1", "CELA3A", "CELA3B", "CELA2A", "CTRB1", "CTRB2", "CTRC",
                            "PLA2G1B", "CLPS", "PNLIP", "PNLIPRP1", "CEL", "REG1A", "REG1B", "REG3A", "SPINK1", "SYCN", "GP2"),
                 islet = c("INS", "GCG", "SST", "PPY", "TTR", "IAPP"),
                 hepatocyte = c("ALB", "APOA1", "APOA2", "APOC3", "APOH", "FGA", "FGB", "AHSG", "TF", "HP", "SERPINA1"))
mass <- function(M, label) {
  tot <- rowSums(M)
  rbindlist(lapply(names(amb_sets), function(s) {
    g <- intersect(amb_sets[[s]], colnames(M))
    data.table(counts = label, gene_set = s, cell_type = cm$cell_type, cell_state = cm$cell_state, frac = rowSums(M[, g, drop = FALSE]) / tot)
  }))[, .(mean_fraction_of_counts = mean(frac), median_fraction_of_counts = median(frac)), by = .(counts, gene_set, cell_type)]
}
wtsv(rbind(mass(X, "raw"), mass(Xd, "decontX"))[order(gene_set, cell_type, counts)], "ambient_gene_mass_by_type.tsv")

profile <- function(M, lab) {           # pseudo-bulk per label, CPM, log
  s <- rowsum(as.matrix(M), lab)        # labels x genes (rowsum over cells)
  log2(s / rowSums(s) * 1e6 + 1)
}
sim <- function(M, label) {
  keep <- cm$cell_type != "Malignant"
  p <- profile(M[keep, , drop = FALSE], cm$cell_state[keep])
  p <- rbind(p, Malignant = log2(colSums(M[!keep, , drop = FALSE]) / sum(M[!keep, ]) * 1e6 + 1))
  r <- cor(t(p))
  d <- as.data.table(as.table(r)); setnames(d, c("state_a", "state_b", "pearson_log_cpm")); d[, counts := label]
  d[as.character(state_a) < as.character(state_b)]
}
wtsv(rbind(sim(X, "raw"), sim(Xd, "decontX"))[order(state_a, state_b, counts)], "profile_similarity.tsv")

mk_genes <- c("KRT19", "EPCAM", "KRT17", "S100A2", "TFF1", "CFTR", "PRSS1", "CPA1", "INS", "GCG", "COL1A1", "DCN", "LUM",
              "RGS5", "PECAM1", "VWF", "CD3E", "CD2", "NKG7", "GZMA", "CD68", "C1QA", "LYZ", "MS4A1", "JCHAIN", "TPSAB1", "ALB", "APOA1", "MKI67")
marker_means <- function(M, label) {
  mk <- intersect(mk_genes, colnames(M))
  ln <- log1p(Diagonal(x = 1e4 / rowSums(M)) %*% M[, mk])
  mm <- as.data.table(as.matrix(rowsum(as.matrix(ln), cm$cell_type)) / as.vector(table(cm$cell_type)[sort(unique(cm$cell_type))]),
                      keep.rownames = "cell_type")
  mm[, counts := label]; setcolorder(mm, c("counts", "cell_type"))
}
wtsv(rbind(marker_means(X, "raw"), marker_means(Xd, "decontX")), "marker_means_raw_vs_decontx.tsv")

# ---------------------------------------------------------------- variants
make_ref <- function(M, keep, variant, note) {
  keep <- keep & rowSums(M) >= 200     # decontX can leave very few counts in small, highly contaminated cells
  m <- M[keep, , drop = FALSE]; md <- cm[keep]
  stopifnot(identical(rownames(m), md$cell_id))
  say(variant, ":", nrow(m), "cells,", uniqueN(md$cell_state), "states")
  r <- list(sc.dat = m, cell.type.labels = md$cell_type, cell.state.labels = md$cell_state, sample.ids = md$sample,
            patient.ids = md$sample, key = "Malignant", cell.metadata = as.data.frame(md),
            provenance = c(ref$provenance, list(v3b_variant = variant, v3b_note = note, v3b_source = basename(ref_path),
                                                v3b_build_time = format(Sys.time(), tz = "UTC"))))
  saveRDS(r, file.path(out, paste0("ref_", variant, ".rds")), compress = "gzip")
  md[, .(variant = variant, cells = .N, states = uniqueN(cell_state)), by = cell_type]
}
hep <- cm$cell_type == "Hepatocyte"
cyc <- cm$cell_state %in% c("T_NK_cycling", "Myeloid_cycling")
counts_tab <- rbind(
  make_ref(X, !hep, "A_nohep", "v3 cells and raw counts, Hepatocyte removed"),
  make_ref(Xd, !hep, "B_dx_nohep", "decontX counts, Hepatocyte removed"),
  make_ref(Xd, !hep & !cyc, "C_dx_nocyc_nohep", "decontX counts, Hepatocyte and cycling T_NK/Myeloid removed"),
  make_ref(Xd, rep(TRUE, nrow(Xd)), "B_dx_hep", "decontX counts with Hepatocyte (liver biopsies)"),
  make_ref(Xd, !cyc, "C_dx_nocyc_hep", "decontX counts with Hepatocyte, cycling T_NK/Myeloid removed (liver biopsies)"))
wtsv(counts_tab[order(variant, cell_type)], "variant_cell_counts.tsv")
fwrite(cm, file.path(qc, "reference_v3b_cell_metadata.tsv.gz"), sep = "\t")
say("variants written:", paste(unique(counts_tab$variant), collapse = ", "))
