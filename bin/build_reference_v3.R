#!/usr/bin/env Rscript
# BayesPrism reference v3 from the Loveless et al. 2024 PDAC scRNA atlas plus normal-liver hepatocytes.
#
# Usage: build_reference_v3.R ATLAS_COUNTS_RDS ATLAS_META_TSV GENES_TSV OUT_DIR NCORES LIVER_H5AD...
#   ATLAS_COUNTS_RDS  genes x cells raw UMI dgCMatrix (atlas_counts/counts_counts.rds)
#   ATLAS_META_TSV    atlas_inspect/cell_metadata.tsv.gz
#   GENES_TSV         GENCODE v32 genes: chr, start, gene_name, gene_type, gene_id (10x GRCh38-2020-A annotation)
#   LIVER_H5AD        CELLxGENE h5ad files; 10x single-cell hepatocytes from normal donors are used
#
# Design (see README, "Reference v3"):
# * The atlas annotation is broad (14 `Clusters`); DUCTAL does not separate malignant from normal cells.
#   Malignant cells are called by an expression-inferred CNV score: each tumour sample's ductal cells are
#   compared with immune/stromal cells of the same sample, the shared epithelial-vs-immune programme is removed
#   with a baseline learned from ductal cells of adjacent-normal/donor samples (leave-one-sample-out), and cells
#   must exceed the 99th percentile of that normal-ductal null and correlate with their sample's CNV consensus.
#   Ductal cells of tumour samples that are not called malignant are left out entirely.
# * GSE202051 is single-nucleus RNA-seq and is excluded (platform differs from the other studies and bulk).
# * The atlas has no hepatocyte class; hepatocyte-like cells (liver metastases, mostly labelled ACINAR/DUCTAL)
#   are removed by a hepatocyte-gene score, and a Hepatocyte type is added from normal-liver datasets.
# * Malignant cell states are per sample (Malignant__<sample>), as in v1/v2.
suppressPackageStartupMessages({ library(Matrix); library(data.table); library(parallel); library(rhdf5); library(BayesPrism) })
a <- commandArgs(trailingOnly = TRUE)
counts_path <- a[[1]]; meta_path <- a[[2]]; genes_path <- a[[3]]; out <- a[[4]]; ncores <- as.integer(a[[5]]); liver_paths <- a[-(1:5)]
qc <- file.path(out, "qc"); dir.create(qc, recursive = TRUE, showWarnings = FALSE)
RNGkind("L'Ecuyer-CMRG"); set.seed(20261210)
say <- function(...) { cat(format(Sys.time(), "%F %T"), ..., "\n"); flush(stdout()) }
wtsv <- function(x, f) fwrite(x, file.path(qc, f), sep = "\t", quote = FALSE, na = "NA")
P <- list(exclude_studies = "GSE202051", min_umi_cnv = 1000L, min_umi_ref = 500L, max_ductal_cnv = 600L,
          max_ref_cnv = 400L, min_ref_cnv = 50L, min_normal_ductal = 30L, window = 101L, null_q = 0.99,
          min_cor = 0.2, cor_q = 0.95, min_consensus = 10L, min_mal = 30L, max_mal = 200L, max_samples_per_study = 12L,
          max_per_type = 600L, max_cycling = 150L, hep_null_q = 0.999)

# ---------------------------------------------------------------- atlas metadata and counts
meta <- fread(meta_path, na.strings = c("NA", ""))
setnames(meta, c("GSE.SRA..Study.", "Name", "Clusters", "DiseaseState", "If.metastatic..location", "nCount_RNA"),
         c("study", "sample_name", "cluster", "disease_state", "met_site", "umi"))
meta[, sample := paste(study, sample_name, sep = ":")]
meta[, tumour_sample := disease_state %in% c("Primary tumor", "Metastatic lesion")]
meta[, normal_sample := disease_state %in% c("Adjacent normal", "Donor")]
meta[, liver_sample := !is.na(met_site) & met_site == "Liver"]
say("atlas cells", nrow(meta), "; excluding", P$exclude_studies, sum(meta$study %in% P$exclude_studies))
meta <- meta[!study %in% P$exclude_studies]
counts <- readRDS(counts_path)
stopifnot(all(meta$cell_id %in% colnames(counts)))
counts <- counts[, meta$cell_id]; gc(verbose = FALSE)
lib <- colSums(counts); names(lib) <- colnames(counts)
say("max |colSums - nCount_RNA|", max(abs(unname(lib) - meta$umi)))
say("atlas counts kept", nrow(counts), "x", ncol(counts))

genes <- fread(genes_path, header = FALSE, col.names = c("chr", "start", "gene_name", "gene_type", "gene_id"))
genes <- genes[!duplicated(gene_name)]

logexpr <- function(g, cells) {
  x <- as.matrix(counts[, cells, drop = FALSE][g, , drop = FALSE])   # columns first: row-subsetting the full matrix copies ~1e9 entries
  log2(sweep(x, 2, lib[cells], "/") * 1e5 + 1)
}

# ---------------------------------------------------------------- hepatocyte-like cells in the atlas
hep_genes <- intersect(c("ALB", "APOA1", "APOA2", "APOC3", "APOH", "FGA", "FGB", "AHSG", "TF", "HP"), rownames(counts))
hx <- counts[hep_genes, , drop = FALSE]
meta[, hep_score := colMeans(log2(as.matrix(t(t(hx) / lib) * 1e5) + 1))]
hep_thr <- quantile(meta[liver_sample == FALSE, hep_score], P$hep_null_q)
meta[, hep_like := hep_score > hep_thr]
wtsv(meta[, .(cells = .N, hep_like = sum(hep_like), median_score = median(hep_score)), by = .(liver_sample, cluster)][order(-liver_sample, cluster)],
     "atlas_hepatocyte_like_by_cluster.tsv")
say("hepatocyte-like threshold", round(hep_thr, 3), "; flagged", sum(meta$hep_like), "(liver samples:", sum(meta$hep_like & meta$liver_sample), ")")
rm(hx); gc(verbose = FALSE)

# ---------------------------------------------------------------- CNV inference for ductal cells
ductal_cls <- c("DUCTAL", "CYCLING DUCTAL")
ref_cls <- c("TNK", "MYELOID", "B CELLS", "PLASMA", "ENDOTHELIAL", "FIBROBLASTS", "PERICYTES", "MAST")
auto <- genes[chr %in% paste0("chr", 1:22) & gene_name %in% rownames(counts)]
auto[, chr := factor(chr, levels = paste0("chr", 1:22))]
setorder(auto, chr, start)
probe <- meta[(cluster %in% c(ductal_cls, ref_cls)) & umi >= P$min_umi_cnv & !hep_like, cell_id]
probe <- sample(probe, min(20000L, length(probe)))
mexp <- rowMeans(logexpr(auto$gene_name, probe))
cnv_genes <- auto[mexp >= 0.1]
say("CNV genes", nrow(cnv_genes), "of", nrow(auto), "autosomal")
movavg <- function(x, w) {
  n <- nrow(x); h <- (w - 1L) %/% 2L
  cs <- rbind(0, apply(x, 2, cumsum)); i <- seq_len(n)
  lo <- pmax(1L, i - h); hi <- pmin(n, i + h)
  (cs[hi + 1L, , drop = FALSE] - cs[lo, , drop = FALSE]) / (hi - lo + 1L)
}
chr_rows <- split(seq_len(nrow(cnv_genes)), cnv_genes$chr)
cnv_profile <- function(test, ref) {
  x <- logexpr(cnv_genes$gene_name, c(test, ref))
  x <- x - rowMeans(x[, ref, drop = FALSE])
  x <- pmin(pmax(x, -3), 3)
  sm <- do.call(rbind, lapply(chr_rows, function(r) movavg(x[r, , drop = FALSE], P$window)))
  sweep(sm, 2, apply(sm, 2, median))
}
pick <- function(ids, n) if (length(ids) > n) sample(ids, n) else ids
sample_cells <- function(s) {
  m <- meta[sample == s & !hep_like]
  list(test = pick(m[cluster %in% ductal_cls & umi >= P$min_umi_cnv, cell_id], P$max_ductal_cnv),
       ref = pick(m[cluster %in% ref_cls & umi >= P$min_umi_cnv, cell_id], P$max_ref_cnv))
}
# Normal ductal: per-sample mean profile -> epithelial baseline (leave-one-sample-out) and the null distribution.
normal_samples <- meta[normal_sample == TRUE, unique(sample)]
# Workers return "skip" when a sample lacks cells; NULL means the worker died (e.g. out of memory) and is an error.
stop_on_worker_error <- function(x) {
  e <- Filter(function(v) inherits(v, "try-error"), x); if (length(e)) stop("worker failed: ", e[[1]])
  if (any(vapply(x, is.null, logical(1)))) stop(sum(vapply(x, is.null, logical(1))), " worker(s) returned no result")
}
workers <- min(ncores, 8L)
nprof <- mclapply(normal_samples, function(s) {
  cc <- sample_cells(s)
  if (length(cc$test) < P$min_normal_ductal || length(cc$ref) < P$min_ref_cnv) return("skip")
  cnv_profile(cc$test, cc$ref)[, cc$test, drop = FALSE]
}, mc.cores = workers, mc.preschedule = FALSE)
stop_on_worker_error(nprof)
names(nprof) <- normal_samples; nprof <- Filter(is.matrix, nprof)
if (length(nprof) < 5) stop("Too few normal samples with ductal and reference cells for the CNV baseline: ", length(nprof))
nmeans <- sapply(nprof, rowMeans); base_all <- rowMeans(nmeans)
cons_cor <- function(adj, sig, thr) {
  top <- names(sig)[sig > thr]
  if (length(top) < P$min_consensus) top <- names(sort(sig, decreasing = TRUE))[seq_len(max(P$min_consensus, ceiling(0.1 * length(sig))))]
  as.vector(cor(adj, rowMeans(adj[, top, drop = FALSE])))
}
null <- rbindlist(lapply(names(nprof), function(s) {
  base <- (base_all * ncol(nmeans) - nmeans[, s]) / (ncol(nmeans) - 1)
  adj <- nprof[[s]] - base; sig <- colMeans(adj^2)
  data.table(sample = s, cell_id = colnames(adj), signal = sig)
}))
sig_thr <- quantile(null$signal, P$null_q)
null[, cor := unlist(lapply(names(nprof), function(s) {
  base <- (base_all * ncol(nmeans) - nmeans[, s]) / (ncol(nmeans) - 1)
  adj <- nprof[[s]] - base; cons_cor(adj, colMeans(adj^2), sig_thr)
}))]
cor_thr <- max(P$min_cor, quantile(null$cor, P$cor_q))
null[, called := signal > sig_thr & cor > cor_thr]
say("CNV null from", length(nprof), "normal samples,", nrow(null), "ductal cells: signal thr", signif(sig_thr, 3),
    "cor thr", round(cor_thr, 3), "; normal ductal called malignant", round(100 * mean(null$called), 2), "%")

tumour_samples <- meta[tumour_sample == TRUE, unique(sample)]
calls <- mclapply(tumour_samples, function(s) {
  cc <- sample_cells(s)
  if (length(cc$test) < P$min_consensus || length(cc$ref) < P$min_ref_cnv) return(data.table())
  sm <- cnv_profile(cc$test, cc$ref)
  adj <- sm[, cc$test, drop = FALSE] - base_all
  sig <- colMeans(adj^2)
  ref_adj <- sm[, cc$ref, drop = FALSE]
  data.table(sample = s, cell_id = cc$test, signal = sig, cor = cons_cor(adj, sig, sig_thr),
             n_ref = length(cc$ref), ref_signal_median = median(colMeans(ref_adj^2)))
}, mc.cores = workers, mc.preschedule = FALSE)
stop_on_worker_error(calls); calls <- rbindlist(calls)
calls[, malignant := signal > sig_thr & cor > cor_thr]
calls <- merge(calls, meta[, .(cell_id, study, cluster, disease_state, met_site, umi)], by = "cell_id")
fwrite(calls, file.path(qc, "cnv_calls_tumour_ductal.tsv.gz"), sep = "\t")
fwrite(null, file.path(qc, "cnv_null_normal_ductal.tsv.gz"), sep = "\t")
samp <- calls[, .(study = study[1], disease_state = disease_state[1], ductal_evaluated = .N, malignant = sum(malignant),
                  frac_malignant = mean(malignant), median_signal = median(signal), median_cor = median(cor)), by = sample]
wtsv(samp[order(study, -malignant)], "cnv_per_sample.tsv")
wtsv(data.table(parameter = c(names(P), "cnv_genes", "normal_samples_used", "null_cells", "signal_threshold", "cor_threshold",
                              "normal_false_call_pct", "hep_threshold", "tumour_samples_evaluated", "tumour_ductal_called"),
                value = c(sapply(P, paste, collapse = ","), nrow(cnv_genes), length(nprof), nrow(null), signif(sig_thr, 4),
                          round(cor_thr, 4), round(100 * mean(null$called), 3), round(hep_thr, 4), nrow(samp), sum(calls$malignant))),
     "build_parameters.tsv")
say("tumour samples evaluated", nrow(samp), "; ductal cells called malignant", sum(calls$malignant), "of", nrow(calls))

# ---------------------------------------------------------------- cell selection
bal <- function(ids, grp, n) {
  if (length(ids) <= n) return(ids)
  o <- sample(length(ids)); ids <- ids[o]; grp <- grp[o]
  ids[order(ave(seq_along(ids), grp, FUN = seq_along))][seq_len(n)]
}
sel <- list()
# Malignant: per-sample states, at most max_samples_per_study samples per study (most malignant cells first).
mal_samp <- samp[malignant >= P$min_mal][order(study, -malignant)][, head(.SD, P$max_samples_per_study), by = study]
for (s in mal_samp$sample) {
  ids <- calls[sample == s & malignant == TRUE, cell_id]
  sel[[length(sel) + 1]] <- data.table(cell_id = pick(ids, P$max_mal), cell_type = "Malignant",
                                       cell_state = paste0("Malignant__", gsub("[^A-Za-z0-9]+", "_", s)))
}
clean <- meta[!hep_like & umi >= P$min_umi_ref]
normal_ductal <- clean[normal_sample & cluster == "DUCTAL" & !(cell_id %in% null[called == TRUE, cell_id])]
types <- list(
  list("Ductal", "Ductal", normal_ductal, P$max_per_type),
  list("Acinar", "Acinar", clean[cluster == "ACINAR" & !liver_sample], P$max_per_type),
  list("Endocrine", "Endocrine", clean[cluster == "ENDOCRINE" & !liver_sample], P$max_per_type),
  list("Fibroblast", "Fibroblast", clean[cluster == "FIBROBLASTS"], P$max_per_type),
  list("Pericyte", "Pericyte", clean[cluster == "PERICYTES"], P$max_per_type),
  list("Endothelial", "Endothelial", clean[cluster == "ENDOTHELIAL"], P$max_per_type),
  list("T_NK", "T_NK", clean[cluster == "TNK"], P$max_per_type),
  list("T_NK", "T_NK_cycling", clean[cluster == "CYCLING TNK"], P$max_cycling),
  list("Myeloid", "Myeloid", clean[cluster == "MYELOID"], P$max_per_type),
  list("Myeloid", "Myeloid_cycling", clean[cluster == "CYCLING. MYELOID"], P$max_cycling),
  list("B_cell", "B_cell", clean[cluster == "B CELLS"], P$max_per_type),
  list("Plasma_cell", "Plasma_cell", clean[cluster == "PLASMA"], P$max_per_type),
  list("Mast_cell", "Mast_cell", clean[cluster == "MAST"], P$max_per_type))
for (ty in types) {
  m <- ty[[3]]
  sel[[length(sel) + 1]] <- data.table(cell_id = bal(m$cell_id, m$sample, ty[[4]]), cell_type = ty[[1]], cell_state = ty[[2]])
}
sel <- rbindlist(sel)
sel <- merge(sel, meta[, .(cell_id, study, sample, cluster, disease_state, met_site, umi)], by = "cell_id", sort = FALSE)
say("atlas cells selected", nrow(sel))

# ---------------------------------------------------------------- hepatocytes from CELLxGENE h5ad files
rd <- function(f, name) {
  x <- h5read(f, name)
  if (is.list(x) && all(c("categories", "codes") %in% names(x))) { v <- as.character(x$categories)[x$codes + 1L]; v[x$codes < 0] <- NA; v } else as.vector(x)
}
obs_index <- function(f, grp) { at <- h5readAttributes(f, grp)[["_index"]]; rd(f, paste0(grp, "/", if (is.null(at)) "_index" else at)) }
gene_by_id <- setNames(genes$gene_name, sub("\\..*$", "", genes$gene_id))
hep <- list(); hep_meta <- list()
for (f in liver_paths) {
  ds <- sub("\\.h5ad$", "", basename(f))
  ob <- data.table(cell = obs_index(f, "/obs"), cell_type = rd(f, "/obs/cell_type"), suspension = rd(f, "/obs/suspension_type"),
                   assay = rd(f, "/obs/assay"), donor = rd(f, "/obs/donor_id"), disease = rd(f, "/obs/disease"))
  ob[, row := .I]
  keep <- ob[grepl("hepatocyte", cell_type) & suspension == "cell" & grepl("^10x", assay) & disease == "normal"]
  say(ds, ": obs", nrow(ob), "; 10x single-cell normal hepatocytes", nrow(keep), "from", uniqueN(keep$donor), "donors")
  if (nrow(keep) < 50) { say(ds, ": fewer than 50 hepatocytes, dataset not used"); next }
  keep <- keep[keep$row %in% bal(keep$row, keep$donor, P$max_per_type)]
  xg <- if (any(h5ls(f)$group == "/raw")) "/raw" else ""
  enc <- h5readAttributes(f, paste0(xg, "/X"))[["encoding-type"]]
  if (!identical(enc, "csr_matrix")) stop(ds, ": expected ", xg, "/X as csr_matrix, found ", enc)
  ip <- as.numeric(h5read(f, paste0(xg, "/X/indptr")))
  vid <- obs_index(f, paste0(xg, "/var"))
  pos <- unlist(lapply(keep$row, function(r) if (ip[r + 1] > ip[r]) seq(ip[r] + 1, ip[r + 1]) else numeric(0)))
  dat <- as.numeric(h5read(f, paste0(xg, "/X/data"), index = list(pos)))
  ind <- as.integer(h5read(f, paste0(xg, "/X/indices"), index = list(pos))) + 1L
  col <- rep(seq_len(nrow(keep)), times = diff(ip)[keep$row])
  if (any(dat != round(dat))) stop(ds, ": ", xg, "/X is not raw integer counts")
  m <- sparseMatrix(i = ind, j = col, x = dat, dims = c(length(vid), nrow(keep)))
  sym <- unname(gene_by_id[sub("\\..*$", "", vid)])
  ok <- !is.na(sym) & sym %in% rownames(counts)
  m <- as(rowsum(as.matrix(m[ok, , drop = FALSE]), sym[ok]), "dgCMatrix")
  colnames(m) <- paste0(ds, ":", keep$cell)
  hep[[ds]] <- m
  hep_meta[[ds]] <- data.table(cell_id = colnames(m), cell_type = "Hepatocyte", cell_state = paste0("Hepatocyte__", ds),
                               study = ds, sample = paste0(ds, ":", keep$donor), cluster = keep$cell_type,
                               disease_state = "Normal liver", met_site = NA_character_, umi = colSums(m))
  say(ds, ": mapped", sum(ok), "of", length(vid), "features to", nrow(m), "atlas genes")
}
if (!length(hep)) stop("No hepatocytes found in the liver datasets")
hep_meta <- rbindlist(hep_meta)
hep_genes_common <- Reduce(intersect, lapply(hep, rownames))
say("hepatocytes", nrow(hep_meta), "from", uniqueN(hep_meta$sample), "donors; genes shared by all liver datasets", length(hep_genes_common))

# ---------------------------------------------------------------- assemble, clean genes, save
common <- intersect(rownames(counts), hep_genes_common)
gene_loss <- genes[gene_name %in% setdiff(rownames(counts), common), .N, by = gene_type][order(-N)]
wtsv(gene_loss, "genes_dropped_not_in_liver_data.tsv")
X <- cbind(counts[common, sel$cell_id], do.call(cbind, lapply(hep, function(m) m[common, , drop = FALSE])))
cm <- rbind(sel, hep_meta)
stopifnot(identical(colnames(X), cm$cell_id), !anyDuplicated(cm$cell_id))
sc <- as(t(X), "dgCMatrix")
cleaned <- cleanup.genes(input = sc, input.type = "count.matrix", species = "hs",
                         gene.group = c("Rb", "Mrp", "other_Rb", "chrM", "MALAT1", "chrX", "chrY"), exp.cells = 5)
cleaned <- as(select.gene.type(cleaned, gene.type = "protein_coding"), "dgCMatrix")
stopifnot(identical(rownames(cleaned), cm$cell_id))
ref <- list(sc.dat = cleaned, cell.type.labels = cm$cell_type, cell.state.labels = cm$cell_state,
            sample.ids = cm$sample, patient.ids = cm$sample, key = "Malignant", cell.metadata = as.data.frame(cm),
            provenance = list(atlas = "Loveless et al. 2024 Clin Cancer Res (doi:10.1158/1078-0432.CCR-24-2183), Zenodo 14199536",
                              liver = basename(liver_paths), matrix_orientation = "cells_x_genes", parameters = P,
                              cnv_signal_threshold = unname(sig_thr), cnv_cor_threshold = unname(cor_thr),
                              hepatocyte_score_threshold = unname(hep_thr), genes_before_cleanup = length(common),
                              genes_after_cleanup = ncol(cleaned), patient_ids_are_sample_ids = TRUE,
                              build_time = format(Sys.time(), tz = "UTC")))
saveRDS(ref, file.path(out, "bayesprism_reference_v3.rds"), compress = "gzip")
fwrite(cm, file.path(qc, "reference_v3_cell_metadata.tsv.gz"), sep = "\t")
wtsv(cm[, .(cells = .N, states = uniqueN(cell_state), samples = uniqueN(sample), studies = uniqueN(study)), by = cell_type][order(cell_type)],
     "reference_v3_cell_counts.tsv")
wtsv(cm[cell_type == "Malignant", .(cells = .N, study = study[1], disease_state = disease_state[1], met_site = met_site[1]), by = cell_state],
     "reference_v3_malignant_states.tsv")

# Marker sanity: mean log-normalised expression of canonical markers per cell type.
mk <- intersect(c("KRT19", "EPCAM", "KRT17", "S100A2", "TFF1", "CFTR", "PRSS1", "CPA1", "INS", "GCG", "COL1A1", "DCN", "LUM",
                  "RGS5", "PECAM1", "VWF", "CD3E", "NKG7", "CD68", "LYZ", "MS4A1", "JCHAIN", "TPSAB1", "ALB", "APOA1", "MKI67"),
                colnames(cleaned))
ln <- log1p(Diagonal(x = 1e4 / rowSums(cleaned)) %*% cleaned[, mk])
mm <- as.data.table(as.matrix(rowsum(as.matrix(ln), cm$cell_type) / as.vector(table(cm$cell_type)[sort(unique(cm$cell_type))])), keep.rownames = "cell_type")
wtsv(mm, "reference_v3_marker_means.tsv")
say("reference v3:", nrow(cleaned), "cells x", ncol(cleaned), "genes;", length(unique(cm$cell_type)), "types,", length(unique(cm$cell_state)), "states")
