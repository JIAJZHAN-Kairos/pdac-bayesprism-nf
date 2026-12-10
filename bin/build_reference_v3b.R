#!/usr/bin/env Rscript
# BayesPrism reference v3b: variants of reference v3 that test the failure modes seen in the v3 deconvolution.
#
# Usage: build_reference_v3b.R REFERENCE_V3_RDS REFERENCE_V2_RDS OUT_DIR [VARIANTS]
#   VARIANTS: comma-separated subset of the variants below to write (default: all)
#
# v3 problems: (1) non-liver bulk samples received a spurious Hepatocyte fraction (median ~0.03) although they
# barely express ALB; (2) the T_NK fraction was ~0 in every sample and stopped tracking T-cell markers
# (rho 0.26 vs 0.64 in v2); B_cell and Acinar also lost marker agreement.
#
# Variants written (ref_<variant>.rds), raw counts of the v3 cells and genes:
#   A_nohep           v3 without Hepatocyte                                    (tests problem 1)
#   C_nocyc_nohep     as A without the T_NK_cycling / Myeloid_cycling states      (cycling immune states vs tumour proliferation)
#   D_v2tnk_nohep     as A with the Loveless T_NK cells replaced by the v2 reference T/NK cells (genes shared by v2 and v3)
#                     -> tells whether the Loveless T_NK profile itself is the problem
#   E_amb0_nohep      as A with pancreatic ambient genes (acinar + islet sets below) set to 0 in immune and stromal cells
#                     (the Loveless T_NK pseudo-bulk has ~1% of its counts on PRSS1; v2 T/NK has none)
#   A_hep, C_nocyc_hep, E_amb0_hep  as A / C / E with the Hepatocyte type, for liver biopsies only
# An earlier v3b draft decontaminated the atlas with decontX: pancreatic ambient genes were <1% of T_NK/B/Myeloid
# counts, and decontX stripped most counts from acinar/ductal/endocrine cells, so it was dropped.
suppressPackageStartupMessages({ library(Matrix); library(data.table) })
a <- commandArgs(trailingOnly = TRUE)
if (!length(a) %in% 3:4) stop("Usage: build_reference_v3b.R REFERENCE_V3_RDS REFERENCE_V2_RDS OUT_DIR [VARIANTS]")
ref_path <- a[[1]]; v2_path <- a[[2]]; out <- a[[3]]
want <- if (length(a) == 4L && a[[4]] != "all") strsplit(a[[4]], ",")[[1]] else NULL
qc <- file.path(out, "qc"); dir.create(qc, recursive = TRUE, showWarnings = FALSE)
say <- function(...) { cat(format(Sys.time(), "%F %T"), ..., "\n"); flush(stdout()) }
wtsv <- function(x, f) fwrite(x, file.path(qc, f), sep = "\t", quote = FALSE, na = "NA")

ref <- readRDS(ref_path)
X <- ref$sc.dat                                  # cells x genes raw counts
cm <- as.data.table(ref$cell.metadata)
stopifnot(identical(rownames(X), cm$cell_id), identical(ref$cell.state.labels, cm$cell_state))
say("reference v3:", nrow(X), "cells x", ncol(X), "genes")

# ---------------------------------------------------------------- QC: ambient gene mass
amb_sets <- list(acinar = c("PRSS1", "PRSS2", "PRSS3", "CPA1", "CPA2", "CPB1", "CELA3A", "CELA3B", "CELA2A", "CTRB1", "CTRB2", "CTRC",
                            "PLA2G1B", "CLPS", "PNLIP", "PNLIPRP1", "CEL", "REG1A", "REG1B", "REG3A", "SPINK1", "SYCN", "GP2"),
                 islet = c("INS", "GCG", "SST", "PPY", "TTR", "IAPP"),
                 hepatocyte = c("ALB", "APOA1", "APOA2", "APOC3", "APOH", "FGA", "FGB", "AHSG", "TF", "HP", "SERPINA1"))
tot <- rowSums(X)
wtsv(rbindlist(lapply(names(amb_sets), function(s) {
  g <- intersect(amb_sets[[s]], colnames(X))
  data.table(gene_set = s, cell_type = cm$cell_type, frac = rowSums(X[, g, drop = FALSE]) / tot)
}))[, .(mean_fraction_of_counts = mean(frac), median_fraction_of_counts = median(frac)), by = .(gene_set, cell_type)][order(gene_set, cell_type)],
     "ambient_gene_mass_by_type.tsv")

# ---------------------------------------------------------------- v2 T/NK cells
v2 <- readRDS(v2_path)
i2 <- v2$cell.type.labels == "T_NK"
genes <- intersect(colnames(X), colnames(v2$sc.dat))
say("v2 T_NK cells", sum(i2), "; genes shared by v2 and v3", length(genes), "of", ncol(X))
t2 <- v2$sc.dat[i2, genes, drop = FALSE]
rownames(t2) <- paste0("v2:", rownames(t2))
t2_meta <- data.table(cell_id = rownames(t2), cell_type = "T_NK", cell_state = "T_NK_v2", study = "v2_reference",
                      sample = paste0("v2:", unname(v2$sample.ids[i2])), cluster = "T/NK", disease_state = NA_character_,
                      met_site = NA_character_, umi = unname(rowSums(t2)))

# Pseudo-bulk similarity of the two T/NK profiles to every v3 state (log CPM, shared genes).
prof <- function(M, lab) { s <- rowsum(as.matrix(M), lab); log2(s / rowSums(s) * 1e6 + 1) }
keep <- cm$cell_type != "Malignant"
p3 <- prof(X[keep, genes], cm$cell_state[keep])
p3 <- rbind(p3, Malignant = log2(colSums(X[!keep, genes]) / sum(X[!keep, genes]) * 1e6 + 1),
            T_NK_v2 = log2(colSums(t2) / sum(t2) * 1e6 + 1))
r <- cor(t(p3))
wtsv(data.table(state = rownames(r), vs_T_NK_v3 = r[, "T_NK"], vs_T_NK_v2 = r[, "T_NK_v2"])[order(-vs_T_NK_v3)], "tnk_profile_similarity.tsv")
mk <- intersect(c("CD3E", "CD3D", "CD2", "CD8A", "GZMA", "NKG7", "IL7R", "CCL5", "PTPRC", "CD68", "LYZ", "MS4A1", "KRT19", "COL1A1",
                  "INS", "PRSS1", "MKI67"), genes)
wtsv(data.table(gene = mk, T_NK_v3 = p3["T_NK", mk], T_NK_v2 = p3["T_NK_v2", mk], Myeloid_v3 = p3["Myeloid", mk]), "tnk_marker_log_cpm.tsv")

# ---------------------------------------------------------------- variants
make_ref <- function(M, md, variant, note) {
  if (!is.null(want) && !variant %in% want) return(NULL)
  ok <- rowSums(M) >= 200
  M <- as(M[ok, , drop = FALSE], "dgCMatrix"); md <- md[ok]
  stopifnot(identical(rownames(M), md$cell_id), !anyDuplicated(md$cell_id))
  r <- list(sc.dat = M, cell.type.labels = md$cell_type, cell.state.labels = md$cell_state, sample.ids = md$sample,
            patient.ids = md$sample, key = "Malignant", cell.metadata = as.data.frame(md),
            provenance = c(ref$provenance, list(v3b_variant = variant, v3b_note = note, v3b_source = basename(ref_path),
                                                v3b_build_time = format(Sys.time(), tz = "UTC"))))
  saveRDS(r, file.path(out, paste0("ref_", variant, ".rds")), compress = "gzip")
  say(variant, ":", nrow(M), "cells x", ncol(M), "genes,", uniqueN(md$cell_state), "states")
  md[, .(variant = variant, cells = .N, states = uniqueN(cell_state), genes = ncol(M)), by = cell_type]
}
hep <- cm$cell_type == "Hepatocyte"
cyc <- cm$cell_state %in% c("T_NK_cycling", "Myeloid_cycling")
tnk <- cm$cell_type == "T_NK"
# E: zero pancreatic ambient genes in cell types that do not express them.
amb_genes <- intersect(c(amb_sets$acinar, amb_sets$islet), colnames(X))
nonpanc <- cm$cell_type %in% c("T_NK", "Myeloid", "B_cell", "Plasma_cell", "Mast_cell", "Fibroblast", "Pericyte", "Endothelial")
Xe <- X
Xe[nonpanc, amb_genes] <- 0
Xe <- drop0(Xe)
wtsv(data.table(cell_type = cm$cell_type, removed = rowSums(X) - rowSums(Xe), total = rowSums(X))[
  , .(cells = .N, removed_fraction_of_counts = sum(removed) / sum(total), cells_losing_gt_5pct = sum(removed / total > 0.05)), by = cell_type],
  "E_amb0_removed_counts.tsv")
say("E: ambient genes zeroed in", sum(nonpanc), "immune/stromal cells:", paste(amb_genes, collapse = ","))
counts_tab <- rbind(
  make_ref(X[!hep, ], cm[!hep], "A_nohep", "v3 cells and raw counts, Hepatocyte removed"),
  make_ref(X[!hep & !cyc, ], cm[!hep & !cyc], "C_nocyc_nohep", "Hepatocyte and cycling T_NK/Myeloid removed"),
  make_ref(rbind(X[!hep & !tnk, genes], t2), rbind(cm[!hep & !tnk], t2_meta), "D_v2tnk_nohep",
           "Hepatocyte removed; Loveless T_NK replaced by v2 reference T/NK cells; genes shared with v2"),
  make_ref(Xe[!hep, ], cm[!hep], "E_amb0_nohep", "Hepatocyte removed; acinar/islet ambient genes zeroed in immune and stromal cells"),
  make_ref(X, cm, "A_hep", "v3 cells and raw counts with Hepatocyte (liver biopsies)"),
  make_ref(X[!cyc, ], cm[!cyc], "C_nocyc_hep", "cycling T_NK/Myeloid removed, with Hepatocyte (liver biopsies)"),
  make_ref(Xe, cm, "E_amb0_hep", "acinar/islet ambient genes zeroed in immune and stromal cells, with Hepatocyte (liver biopsies)"))
wtsv(counts_tab[order(variant, cell_type)], "variant_cell_counts.tsv")
say("variants written:", paste(unique(counts_tab$variant), collapse = ", "))
