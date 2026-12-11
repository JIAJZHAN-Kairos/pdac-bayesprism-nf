#!/usr/bin/env Rscript
# Mechanistic 9p21 analysis inputs from the full in-house snRNA object.
# Usage: mech_9p21.R <rds> <groups.tsv> <lr_genes.txt> <outdir>
# groups.tsv: patient<TAB>group (ctrl / 9pS / 9pL). Patient IDs are never hard-coded here.
# Outputs (all small): cell metadata (+ transferred Lv labels, module scores, UMAP), transfer validation,
# pseudobulk count matrices (patient x cell type), panel-gene logNorm matrix, CellChat input, UMAP figures.
suppressPackageStartupMessages({library(Seurat); library(Matrix); library(ggplot2); library(patchwork)})
a <- commandArgs(TRUE); rds <- a[1]; gfile <- a[2]; lrfile <- a[3]; out <- a[4]
dir.create(out, showWarnings = FALSE, recursive = TRUE)
log <- function(...) cat(format(Sys.time(), "%H:%M:%S"), ..., "\n")
set.seed(20261212)

gr <- read.delim(gfile, colClasses = "character"); grp_of <- setNames(gr$group, gr$patient)
log("reading", rds); obj <- readRDS(rds); log("cells", ncol(obj))
red <- Reductions(obj); log("reductions:", paste(red, collapse = ","))
umap_name <- red[grepl("umap", red, ignore.case = TRUE)][1]
um <- if (!is.na(umap_name)) Embeddings(obj, umap_name)[, 1:2] else NULL
obj <- DietSeurat(obj, assays = "RNA"); DefaultAssay(obj) <- "RNA"
if (inherits(obj[["RNA"]], "Assay5")) obj[["RNA"]] <- JoinLayers(obj[["RNA"]])
md <- obj@meta.data

# ---- coarse type & compartment from the authors' simspec_cell_class ----
MAP <- c(PDAC = "Malignant", `Malignant:PDAC` = "Malignant", `Malignant acinar` = "Malignant", PDA_OLGC = "Malignant",
         Ductal = "Ductal", Ductal_epithelial = "Ductal", `Ductal Epithelial Cells` = "Ductal", Acinar = "Acinar",
         `Acinar Cells` = "Acinar", `Acinar:REG+` = "Acinar", `Acinar-Ductal` = "Acinar_Ductal", CAFs = "Fibroblast",
         FRCs = "Fibroblast", Endothelial = "Endothelial", Pericytes = "Pericyte", `T/NK` = "T_NK", Macrophages = "Macrophage",
         B = "B_cell", Plasma = "Plasma_cell", Mast = "Mast_cell", Endocrine = "Endocrine", IPMN = "IPMN", Tuft = "Tuft",
         Hepatocytes = "Hepatocyte")
md$coarse <- unname(MAP[md$simspec_cell_class]); md$coarse[is.na(md$coarse)] <- md$simspec_cell_class[is.na(md$coarse)]
CMP <- c(T_NK = "immune", Macrophage = "immune", B_cell = "immune", Plasma_cell = "immune", Mast_cell = "immune",
         Fibroblast = "stroma", Pericyte = "stroma", Endothelial = "stroma")
md$compartment <- unname(CMP[md$coarse]); md$compartment[is.na(md$compartment)] <- ifelse(md$coarse[is.na(md$compartment)] == "Malignant", "malignant", "epithelial")
obj@meta.data <- md
obj <- NormalizeData(obj, verbose = FALSE)

# ---- Lv.2 label transfer: STS (all patients) -> LTS cells, per compartment ----
lv2to1 <- local({ s <- md[!is.na(md$Lv.2.Anno) & md$Group == "STS", ]; t <- table(s$Lv.2.Anno, s$Lv.1.Anno)
                  setNames(colnames(t)[apply(t, 1, which.max)], rownames(t)) })
md$Lv2_final <- md$Lv.2.Anno; md$Lv1_final <- md$Lv.1.Anno; md$label_source <- ifelse(is.na(md$Lv.2.Anno), NA, "author")
md$pred_score <- NA_real_
val <- list()
in25 <- md$Patient_ID %in% names(grp_of)
hold <- intersect(c(gr$patient[gr$group == "9pL"][4], gr$patient[gr$group == "9pS"][2], gr$patient[gr$group == "ctrl"][2]),
                  unique(md$Patient_ID[md$Group == "STS"]))
log("held-out STS patients for validation:", length(hold))
make_ref <- function(cells) {
  r <- subset(obj, cells = cells)
  r <- FindVariableFeatures(r, nfeatures = 2000, verbose = FALSE); r <- ScaleData(r, verbose = FALSE)
  RunPCA(r, npcs = 30, verbose = FALSE)
}
cap <- function(cells, lab, n = 1000) unlist(lapply(split(cells, lab), function(x) if (length(x) > n) sample(x, n) else x), use.names = FALSE)
transfer <- function(ref_cells, q_cells) {
  ref <- make_ref(ref_cells); q <- subset(obj, cells = q_cells)
  an <- FindTransferAnchors(reference = ref, query = q, normalization.method = "LogNormalize", reference.reduction = "pca",
                            dims = 1:30, verbose = FALSE)
  TransferData(anchorset = an, refdata = ref$Lv.2.Anno, dims = 1:30, verbose = FALSE)
}
for (cm in c("immune", "stroma")) {
  isref <- md$compartment == cm & md$Group == "STS" & !is.na(md$Lv.2.Anno)
  # validation: hold out STS patients of the 25
  rc <- rownames(md)[isref & !(md$Patient_ID %in% hold)]; rc <- cap(rc, md[rc, "Lv.2.Anno"])
  qc <- rownames(md)[isref & md$Patient_ID %in% hold]
  if (length(qc) > 50) {
    p <- transfer(rc, qc); tru <- md[qc, "Lv.2.Anno"]; pr <- p[qc, "predicted.id"]
    acc2 <- mean(pr == tru); acc1 <- mean(lv2to1[pr] == lv2to1[tru])
    rec <- tapply(pr == tru, tru, mean); n <- table(tru)
    val[[cm]] <- data.frame(compartment = cm, label = names(rec), n = as.integer(n[names(rec)]), recall = as.numeric(rec),
                            recall_Lv1 = as.numeric(tapply(lv2to1[pr] == lv2to1[tru], tru, mean)[names(rec)]),
                            overall_Lv2 = acc2, overall_Lv1 = acc1)
    log(cm, "hold-out accuracy Lv2", round(acc2, 3), "Lv1", round(acc1, 3), "n", length(qc))
  }
  # real transfer to LTS cells of the 25 patients
  rc <- rownames(md)[isref]; rc <- cap(rc, md[rc, "Lv.2.Anno"])
  qc <- rownames(md)[md$compartment == cm & in25 & md$Group == "LTS"]
  if (length(qc)) {
    p <- transfer(rc, qc)
    md[qc, "Lv2_final"] <- p[qc, "predicted.id"]; md[qc, "pred_score"] <- p[qc, "prediction.score.max"]
    md[qc, "Lv1_final"] <- lv2to1[p[qc, "predicted.id"]]; md[qc, "label_source"] <- "transfer"
    log(cm, "transferred", length(qc), "LTS cells; median score", round(median(p[qc, "prediction.score.max"]), 3))
  }
}
if (length(val)) write.table(do.call(rbind, val), file.path(out, "transfer_validation.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
# malignant / epithelial cells without Lv labels: use simspec class
nl <- is.na(md$Lv2_final); md$Lv2_final[nl] <- md$simspec_cell_class[nl]; md$Lv1_final[nl] <- md$simspec_cell_class[nl]
md$label_source[nl] <- "simspec"
obj@meta.data <- md

# ---- restrict to the 25 patients ----
obj <- subset(obj, cells = rownames(md)[in25]); md <- obj@meta.data
obj$grp <- unname(grp_of[obj$Patient_ID]); md <- obj@meta.data; log("cells in 25 patients", ncol(obj))

# ---- module scores ----
GS <- list(
  ISG = c("ISG15", "IFIT1", "IFIT2", "IFIT3", "IFI6", "IFI44L", "MX1", "MX2", "OAS1", "OAS2", "OAS3", "RSAD2", "IRF7", "STAT1", "STAT2",
          "IRF9", "XAF1", "BST2", "HERC5", "EPSTI1", "CMPK2"),
  IFNG_chemokine = c("CXCL9", "CXCL10", "CXCL11", "STAT1", "IRF1", "IDO1", "GBP1", "GBP4", "GBP5"),
  MHCI = c("HLA-A", "HLA-B", "HLA-C", "HLA-E", "B2M", "TAP1", "TAP2", "TAPBP", "NLRC5", "PSMB8", "PSMB9"),
  MHCII = c("HLA-DRA", "HLA-DRB1", "HLA-DPA1", "HLA-DPB1", "HLA-DQA1", "HLA-DQB1", "CD74", "CIITA"),
  Cytotoxic = c("GZMA", "GZMB", "GZMH", "GZMK", "PRF1", "NKG7", "GNLY", "IFNG"),
  Exhaustion = c("PDCD1", "TOX", "HAVCR2", "LAG3", "TIGIT", "CTLA4", "ENTPD1", "CXCL13"),
  cDC1 = c("CLEC9A", "XCR1", "BATF3", "IRF8", "CADM1"),
  SPP1_TAM = c("SPP1", "APOE", "TREM2", "GPNMB", "LGALS3", "FN1"),
  iCAF = c("IL6", "CXCL12", "CFD", "PDGFRA", "LIF", "CXCL1", "HAS1", "C3"),
  myCAF = c("ACTA2", "TAGLN", "MYL9", "POSTN", "TPM2", "COL11A1", "LRRC15"))
GS <- lapply(GS, intersect, rownames(obj))
writeLines(sprintf("%s\t%s", names(GS), sapply(GS, paste, collapse = ",")), file.path(out, "module_genesets_used.tsv"))
obj <- AddModuleScore(obj, features = GS, name = "MS_", seed = 20261212)
sc <- grep("^MS_", colnames(obj@meta.data)); colnames(obj@meta.data)[sc] <- paste0("score_", names(GS))
md <- obj@meta.data

# ---- cell metadata export ----
keep <- c("Sample", "Patient_ID", "grp", "Group", "simspec_cell_class", "coarse", "compartment", "Lv.1.Anno", "Lv.2.Anno",
          "Lv1_final", "Lv2_final", "label_source", "pred_score", "nCount_RNA", "nFeature_RNA", grep("^score_", colnames(md), value = TRUE))
cm <- data.frame(cell_id = rownames(md), md[, intersect(keep, colnames(md))], check.names = FALSE)
if (!is.null(um)) { cm$UMAP_1 <- um[rownames(md), 1]; cm$UMAP_2 <- um[rownames(md), 2] }
write.table(cm, gzfile(file.path(out, "cell_metadata_25pts.tsv.gz")), sep = "\t", quote = FALSE, row.names = FALSE)

# ---- pseudobulk raw counts: patient x type ----
cnt <- LayerData(obj, layer = "counts")
pb <- function(lab) {
  key <- paste(md$Patient_ID, lab, sep = "|"); f <- factor(key)
  M <- sparseMatrix(i = seq_along(f), j = as.integer(f), x = 1, dims = c(length(f), nlevels(f)), dimnames = list(NULL, levels(f)))
  X <- cnt %*% M; k <- do.call(rbind, strsplit(colnames(X), "|", fixed = TRUE))
  list(counts = X, meta = data.frame(id = colnames(X), patient = k[, 1], type = k[, 2], n_cells = as.integer(colSums(M))))
}
for (lv in c("coarse", "Lv1_final", "Lv2_final")) { saveRDS(pb(md[[lv]]), file.path(out, paste0("pseudobulk_", lv, ".rds"))); log("pseudobulk", lv) }

# ---- panel genes (cell-level logNorm, sparse) ----
PANEL <- unique(c(unlist(GS), "IFNE", "IFNAR1", "IFNAR2", "CXCR3", "IFNG", "IFNGR1", "IFNGR2", "IRF1", "CD274", "PDCD1", "IL15", "IL15RA",
                  "IL2RB", "IL2RG", "CD80", "CD86", "CD28", "CXCL12", "CXCR4", "TGFB1", "TGFBR1", "TGFBR2", "PTPRC", "CD8A", "CD8B", "CD4",
                  "FOXP3", "IL2RA", "CD1C", "FCER1A", "CLEC10A", "CD3E", "CD68", "CD163", "MIR31HG", "CDKN2A", "MTAP", "KLHL9", "JAK1",
                  "JAK2", "TYK2", "STING1", "CGAS", "ACKR1", "CCL5", "CCL19", "CCL21", "XCL1", "XCL2", "FLT3LG"))
PANEL <- intersect(PANEL, rownames(obj))
saveRDS(LayerData(obj, layer = "data")[PANEL, ], file.path(out, "panel_genes_lognorm.rds")); log("panel genes", length(PANEL))

# ---- CellChat input: LR genes, <=300 cells per patient x Lv1_final ----
lr <- intersect(readLines(lrfile), rownames(obj))
cc <- unlist(lapply(split(rownames(md), paste(md$Patient_ID, md$Lv1_final)), function(x) if (length(x) > 300) sample(x, 300) else x), use.names = FALSE)
saveRDS(list(data = LayerData(obj, layer = "data")[lr, cc], meta = md[cc, c("Patient_ID", "grp", "Group", "coarse", "Lv1_final", "Lv2_final")]),
        file.path(out, "cellchat_input.rds")); log("cellchat input", length(lr), "genes x", length(cc), "cells")

# ---- UMAP figures ----
if (!is.null(um)) {
  d <- cbind(cm[, c("grp", "coarse", "Lv1_final", "Patient_ID")], UMAP_1 = cm$UMAP_1, UMAP_2 = cm$UMAP_2)
  d$grp <- factor(d$grp, levels = c("ctrl", "9pS", "9pL")); d <- d[sample(nrow(d)), ]
  th <- theme_classic(base_size = 10) + theme(axis.text = element_blank(), axis.ticks = element_blank())
  lab <- aggregate(cbind(UMAP_1, UMAP_2) ~ coarse, d, median)
  p1 <- ggplot(d, aes(UMAP_1, UMAP_2, colour = coarse)) + geom_point(size = 0.05, alpha = 0.4) +
    geom_text(data = lab, aes(label = coarse), colour = "black", size = 3) + guides(colour = guide_legend(override.aes = list(size = 2, alpha = 1))) +
    labs(title = sprintf("snRNA atlas, 25 WGS-matched patients (%s nuclei)", format(nrow(d), big.mark = ",")), colour = NULL) + th
  p2 <- ggplot(d, aes(UMAP_1, UMAP_2)) + geom_point(data = d[, c("UMAP_1", "UMAP_2")], colour = "grey88", size = 0.03) +
    geom_point(aes(colour = coarse), size = 0.05, alpha = 0.5) + facet_wrap(~grp) + NoLegend() + th + labs(title = "by 9p21 group")
  g <- p1 / p2 + plot_layout(heights = c(1.4, 1))
  ggsave(file.path(out, "umap_atlas_25pts.png"), g, width = 11, height = 12, dpi = 200)
  ggsave(file.path(out, "umap_atlas_25pts.pdf"), g, width = 11, height = 12)
}
writeLines(capture.output(sessionInfo()), file.path(out, "sessionInfo.txt"))
log("done")
