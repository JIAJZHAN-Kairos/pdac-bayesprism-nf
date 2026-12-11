#!/usr/bin/env Rscript
# Seurat plots of 9p21 genes on the FULL in-house snRNA object (pdac.merged.simpec.sct.RDS, 155,148 nuclei).
# Groups (by WGS 9p21 homozygous deletion): ctrl = no 9p21 HomDel; 9pS = CDKN2A/B (+MTAP) deleted, IFNE kept;
# 9pL = deletion extends over MIR31HG/IFNE. Malignant = simspec_cell_class in PDAC/Malignant:PDAC/Malignant acinar/PDA_OLGC.
# usage: plot_9p21_seurat.R <rds> <outdir> <groups.tsv: patient<TAB>group (ctrl|9pS|9pL), in display order>
suppressPackageStartupMessages({ library(Seurat); library(Matrix); library(ggplot2); library(patchwork) })
args <- commandArgs(trailingOnly = TRUE); out <- args[[2]]; dir.create(out, showWarnings = FALSE, recursive = TRUE)
log <- function(...) { cat(format(Sys.time()), ..., "\n"); flush.console() }
log("reading", args[[1]])
obj <- readRDS(args[[1]])
log("class", class(obj), "assays", paste(Assays(obj), collapse = ","), "cells", ncol(obj))
md <- obj@meta.data
stopifnot(all(c("Patient_ID", "simspec_cell_class") %in% names(md)))
G <- read.delim(args[[3]], colClasses = "character")
S9 <- G$patient[G$group == "9pS"]; L9 <- G$patient[G$group == "9pL"]; CT <- G$patient[G$group == "ctrl"]
stopifnot(length(S9) > 0, length(L9) > 0, length(CT) > 0)
pat <- as.character(md$Patient_ID)
grp <- ifelse(pat %in% S9, "9pS", ifelse(pat %in% L9, "9pL", ifelse(pat %in% CT, "ctrl", NA)))
cells <- rownames(md)[!is.na(grp)]
log("cells in the 25 patients", length(cells))

DefaultAssay(obj) <- "RNA"
for (a in setdiff(Assays(obj), "RNA")) obj[[a]] <- NULL
obj <- DietSeurat(obj, assays = "RNA", dimreducs = NULL, graphs = NULL)
obj <- subset(obj, cells = cells)
if (inherits(obj[["RNA"]], "Assay5") && length(Layers(obj[["RNA"]], search = "counts")) > 1) obj <- JoinLayers(obj)
obj <- NormalizeData(obj, normalization.method = "LogNormalize", scale.factor = 1e4, verbose = FALSE)
gc()
md <- obj@meta.data; pat <- as.character(md$Patient_ID)
obj$grp <- ifelse(pat %in% S9, "9pS", ifelse(pat %in% L9, "9pL", "ctrl"))
obj$patient <- pat
obj$mal <- md$simspec_cell_class %in% c("PDAC", "Malignant:PDAC", "Malignant acinar", "PDA_OLGC")
obj$group <- paste(obj$grp, ifelse(obj$mal, "malignant", "non-malignant"))
write.table(as.data.frame(table(patient = obj$patient, grp = obj$grp, malignant = obj$mal)),
            file.path(out, "cell_counts.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
nm <- table(obj$grp[obj$mal]); log("malignant nuclei", paste(names(nm), nm, collapse = " "))

order_all <- c("CDKN2B", "CDKN2B-AS1", "CDKN2A", "MTAP", "MIR31HG", "IFNE", "IFNA1", "IFNA8", "IFNA2", "IFNA13", "IFNA6",
               "KLHL9", "IFNA5", "IFNA14", "IFNA17", "IFNA16", "IFNA10", "IFNA7", "IFNA4", "IFNA21", "IFNW1", "IFNB1")
feat <- order_all[order_all %in% rownames(obj)]; miss <- setdiff(order_all, feat)
log("plotted", paste(feat, collapse = ","), "| missing", paste(miss, collapse = ","))
cap <- paste0("Full snRNA object (155,148 nuclei). Genomic order chr9 22.0 -> 21.08 Mb (CDKN2B -> IFNB1).\nNot in the RNA assay: ",
              paste(strwrap(paste(miss, collapse = ", "), 100), collapse = "\n"),
              sprintf(".\nMalignant nuclei: ctrl %d, 9pS %d, 9pL %d. ctrl = no 9p21 HomDel (%d pts); 9pS %d, 9pL %d pts.",
                      nm["ctrl"], nm["9pS"], nm["9pL"], length(CT), length(S9), length(L9)))

# ---- 1. 9p21 DotPlot: groups + per patient ----
obj$group <- factor(obj$group, levels = rev(c("ctrl malignant", "9pS malignant", "9pL malignant",
                                               "ctrl non-malignant", "9pS non-malignant", "9pL non-malignant")))
p1 <- DotPlot(obj, features = feat, group.by = "group", dot.scale = 7) + RotatedAxis() +
  labs(title = "9p21 genes: ctrl / 9pS / 9pL (full snRNA)", x = NULL, y = NULL, caption = cap) +
  theme(plot.caption = element_text(size = 7, hjust = 0), plot.title = element_text(size = 11))
sm <- subset(obj, subset = mal & grp != "ctrl")
sm$pt <- factor(paste0(sm$patient, " (", sm$grp, ")"), levels = rev(c(paste0(S9, " (9pS)"), paste0(L9, " (9pL)"))))
p2 <- DotPlot(sm, features = feat, group.by = "pt", dot.scale = 7) + RotatedAxis() +
  labs(title = "Per patient, malignant nuclei", x = NULL, y = NULL,
       caption = "Malignant nuclei per patient, 9pS and 9pL only.") +
  theme(plot.caption = element_text(size = 7, hjust = 0), plot.title = element_text(size = 11))
g <- p1 / p2 + plot_layout(heights = c(1, 1.3))
ggsave(file.path(out, "full_dotplot_9p21_ctrl_9pS_9pL.pdf"), g, width = 8, height = 9.5)
ggsave(file.path(out, "full_dotplot_9p21_ctrl_9pS_9pL.png"), g, width = 8, height = 9.5, dpi = 200)
write.table(p1$data, file.path(out, "full_dotplot_9p21_group_data.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(p2$data, file.path(out, "full_dotplot_9p21_patient_data.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
log("dotplot done")

# ---- 2. IFNE: VlnPlot + single-gene DotPlot, malignant pooled per group ----
ma <- subset(obj, subset = mal)
ma$grp <- factor(ma$grp, levels = c("ctrl", "9pS", "9pL"))
ic <- LayerData(ma, layer = "counts")["IFNE", ] > 0
tab <- table(factor(ma$grp, levels = c("ctrl", "9pS", "9pL")), factor(ic, levels = c(FALSE, TRUE))); print(tab)
f <- fisher.test(tab[c("9pS", "9pL"), ]); fc <- fisher.test(tab[c("ctrl", "9pL"), ])
pc <- 100 * tab[, "TRUE"] / rowSums(tab)
lab <- sprintf("%s: %d/%d (%.2f%%)", rownames(tab), tab[, "TRUE"], rowSums(tab), pc)
pv <- VlnPlot(ma, features = "IFNE", group.by = "grp", pt.size = 0.1, cols = c("#7f7f7f", "#1f77b4", "#d62728")) +
  labs(title = "IFNE, malignant nuclei (full snRNA)", x = NULL,
       subtitle = paste0(paste(lab, collapse = "\n"),
                         sprintf("\nFisher (cells, not independent): 9pS vs 9pL p=%.2g; ctrl vs 9pL p=%.2g", f$p.value, fc$p.value))) +
  NoLegend() + theme(plot.subtitle = element_text(size = 7))
sp <- subset(ma, subset = grp != "ctrl")
sp$pt <- factor(paste0(sp$patient, " (", sp$grp, ")"), levels = c(paste0(S9, " (9pS)"), paste0(L9, " (9pL)")))
pv2 <- VlnPlot(sp, features = "IFNE", group.by = "pt", pt.size = 0.1, cols = c(rep("#1f77b4", length(S9)), rep("#d62728", length(L9)))) +
  labs(title = "IFNE per patient (malignant)", x = NULL,
       caption = sprintf("Full snRNA object.\nctrl = no 9p21 homozygous deletion (%d patients).", length(CT))) +
  NoLegend() + theme(plot.caption = element_text(size = 7, hjust = 0))
gv <- wrap_plots(pv, pv2, ncol = 2, widths = c(1.2, 2))
ggsave(file.path(out, "full_vln_IFNE_ctrl_9pS_9pL.pdf"), gv, width = 10, height = 4.8)
ggsave(file.path(out, "full_vln_IFNE_ctrl_9pS_9pL.png"), gv, width = 10, height = 4.8, dpi = 200)

lv <- c("ctrl", "9pS", "9pL")
ma$lab <- factor(sprintf("%s (%d/%d)", ma$grp, tab[as.character(ma$grp), "TRUE"], rowSums(tab)[as.character(ma$grp)]),
                 levels = rev(sprintf("%s (%d/%d)", lv, tab[lv, "TRUE"], rowSums(tab)[lv])))
pd <- DotPlot(ma, features = "IFNE", group.by = "lab", dot.scale = 10, scale = FALSE) +
  labs(title = "IFNE, malignant nuclei (full snRNA)", x = NULL, y = NULL,
       caption = sprintf("Pooled per group; label = nuclei with IFNE UMI>0 / all. Dot-size scale tops out at %.2f%%.\nctrl %d pts; 9pS %d pts; 9pL %d pts.", max(pc), length(CT), length(S9), length(L9))) +
  theme(plot.caption = element_text(size = 7, hjust = 0), plot.title = element_text(size = 11))
ggsave(file.path(out, "full_dotplot_IFNE_ctrl_9pS_9pL.pdf"), pd, width = 6, height = 4.6)
ggsave(file.path(out, "full_dotplot_IFNE_ctrl_9pS_9pL.png"), pd, width = 6, height = 4.6, dpi = 200)
log("IFNE plots done")

# ---- 3. per-patient detection (nuclei with UMI>0), malignant vs own non-malignant ----
genes <- intersect(c("MLLT3", "FOCAD", "HACD4", "IFNB1", "IFNW1", "IFNA1", "IFNA8", "KLHL9", "IFNE", "MIR31HG", "MTAP",
                     "CDKN2A", "CDKN2B-AS1", "CDKN2B", "DMRTA1"), rownames(obj))
C <- LayerData(obj, layer = "counts")[genes, , drop = FALSE] > 0
key <- paste(obj$patient, obj$grp, obj$mal, sep = "|")
res <- do.call(rbind, lapply(split(seq_len(ncol(obj)), key), function(ix) {
  k <- strsplit(key[ix[1]], "|", fixed = TRUE)[[1]]
  data.frame(patient = k[1], grp = k[2], malignant = k[3], n = length(ix),
             as.list(Matrix::rowSums(C[, ix, drop = FALSE])), check.names = FALSE)
}))
write.table(res[order(res$grp, res$patient, res$malignant), ], file.path(out, "full_gene_detection_9p21_per_patient.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
writeLines(capture.output(sessionInfo()), file.path(out, "sessionInfo.txt"))
log("done")
