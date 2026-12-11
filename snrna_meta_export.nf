// Export the per-nucleus metadata table (incl. Lv.1.Anno / Lv.2.Anno) of the full in-house snRNA
// object (pdac.merged.simpec.sct.RDS). No expression data leaves the bucket: only meta.data columns.
nextflow.enable.dsl = 2
params.rds = null
params.outdir = null

process EXPORT_META {
    publishDir "${params.outdir}", mode: 'copy'
    cpus 2
    memory { task.attempt == 1 ? 64.GB : 128.GB }
    time 2.h
    errorStrategy { task.exitStatus in [137, 143, 104, 2147483647] ? 'retry' : 'terminate' }
    maxRetries 2
    input:
    path rds
    output:
    path 'meta/*'
    script:
    """
    set -o pipefail
    export R_LIBS_USER="\$PWD/Rlib"; mkdir -p "\$R_LIBS_USER" meta
    Rscript -e 'BiocManager::install("SeuratObject", lib = Sys.getenv("R_LIBS_USER"), Ncpus = 2, update = FALSE, ask = FALSE)' > meta/install.log 2>&1
    Rscript -e '
      suppressPackageStartupMessages(library(SeuratObject))
      o <- readRDS("${rds}")
      m <- o@meta.data
      cat("cells", nrow(m), "\\n")
      keep <- intersect(c("orig.ident", "Sample", "Patient_ID", "Group", "ICGC_ID", "simspec_cell_class", "cell_class",
                          "integrated_simspec_cell_class", "Lv.1.Anno", "Lv.2.Anno", "infercnv_subcluster", "nCount_RNA", "nFeature_RNA"), colnames(m))
      d <- data.frame(cell_id = rownames(m), m[, keep, drop = FALSE], check.names = FALSE)
      for (k in names(d)) if (is.factor(d[[k]])) d[[k]] <- as.character(d[[k]])
      write.table(d, gzfile("meta/snrna_full_cell_metadata.tsv.gz"), sep = "\\t", quote = FALSE, row.names = FALSE)
      print(table(is.na(d[["Lv.1.Anno"]]), d[["Group"]], useNA = "ifany"))
      writeLines(capture.output(sessionInfo()), "meta/sessionInfo.txt")
    ' 2>&1 | tee meta/export.log
    """
}

workflow {
    if (!params.outdir || !params.rds) error 'Set --rds and --outdir'
    EXPORT_META(channel.fromPath(params.rds, checkIfExists: true))
}
