// Seurat plots of 9p21 genes (ctrl / 9pS / 9pL) on the full in-house snRNA object
// (pdac.merged.simpec.sct.RDS, 155,148 nuclei). Only figures + small tables are published.
nextflow.enable.dsl = 2
params.rds = null
params.groups = null
params.outdir = null

process PLOT_9P21 {
    publishDir "${params.outdir}", mode: 'copy'
    cpus 4
    memory { task.attempt == 1 ? 96.GB : 180.GB }
    time 4.h
    errorStrategy { task.exitStatus in [137, 143, 104, 2147483647] ? 'retry' : 'terminate' }
    maxRetries 2
    input:
    path rds
    path groups
    output:
    path 'plots_9p21/*'
    script:
    """
    set -o pipefail
    export R_LIBS_USER="\$PWD/Rlib"; mkdir -p "\$R_LIBS_USER" plots_9p21
    Rscript -e 'BiocManager::install(c("Seurat", "patchwork"), lib = Sys.getenv("R_LIBS_USER"), Ncpus = 4, update = FALSE, ask = FALSE); library(Seurat); cat("Seurat", as.character(packageVersion("Seurat")), "\\n")' > plots_9p21/install.log 2>&1
    plot_9p21_seurat.R ${rds} plots_9p21 ${groups} 2>&1 | tee plots_9p21/plot.log
    """
}

workflow {
    if (!params.outdir || !params.rds || !params.groups) error 'Set --rds, --groups and --outdir'
    PLOT_9P21(channel.fromPath(params.rds, checkIfExists: true), channel.fromPath(params.groups, checkIfExists: true))
}
