// 9p21 mechanistic analysis inputs from the full in-house snRNA object (pdac.merged.simpec.sct.RDS):
// Lv.2 label transfer STS -> LTS, module scores, pseudobulk (patient x cell type), panel genes,
// CellChat input, UMAP atlas. Only small tables/figures are published.
nextflow.enable.dsl = 2
params.rds = null
params.groups = null
params.lr_genes = null
params.outdir = null

process MECH_9P21 {
    publishDir "${params.outdir}", mode: 'copy'
    cpus 4
    memory { task.attempt == 1 ? 120.GB : 200.GB }
    time 8.h
    errorStrategy { task.exitStatus in [137, 143, 104, 2147483647] ? 'retry' : 'terminate' }
    maxRetries 2
    input:
    path rds
    path groups
    path lr_genes
    output:
    path 'mech/*'
    script:
    """
    set -o pipefail
    export R_LIBS_USER="\$PWD/Rlib"; mkdir -p "\$R_LIBS_USER" mech
    Rscript -e 'BiocManager::install(c("Seurat", "patchwork"), lib = Sys.getenv("R_LIBS_USER"), Ncpus = 4, update = FALSE, ask = FALSE); library(Seurat); cat("Seurat", as.character(packageVersion("Seurat")), "\\n")' > mech/install.log 2>&1
    mech_9p21.R ${rds} ${groups} ${lr_genes} mech 2>&1 | tee mech/run.log
    """
}

workflow {
    if (!params.outdir || !params.rds || !params.groups || !params.lr_genes) error 'Set --rds, --groups, --lr_genes and --outdir'
    MECH_9P21(channel.fromPath(params.rds, checkIfExists: true), channel.fromPath(params.groups, checkIfExists: true),
              channel.fromPath(params.lr_genes, checkIfExists: true))
}
