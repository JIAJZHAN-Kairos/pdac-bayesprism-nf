nextflow.enable.dsl=2

// Reference v3, step 1: fetch the Loveless et al. 2024 PDAC scRNA atlas (Zenodo 14199536, CC-BY-4.0)
// and dump its structure, cell metadata and raw-count layers so the cell-type mapping can be designed.
params.atlas_url = 'https://zenodo.org/api/records/14199536/files/scAtlas.rds.gz/content'
params.atlas_md5 = '705078352e1feb260a64cec67c64ade0'
params.atlas = null    // an existing copy (skips the download)
params.outdir = null

process DOWNLOAD_ATLAS {
    publishDir "${params.outdir}/inputs", mode: 'copy'
    output:
    path 'scAtlas.rds.gz'
    script:
    """
    for i in \$(seq 1 30); do
        curl -fsSL -C - -o scAtlas.rds.gz '${params.atlas_url}' && break
        echo "attempt \$i failed; retrying" >&2; sleep 60
    done
    echo '${params.atlas_md5}  scAtlas.rds.gz' | md5sum -c -
    """
}

process INSPECT_ATLAS {
    publishDir "${params.outdir}", mode: 'copy'
    input:
    path atlas
    output:
    path 'atlas_inspect/*'
    path 'atlas_counts/*'
    script:
    """
    set -o pipefail
    export R_LIBS_USER="\$PWD/Rlib"; mkdir -p "\$R_LIBS_USER" atlas_inspect
    Rscript -e 'install.packages("SeuratObject", lib = Sys.getenv("R_LIBS_USER"), Ncpus = 4); library(SeuratObject); cat("SeuratObject", as.character(packageVersion("SeuratObject")), "\\n")' > atlas_inspect/install.log 2>&1
    gzip -dc ${atlas} > atlas.rds    # the Zenodo file is a gzip of the RDS; readRDS handles any inner compression
    ls -l atlas.rds >> atlas_inspect/install.log
    inspect_atlas.R atlas.rds atlas_inspect atlas_counts 2>&1 | tee atlas_inspect/inspect.log
    rm -f atlas.rds
    """
}

workflow {
    if (!params.outdir) error 'Set --outdir'
    atlas = params.atlas ? channel.fromPath(params.atlas, checkIfExists: true) : DOWNLOAD_ATLAS()
    INSPECT_ATLAS(atlas)
}
