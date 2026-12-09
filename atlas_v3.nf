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
    # Zenodo serves ~5 MB/s per connection: fetch 1 GiB byte ranges in parallel, each retried on its own.
    size=\$(curl -fsSIL '${params.atlas_url}' | grep -i '^content-length' | tail -1 | tr -dc '0-9')
    chunk=1073741824; n=\$(( (size + chunk - 1) / chunk ))
    fetch() {
        i=\$1; s=\$(( i * \$chunk )); e=\$(( s + \$chunk - 1 )); [ \$e -ge \$size ] && e=\$(( \$size - 1 ))
        want=\$(( e - s + 1 ))
        for a in \$(seq 1 20); do
            curl -fsSL -r \$s-\$e -o part_\$(printf %04d \$i) '${params.atlas_url}' && [ \$(wc -c < part_\$(printf %04d \$i)) -eq \$want ] && return 0
            sleep 30
        done
        return 1
    }
    export -f fetch; export size chunk
    seq 0 \$(( n - 1 )) | xargs -P ${task.cpus * 4} -I{} bash -c 'fetch {}'
    cat part_* > scAtlas.rds.gz && rm part_*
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
