nextflow.enable.dsl=2

// Reference v3, step 2: build the BayesPrism reference from the Loveless 2024 atlas (outputs of atlas_v3.nf)
// plus normal-liver hepatocytes from CELLxGENE, then deconvolve the bulk mixtures with it.
params.counts = null       // atlas_counts/counts_counts.rds from atlas_v3.nf
params.meta = null         // atlas_inspect/cell_metadata.tsv.gz from atlas_v3.nf
params.mixtures = null     // glob of mixture_<source>.rds (samples x genes counts)
params.outdir = null
params.run_bayesprism = true
params.gtf_url = 'https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_32/gencode.v32.basic.annotation.gtf.gz'
params.liver_h5ad = [
    'guilliams2022_liver': 'https://datasets.cellxgene.cziscience.com/a2ebec68-7e59-4c44-a88f-c9ef87139d2e.h5ad',   // Guilliams et al. 2022 Cell, all cells
    'tabula_sapiens_liver': 'https://datasets.cellxgene.cziscience.com/a4b3a49e-062b-4e3f-8915-02f40607651f.h5ad'   // Tabula Sapiens 2022, liver
]

// Same as BAYESPRISM in main.nf, publishing under <outdir>/results.
process BAYESPRISM_V3 {
    tag "${source}"
    publishDir { "${params.outdir}/results/${source}" }, mode: 'copy'
    input:
    tuple val(source), path(mixture)
    path reference
    output:
    path '*.{tsv,rds,log}'
    script:
    """
    export R_LIBS_USER="\$PWD/Rlib"
    install_bayesprism.R "\$R_LIBS_USER" ${task.cpus} > install.log 2>&1
    run_bayesprism_source.R '${source}' '${mixture}' '${reference}' . ${task.cpus}
    """
}

process FETCH_INPUTS {
    publishDir "${params.outdir}/inputs", mode: 'copy', pattern: 'genes_gencode_v32.tsv'
    output:
    path '*.h5ad', emit: liver
    path 'genes_gencode_v32.tsv', emit: genes
    script:
    def dl = params.liver_h5ad.collect { k, v -> "curl -fsSL --retry 10 -o ${k}.h5ad '${v}'" }.join('\n    ')
    """
    ${dl}
    curl -fsSL --retry 10 '${params.gtf_url}' | gzip -dc | awk -F'\\t' '\$3=="gene"{match(\$9,/gene_name "[^"]+"/); gn=substr(\$9,RSTART+11,RLENGTH-12); match(\$9,/gene_type "[^"]+"/); gt=substr(\$9,RSTART+11,RLENGTH-12); match(\$9,/gene_id "[^"]+"/); gi=substr(\$9,RSTART+9,RLENGTH-10); print \$1"\\t"\$4"\\t"gn"\\t"gt"\\t"gi}' > genes_gencode_v32.tsv
    test \$(wc -l < genes_gencode_v32.tsv) -gt 50000
    """
}

process BUILD_REFERENCE_V3 {
    publishDir "${params.outdir}/reference", mode: 'copy'
    input:
    path counts
    path meta
    path genes
    path liver
    output:
    path 'bayesprism_reference_v3.rds', emit: reference
    path 'qc/*'
    path '*.log'
    script:
    """
    set -o pipefail
    export R_LIBS_USER="\$PWD/Rlib"
    install_bayesprism.R "\$R_LIBS_USER" ${task.cpus} > install.log 2>&1
    Rscript -e '.libPaths(c(Sys.getenv("R_LIBS_USER"), .libPaths())); BiocManager::install(c("rhdf5", "data.table"), lib = Sys.getenv("R_LIBS_USER"), update = FALSE, ask = FALSE); library(rhdf5); library(data.table)' >> install.log 2>&1
    build_reference_v3.R ${counts} ${meta} ${genes} . ${task.cpus} ${liver} 2>&1 | tee build.log
    """
}

workflow {
    if (!params.counts || !params.meta || !params.outdir) error 'Set --counts, --meta and --outdir'
    FETCH_INPUTS()
    BUILD_REFERENCE_V3(file(params.counts, checkIfExists: true), file(params.meta, checkIfExists: true),
                       FETCH_INPUTS.out.genes, FETCH_INPUTS.out.liver)
    if (params.run_bayesprism) {
        if (!params.mixtures) error 'Set --mixtures (or --run_bayesprism false)'
        mixtures = channel.fromPath(params.mixtures, checkIfExists: true).map { f -> tuple(f.baseName.replaceFirst(/^mixture_/, ''), f) }
        BAYESPRISM_V3(mixtures, BUILD_REFERENCE_V3.out.reference.first())
    }
}
