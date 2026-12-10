nextflow.enable.dsl=2

// Reference v3b: decontX-cleaned variants of reference v3, Hepatocyte used only for liver biopsies.
// Non-liver mixtures run against every *_nohep variant; the liver biopsies of params.liver_source are split
// into their own mixture and run against every *_hep variant.
params.reference = null      // bayesprism_reference_v3.rds from reference_v3.nf
params.mixtures = null       // glob of mixture_<source>.rds (samples x genes counts)
params.liver_samples = null  // text file, one mixture row name per line: liver biopsies
params.liver_source = 'local_WTS_quant'
params.outdir = null

process BUILD_REFERENCE_V3B {
    publishDir "${params.outdir}/reference", mode: 'copy'
    input:
    path reference
    output:
    path 'ref_*.rds', emit: refs
    path 'qc/*'
    path '*.log'
    script:
    """
    set -o pipefail
    export R_LIBS_USER="\$PWD/Rlib"; mkdir -p "\$R_LIBS_USER"
    # decontX: standalone Bioconductor package, falling back to celda (which also exports decontX)
    Rscript -e '.libPaths(c(Sys.getenv("R_LIBS_USER"), .libPaths())); o <- list(lib = Sys.getenv("R_LIBS_USER"), update = FALSE, ask = FALSE, Ncpus = ${task.cpus}); do.call(BiocManager::install, c(list(c("data.table", "decontX")), o)); if (!requireNamespace("decontX", quietly = TRUE)) do.call(BiocManager::install, c(list("celda"), o)); library(data.table); stopifnot(requireNamespace("decontX", quietly = TRUE) || requireNamespace("celda", quietly = TRUE))' 2>&1 | tee install.log | { grep -iE "error|warning|fail|non-zero|DONE [(]" >&2 || true; }
    build_reference_v3b.R ${reference} . ${task.cpus} 2>&1 | tee build.log
    """
    stub:
    """
    mkdir qc; touch qc/x.tsv build.log ref_A_nohep.rds ref_B_dx_nohep.rds ref_C_dx_nocyc_nohep.rds ref_B_dx_hep.rds ref_C_dx_nocyc_hep.rds
    """
}

process SPLIT_LIVER {
    tag "${source}"
    input:
    tuple val(source), path(mixture)
    path liver_samples
    output:
    tuple val("${source}_liver"), path("mixture_${source}_liver.rds"), emit: liver
    tuple val("${source}_nonliver"), path("mixture_${source}_nonliver.rds"), emit: nonliver
    script:
    """
    Rscript -e '
      x <- readRDS("${mixture}"); ids <- readLines("${liver_samples}"); ids <- ids[nzchar(ids)]
      miss <- setdiff(ids, rownames(x)); if (length(miss)) stop("liver samples not in mixture: ", paste(head(miss), collapse = ", "))
      lv <- rownames(x) %in% ids
      saveRDS(x[lv, , drop = FALSE], "mixture_${source}_liver.rds"); saveRDS(x[!lv, , drop = FALSE], "mixture_${source}_nonliver.rds")
      cat("liver", sum(lv), "non-liver", sum(!lv), "\\n")'
    """
    stub:
    """
    touch mixture_${source}_liver.rds mixture_${source}_nonliver.rds
    """
}

// Same as BAYESPRISM in main.nf, publishing under <outdir>/results/<variant>/<source>.
process BAYESPRISM_V3B {
    tag "${variant}:${source}"
    publishDir { "${params.outdir}/results/${variant}/${source}" }, mode: 'copy'
    input:
    tuple val(variant), path(reference), val(source), path(mixture)
    output:
    path '*.{tsv,rds,log}'
    script:
    """
    export R_LIBS_USER="\$PWD/Rlib"
    install_bayesprism.R "\$R_LIBS_USER" ${task.cpus} > install.log 2>&1
    run_bayesprism_source.R '${source}' '${mixture}' '${reference}' . ${task.cpus}
    """
    stub:
    """
    echo ${variant} ${reference} ${source} ${mixture} > final_type_fraction.tsv
    """
}

workflow {
    if (!params.reference || !params.mixtures || !params.liver_samples || !params.outdir) error 'Set --reference, --mixtures, --liver_samples and --outdir'
    BUILD_REFERENCE_V3B(file(params.reference, checkIfExists: true))
    refs = BUILD_REFERENCE_V3B.out.refs.flatten().map { f -> tuple(f.baseName.replaceFirst(/^ref_/, ''), f) }
    nohep = refs.filter { it[0].endsWith('_nohep') }
    hep = refs.filter { it[0].endsWith('_hep') }      // '_nohep' does not end with '_hep'

    mixtures = channel.fromPath(params.mixtures, checkIfExists: true).map { f -> tuple(f.baseName.replaceFirst(/^mixture_/, ''), f) }
    byLiver = mixtures.branch { liver: it[0] == params.liver_source
                                other: true }
    SPLIT_LIVER(byLiver.liver, file(params.liver_samples, checkIfExists: true))
    nonliver = byLiver.other.mix(SPLIT_LIVER.out.nonliver)

    runs = nonliver.combine(nohep).map { s, m, v, r -> tuple(v, r, s, m) }
        .mix(SPLIT_LIVER.out.liver.combine(hep).map { s, m, v, r -> tuple(v, r, s, m) })
    BAYESPRISM_V3B(runs)
}
