# BayesPrism bulk RNA deconvolution

Nextflow workflow that runs [BayesPrism](https://github.com/Danko-Lab/BayesPrism) 2.2.3
(commit `19052052`) once per bulk RNA source against a single-cell reference.
The container is the Bioconductor 3.21 image (R 4.5); BayesPrism and its
dependencies are installed into a task-local library at the start of each task
(see `install.log`).

| Parameter | Input |
| --- | --- |
| `mixtures` | Glob of RDS files, each a samples x genes raw count matrix (`mixture_<source>.rds`). |
| `reference` | RDS list with `sc.dat` (cells x genes raw counts), `cell.type.labels`, `cell.state.labels` and `key` (`"Malignant"`). |
| `outdir` | Output directory or S3 prefix. |

Each source is run with `input.type = "count.matrix"`, `key = "Malignant"`,
`outlier.cut = 0.01`, `outlier.fraction = 0.1`. Outputs per source: initial
cell-state and cell-type fractions, final (updated) cell-type fractions,
posterior CVs, the full BayesPrism object and a run receipt.
Sources are deconvolved separately so the malignant reference is never updated
across quantification pipelines.

## Reference v3 (branch `reference-v3`)

`atlas_v3.nf` fetches the Loveless et al. 2024 PDAC scRNA-seq atlas (Clin Cancer Res, doi:10.1158/1078-0432.CCR-24-2183;
Zenodo 14199536, CC-BY-4.0), checks its md5, and writes the object structure, cell metadata and each raw-count layer
(`atlas_inspect/`, `atlas_counts/`) to `--outdir`. The cell-type mapping for the BayesPrism reference is built from these.

    nextflow run atlas_v3.nf --outdir s3://.../bayesprism/<date>-v3 [--atlas s3://.../scAtlas.rds.gz]

`reference_v3.nf` builds `bayesprism_reference_v3.rds` from those outputs (`bin/build_reference_v3.R`) and, unless
`--run_bayesprism false`, deconvolves `--mixtures` with it (results under `<outdir>/results/<source>`):

* GSE202051 (single-nucleus) is excluded; the remaining 11 studies are single-cell.
* Malignant cells: ductal cells of tumour samples with an expression-inferred CNV signal above the 99th percentile
  of normal ductal cells (adjacent-normal/donor samples; within-sample immune/stromal reference; epithelial
  baseline removed leave-one-sample-out) and correlated with their sample's CNV consensus. Per-sample states,
  at most 12 samples per study and 200 cells per sample. Uncalled tumour-sample ductal cells are not used.
* Hepatocyte-like atlas cells (hepatocyte-gene score above the 99.9th percentile outside liver samples) are removed;
  a Hepatocyte type comes from 10x single-cell normal hepatocytes in Guilliams et al. 2022 and Tabula Sapiens liver
  (CELLxGENE raw counts, genes mapped by Ensembl ID to GENCODE v32 names).
* QC tables (`reference/qc/`): CNV calls and null, per-sample calls, hepatocyte filtering, cell counts, marker means.

## Reference v3b (`reference_v3b.nf`)

Variants of reference v3 built by `bin/build_reference_v3b.R` (raw counts of the v3 cells): `A` drops Hepatocyte,
`C` also drops cycling T_NK/Myeloid, `D` swaps the Loveless T_NK cells for the v2 reference T/NK cells, `E` sets
28 acinar/islet genes to 0 in immune and stromal cells (the Loveless T_NK pseudo-bulk has ~1% of its counts on
PRSS1). `*_nohep` variants are run on every mixture except the liver biopsies of `--liver_source`, which are split
out with `--liver_samples` and run against the `*_hep` variants. `--variants` restricts the build to a subset.

```
nextflow run reference_v3b.nf --reference <bayesprism_reference_v3.rds> --reference_v2 <bayesprism_reference_v2.rds> \
  --mixtures 'mixture_*.rds' --liver_samples liver_samples.txt --outdir <out>
```
