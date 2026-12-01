# anndata-virtual-steps

Warning: Vibecoded slop, this exists only to ilustrate the vision

A Nextflow pipeline for single-cell and spatial data that **never copies your AnnData between steps**.

Each step reads only the fields it needs and writes only the fields it creates. Samples are concatenated and results combined
with [VirtualiZarr](https://github.com/zarr-developers/VirtualiZarr) references instead of copies. Wiring mistakes, like running UMAP
before neighbors, are caught **before any job is submitted**. At the end you get one ordinary AnnData.

## What it does

```
samples (zarr AnnData)
  │  check what each sample holds            (metadata only, no job)
  ├─ SCANPY_FILTER_CELLS                     per sample: count genes per cell, list the cells to keep
  ├─ ANNDATA_SELECT                          per sample: keep those cells (a new base)
  ├─ ANNDATA_VIRTUALCONCAT                   all samples, concatenated by reference
  ├─ SCANPY_PCA → SCANPY_NEIGHBORS → SQUIDPY_SPATIAL_NEIGHBORS_RADIUS
  ├─ ANNDATA_VIRTUALCOMPOSE                  base + all results as one AnnData, by reference
  ├─ SCANPY_UMAP
  └─ ANNDATA_MATERIALIZE                     one self-contained AnnData → --outdir
```

Three ideas make this work:

- **Declared fields.** Every module states which AnnData fields it reads and writes, for example PCA reads `[layers, log1p]` and
  writes `[obsm, pca]`, `[varm, pca]`, `[uns, pca]`. The pipeline tracks which fields exist after each step, so a step whose
  inputs don't exist yet fails when its task is created, before anything runs.
- **Output stores.** A step writes a small zarr AnnData with only the obs/var names and the fields it wrote. The input
  (the *base*) is never rewritten; later steps read base + output stores together.
- **References instead of copies.** Concatenation and composition write [kerchunk](https://fsspec.github.io/kerchunk/) reference files that point into the
  existing stores. Only the last step makes a full copy.

Filtering is two steps: an ordinary step lists the cells to keep, then `ANNDATA_SELECT` writes the new base. Selecting is the
only thing that changes the cells or genes.

## Quick start

You need Nextflow ≥ 26.10, [uv](https://docs.astral.sh/uv/), and the two patched libraries checked out next to this repository
(see [Installation](docs/usage.md#installation)).

```bash
uv sync                                    # Python environment, including this pipeline's helper (src/anndata_fields)
uv run python dev/make_data.py 1300 500 data/sampleA.zarr A   # two small synthetic samples
uv run python dev/make_data.py 900 500 data/sampleB.zarr B
nextflow run . -profile test               # = --input assets/samplesheet.csv --outdir results
```

With your own data:

```bash
nextflow run . --input samplesheet.csv --outdir results
```

```csv
sample,anndata
sampleA,/data/sampleA.zarr
sampleB,/data/sampleB.zarr
```

Inputs are zarr (v3) AnnData stores with the same genes (`var_names`) in the same order. See [docs/usage.md](docs/usage.md) for all
parameters, and `nextflow run . --help`.

## Output

`results/<id>.zarr`: one AnnData with everything the pipeline computed (PCA, neighbor graphs, spatial graph, UMAP) next to the
original data. It opens with `anndata.read_zarr` and doesn't depend on `work/`. Details: [docs/output.md](docs/output.md).

## Examples of early errors

```
$ nextflow run . --entry MISWIRED -profile test        # UMAP with no PCA/neighbors before it
scanpy_umap on 'sampleA' reads [[obsp, neighbors], [obsm, pca]], which no upstream step provides.

$ nextflow run . --input dev/samplesheet_misaligned.csv --outdir results_bad
concat: samples differ in n_vars [sampleA: 500, sampleC: 400]; only aligned var can be concatenated
```

Both stop before submitting the failing step.

## Documentation

- [Usage](docs/usage.md): installation, samplesheet, parameters, running
- [Output](docs/output.md): what is published and what stays in `work/`
- [Development](docs/development.md): how modules declare fields, the module and channel conventions, tests, repository layout

## Roadmap

- [ ] Move the field checks in [`lib/AnnDataFields.groovy`](lib/AnnDataFields.groovy) into the
      [nf-anndata](https://github.com/nictru/nf-anndata) plugin
      ([selmanozleyen/nf-anndata#1](https://github.com/selmanozleyen/nf-anndata/pull/1)) and depend on its release instead.
- [ ] Publish the Python helper (`src/anndata_fields`) so each module's `environment.yml` can install it; then add conda/container profiles.
- [ ] Upstream the library fixes this pipeline relies on: VirtualiZarr (branch `anndata`), anndata's lazy reader with
      rectilinear chunks, `uns` support in `anndata.acc` (see [docs/development.md](docs/development.md#upstream-fixes)).
- [ ] Move the modules to nf-core/modules once nf-core's static-types module spec is final.

## Credits

Written by Selman Özleyen. Built with [scanpy](https://scanpy.readthedocs.io), [squidpy](https://squidpy.readthedocs.io),
[anndata](https://anndata.readthedocs.io), [annbatch](https://github.com/scverse/annbatch),
[VirtualiZarr](https://github.com/zarr-developers/VirtualiZarr), [Nextflow](https://www.nextflow.io) and
[nf-schema](https://github.com/nextflow-io/nf-schema). The module layout follows [nf-core](https://nf-co.re)'s draft
specification for static types and records ([nf-core/website#4527](https://github.com/nf-core/website/pull/4527)).
