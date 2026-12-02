# anndata-virtual-steps

Warning: Vibecoded slop, this exists only to ilustrate the vision

A Nextflow pipeline for single-cell and spatial AnnData files in which each step saves only what it computed.

Steps never rewrite the input file: PCA, for example, saves just the PCA result. Files are concatenated, and results put back together,
with small JSON files that point into the existing data ([VirtualiZarr](https://github.com/zarr-developers/VirtualiZarr)
references) instead of copies. Before a step is submitted, the pipeline checks that the data it needs exists, so a wrongly ordered
pipeline (UMAP before neighbors, say) stops with a clear message. At the end you get one ordinary AnnData file.

## Steps

The steps run in this order; each one uses the output of the one before.

1. Read which fields each input file has, from its metadata (no job).
2. `SCANPY_FILTER_CELLS`, per input file: count the genes of each cell and list the cells to keep.
3. `ANNDATA_SELECT`, per input file: write a filtered copy with only those cells.
4. `ANNDATA_VIRTUALCONCAT`: all filtered files as one AnnData, by reference.
5. `SCANPY_PCA`
6. `SCANPY_NEIGHBORS`
7. `SQUIDPY_SPATIAL_NEIGHBORS_RADIUS`
8. `ANNDATA_VIRTUALCOMPOSE`: the concatenation and the results of steps 5–7 as one AnnData, by reference.
9. `SCANPY_UMAP`
10. `ANNDATA_MATERIALIZE`: write everything as one self-contained AnnData to `--outdir`.

Data is copied twice: by step 3 (the filtered files) and by step 10 (the result). Every other step writes only the fields it computes.

## Quick start

You need Nextflow ≥ 26.10, [uv](https://docs.astral.sh/uv/), and two patched libraries checked out next to this repository (see
[Installation](docs/usage.md#installation)). Run everything from the repository's root.

```bash
git clone https://github.com/selmanozleyen/anndata-virtual-steps && cd anndata-virtual-steps
uv sync                                                    # the Python environment
uv run python dev/make_data.py 1300 500 data/a.zarr a      # two small synthetic input files
uv run python dev/make_data.py 900 500 data/b.zarr b
nextflow run . -profile test                               # = --input assets/inputs.csv --outdir results
```

## Input

A CSV file with one row per AnnData file:

```csv
id,anndata
a,/data/a.zarr
b,/data/b.zarr
```

`id` is a short name for the file. Each file is a zarr (v3) AnnData with the same genes in the same order, and needs counts in `X`,
`layers["log1p"]`, `obsm["spatial"]` and `obs["library"]`. [docs/usage.md](docs/usage.md) has the full list, how to convert `.h5ad`
files, and all parameters (`nextflow run . --help`).

```bash
nextflow run . --input inputs.csv --outdir results
```

## Output

`results/concat.zarr`: one AnnData with the filtered, concatenated input files and everything the pipeline computed (PCA, neighbor
graph, spatial graph, UMAP). It opens with `anndata.read_zarr`. Details: [docs/output.md](docs/output.md).

## Errors are caught before a step is submitted

```
$ nextflow run . --entry MISWIRED -profile test        # UMAP with no PCA or neighbors before it
scanpy_umap on 'a' reads [[obsp, neighbors], [obsm, pca]], which no upstream step provides.

$ nextflow run . --input dev/inputs_misaligned.csv --outdir results_bad    # 500 genes vs 400
concat: inputs differ in n_vars [a: 500, c: 400]; only aligned var can be concatenated
```

The failing step is never submitted; steps before it may already have run. (`[obsp, neighbors]` is how the pipeline names
`adata.obsp["neighbors"]`.)

## Documentation

- [Usage](docs/usage.md): installation, input files, parameters, running
- [Output](docs/output.md): what is published
- [Development](docs/development.md): how it works, how modules declare the fields they read and write, adding a module, tests

## Roadmap

- [ ] Move the field checks in [`lib/AnnDataFields.groovy`](lib/AnnDataFields.groovy) into the nf-anndata plugin
      ([nictru/nf-anndata](https://github.com/nictru/nf-anndata); proposed in
      [selmanozleyen/nf-anndata#1](https://github.com/selmanozleyen/nf-anndata/pull/1)) and depend on its release instead.
- [ ] Publish the Python helper (`src/anndata_fields`) so each module's `environment.yml` can install it; then add conda and container
      profiles.
- [ ] Upstream the library fixes this pipeline relies on (VirtualiZarr, anndata; see
      [docs/development.md](docs/development.md#upstream-fixes)), so installation needs no local checkouts.
- [ ] Move the modules to nf-core/modules once nf-core's static-types module spec is final.

## Credits

Written by Selman Özleyen. Built with [scanpy](https://scanpy.readthedocs.io), [squidpy](https://squidpy.readthedocs.io),
[anndata](https://anndata.readthedocs.io), [annbatch](https://github.com/scverse/annbatch),
[VirtualiZarr](https://github.com/zarr-developers/VirtualiZarr), [Nextflow](https://www.nextflow.io) and
[nf-schema](https://github.com/nextflow-io/nf-schema). Modules follow [nf-core](https://nf-co.re)'s draft specification for static
types and records ([nf-core/website#4527](https://github.com/nf-core/website/pull/4527)).
