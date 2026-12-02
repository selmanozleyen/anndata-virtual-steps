# anndata-virtual-steps

Warning: Vibecoded slop, this exists only to ilustrate the vision

A toolbox of Nextflow modules and workflows for single-cell and spatial AnnData, in which each step saves only what it computed.

Steps never rewrite their input: PCA, for example, saves just the PCA result, next to the data it read. Files are concatenated, and
results put together, with small JSON files that point into the existing data ([VirtualiZarr](https://github.com/zarr-developers/VirtualiZarr)
references) instead of copies. Before a step is submitted, its module checks that the fields it reads exist, so a wrongly ordered
pipeline (UMAP before neighbors, say) stops with a clear message.

## Modules

Every module takes an AnnData (a *base* file plus the *output stores* earlier steps wrote for it) and can be used in any order,
as long as the fields it reads exist.

**Analysis steps** read the fields they need and write an output store with only the fields they compute:

| module | reads | writes |
|---|---|---|
| `SCANPY_FILTERCELLS` | counts (`use`, e.g. `X`) | `obs["n_genes"]` (`out`), and a list of the cells that pass |
| `SCANPY_PCA` | a matrix (`use`, e.g. `layers["log1p"]`) | `obsm["pca"]`, `varm["pca"]`, `uns["pca"]` |
| `SCANPY_NEIGHBORS` | a representation (`use`, e.g. `obsm["pca"]`) | `obsp["neighbors"]`, `obsp["neighbors_distances"]`, `uns["neighbors"]` |
| `SCANPY_UMAP` | a graph and a representation | `obsm["umap"]`, `uns["umap"]` |
| `SQUIDPY_SPATIALNEIGHBORSRADIUS` | `obsm["spatial"]`, optionally a library column | `obsp["spatial_connectivities"]`, `obsp["spatial_distances"]`, `uns["spatial_neighbors"]` |

The names in parentheses are parameters: every step reads from and writes to the fields you give it.

**AnnData operations** change the cells, combine files, or write the result:

| module | takes | gives |
|---|---|---|
| `ANNDATA_SELECT` | an AnnData and a list of cell (or gene) names | a copy with exactly those, in that order: a subset, a permutation, or repeats |
| `ANNDATA_SORT` | an AnnData and `obs` columns | a copy with the cells sorted by those columns, so each group is stored together |
| `ANNDATA_VIRTUALCONCAT` | any zarr AnnData files with the same genes, chunked along cells | one AnnData, by reference; `obs["input_id"]` says which file each cell is from |
| `ANNDATA_VIRTUALCOMPOSE` | a base and any output stores written for it (same cells and genes, no overlapping fields) | one AnnData, by reference, usable as a new base |
| `ANNDATA_MATERIALIZE` | a base and its output stores | one self-contained AnnData file |

`ANNDATA_SELECT`, `ANNDATA_SORT` and `ANNDATA_MATERIALIZE` copy data; every other module writes only references or the fields it
computes. `ANNDATA_SELECT` and `ANNDATA_SORT` write their copies chunked along cells, ready for `ANNDATA_VIRTUALCONCAT`.

## Workflows

Run one with `--entry` on an input CSV of AnnData files (see [Input](#input)); each writes to `--outdir`:

| `--entry` | does | gives |
|---|---|---|
| `FILTER` | keeps the cells with at least `--min_genes` genes in each file | `<id>_selected.zarr` per file, with `obs["n_genes"]` |
| `SELECT` | keeps the cells listed in each file's `names` file, in that order | `<id>_selected.zarr` per file |
| `SORT` | orders each file's cells by the `obs` columns in `--sort_by` (e.g. `cell_type,batch`) | `<id>_sorted.zarr` per file |
| `CONCAT` | joins all files into one AnnData without copying | `concat.json`, a reference file into the input files |
| none | the example pipeline below | `concat.zarr` |

```bash
nextflow run . --entry SORT --input inputs.csv --sort_by cell_type,batch --outdir sorted
```

The workflows are in [`workflows/toolbox.nf`](workflows/toolbox.nf); each is a few lines around the modules above.

## The example pipeline

[`workflows/anndata_steps.nf`](workflows/anndata_steps.nf) chains the modules like this:

1. `FILTER` (each input file): `SCANPY_FILTERCELLS` lists the cells with enough genes, and `ANNDATA_SELECT` keeps those.
2. `CONCAT`: `ANNDATA_VIRTUALCONCAT` joins the filtered files.
3. `SCANPY_PCA`, `SCANPY_NEIGHBORS`, and `SQUIDPY_SPATIALNEIGHBORSRADIUS` (built per input file) run on the joined data.
4. `ANNDATA_VIRTUALCOMPOSE` combines the joined data with those three results, and `SCANPY_UMAP` runs on top.
5. `ANNDATA_MATERIALIZE` writes one AnnData to `--outdir`.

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

Every workflow takes a CSV file with one row per AnnData file:

```csv
id,anndata,names
a,data/a.zarr,data/a_cells.txt
b,data/b.zarr,data/b_cells.txt
```

`id` is a short, unique name for the file. `names` is optional: a text file with one cell name per line, used by `--entry SELECT`.
Relative paths are resolved from where you run `nextflow`. Each file is a zarr (v3) AnnData with the same genes in the same order, with counts (in `X` by
default), `layers["log1p"]` and `obsm["spatial"]`. [docs/usage.md](docs/usage.md) has the full list, how to convert `.h5ad` files,
and all parameters (`nextflow run . --help`).

```bash
nextflow run . --input inputs.csv --outdir results
```

## Output

`results/concat.zarr`: one AnnData with the filtered, concatenated input files and everything the pipeline computed (PCA, neighbor
graph, spatial graph, UMAP). It opens with `anndata.read_zarr`. Details: [docs/output.md](docs/output.md).

## Errors are caught early

A step whose input fields don't exist is never submitted (steps before it may already have run):

```
$ nextflow run . --entry MISWIRED -profile test        # UMAP with no PCA or neighbors before it
scanpy_umap on 'a' reads [[obsp, neighbors], [obsm, pca]], which no upstream step provides.
```

`[obsp, neighbors]` is how the pipeline names `adata.obsp["neighbors"]`. Concatenation checks its inputs before writing anything:

```
$ nextflow run . --input dev/inputs_misaligned.csv --outdir results_bad    # 500 genes vs 400
ValueError: the inputs have different genes (var_names, or their order); only inputs with the same genes can be concatenated
```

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
