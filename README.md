# anndata-virtual-steps

⚠️Warning: Vibecoded slop, this exists only to ilustrate the vision

Nextflow modules and subworkflows for single-cell and spatial AnnData, in which each step saves only what it computed. Laid out
like [nf-core/modules](https://github.com/nf-core/modules): there is no pipeline here, only building blocks, plus an
[example pipeline](#example) that uses them.

- **Steps never rewrite their input.** PCA, for example, writes a small zarr store holding only `obsm["pca"]`, `varm["pca"]` and
  `uns["pca"]` (plus the cell and gene names); later steps read the original file and these stores together.
- **Files are joined by reference.** Concatenation and composition write JSON reference files ([kerchunk](https://fsspec.github.io/kerchunk/)
  format) that point into the existing zarr chunks instead of copying them.
- **Wrong order fails early.** Each module declares the fields it reads and writes. A step whose inputs don't exist yet (UMAP before
  neighbors, say) stops when its task is created, before it is submitted.

## Terms

| term | meaning |
|---|---|
| field | an AnnData slot and key, written as a list: `['obsm', 'pca']` is `adata.obsm["pca"]`, `['layers', null]` is `adata.X` |
| base | the AnnData file a step reads: a zarr directory, an `.h5ad`, or a reference `.json` |
| output store | the small zarr a step writes: the cell and gene names plus only the fields it computed |
| view | a base plus the output stores written for it, passed between modules as an `AnnDataView` record (`id, meta, base, outputs, fields`) |

## Modules

[`modules/anndata-virtual-steps/`](modules/anndata-virtual-steps). Any order works, as long as the fields a module reads exist and
the fields it writes don't.

**Analysis steps** write an output store with only the fields they compute. The names in parentheses are the module's parameters:
fields of its input record, set by the workflow that calls it.

| module | reads | writes |
|---|---|---|
| `SCANPY_FILTERCELLS` | counts (`use`, e.g. `['layers', null]`) | per-cell counts (`out`, e.g. `obs["n_genes"]`) and a list of the cells that pass |
| `SCANPY_PCA` | a matrix (`use`) and optionally a gene mask (`mask`) | `obsm[out]`, `varm[out]`, `uns[out]` |
| `SCANPY_NEIGHBORS` | a representation (`use`, e.g. `obsm["pca"]`) | the graph `obsp[out]`, `obsp[out + "_distances"]`, `uns[out]` |
| `SCANPY_UMAP` | a graph (`use`) and a representation (`rep`) | `obsm[out]`, `uns[out]` |
| `SQUIDPY_SPATIALNEIGHBORSRADIUS` | `obsm[spatial_key]`, optionally `obs[library_key]` | `obsp[key_added + "_connectivities"]`, `obsp[key_added + "_distances"]`, `uns[key_added + "_neighbors"]` |

**AnnData operations** change the cells, join files, or write a plain file:

| module | takes | gives |
|---|---|---|
| `ANNDATA_SELECT` | a view and a list of cell (or gene) names | a copy with exactly those, in that order (a subset or a permutation; repeats need `make_unique`) |
| `ANNDATA_SORT` | a view and `obs` columns | a copy with the cells sorted by those columns, so each group is stored together |
| `ANNDATA_VIRTUALCONCAT` | zarr bases (no output stores) with the same genes, chunked along cells | one reference file; `obs["input_id"]` says which file each cell is from |
| `ANNDATA_VIRTUALCOMPOSE` | a base and any output stores written for it (no overlapping fields) | one reference file, usable as a new base |
| `ANNDATA_MATERIALIZE` | a view | one plain zarr AnnData that doesn't depend on `work/` |

`ANNDATA_SELECT`, `ANNDATA_SORT` and `ANNDATA_MATERIALIZE` copy data. The copies `ANNDATA_SELECT` and `ANNDATA_SORT` write are
chunked along cells, ready for concatenation. Concatenation keeps `X`, layers, dense `obsm` and the `obs` columns present in every
file, and `var` from the first; it drops the inputs' `uns`, `obsp`, `varm` and `varp`.

## Subworkflows

[`subworkflows/anndata-virtual-steps/`](subworkflows/anndata-virtual-steps):

| subworkflow | does |
|---|---|
| `SCANPY_FILTER` | `SCANPY_FILTERCELLS` lists the cells that pass, `ANNDATA_SELECT` keeps them |
| `ANNDATA_CONCAT` | collects views, sorts them by `id`, and concatenates them with `ANNDATA_VIRTUALCONCAT` |
| `utils_anndata` | the `AnnDataView` record type, and `anndataView(id, path)`, which makes the view of a zarr AnnData file from its metadata |

## Using them in your pipeline

Copy into your pipeline:

- the modules and subworkflows you use;
- [`lib/AnnDataFields.groovy`](lib/AnnDataFields.groovy) into your pipeline's `lib/` (the field checks; modules call it);
- an environment with the `anndata-fields` command (this repository's Python package, `src/anndata_fields`), on `PATH` for the tasks.

Then build views and chain the modules, adding each step's parameters to the record it gets:

```nextflow
include { anndataView      } from './subworkflows/anndata-virtual-steps/utils_anndata/main'
include { SCANPY_PCA       } from './modules/anndata-virtual-steps/scanpy/pca/main'
include { SCANPY_NEIGHBORS } from './modules/anndata-virtual-steps/scanpy/neighbors/main'

workflow {
    main:
    views     = channel.fromList(file(params.input).splitCsv(header: true)).map { row -> anndataView(row.id, file(row.anndata)) }
    pca       = SCANPY_PCA(views.map { v -> v + record(n_comps: 30, use: ['layers', 'log1p'], mask: null, out: ['obsm', 'pca']) })
    neighbors = SCANPY_NEIGHBORS(pca.map { v -> v + record(n_neighbors: 15, use: ['obsm', 'pca'], out: ['obsp', 'neighbors']) })
}
```

Every parameter a module's declaration names must be passed, `null` included. To use a module twice, include it twice under
different names (`include { SCANPY_UMAP as UMAP_2D } …`) and give each call its own `out`. Modules need Nextflow ≥ 26.10 with
`nextflow.enable.types = true`. The reference files point at absolute paths in `work/`, so `work/` must be on a filesystem every
task can read.

Without Nextflow, the same operations run as a command: `anndata-fields sort out.zarr in.zarr --by cell_type`, and likewise
`step`, `select`, `compose`, `concat` and `materialize` (`anndata-fields --help`).

## Example

[`examples/spatial`](examples/spatial/main.nf) is a pipeline built from the modules:

1. For each input file, `SCANPY_FILTER` keeps the cells with at least `--min_genes` genes.
2. `ANNDATA_CONCAT` joins the filtered files.
3. `SCANPY_PCA`, `SCANPY_NEIGHBORS` and `SQUIDPY_SPATIALNEIGHBORSRADIUS` run on the joined AnnData. The spatial graph only connects
   cells from the same input file.
4. `ANNDATA_VIRTUALCOMPOSE` combines the joined AnnData with those three results, and `SCANPY_UMAP` runs on that.
5. `ANNDATA_MATERIALIZE` writes one AnnData to `--outdir` (`results/concat.zarr`).

You need Nextflow ≥ 26.10 and [uv](https://docs.astral.sh/uv/). The Python environment also needs two patched libraries
checked out next to this repository; their branches aren't published yet ([docs/usage.md](docs/usage.md#installation)). Run from
the repository's root:

```bash
uv sync                                                        # the Python environment
uv run python examples/make_data.py 1300 500 data/a.zarr a     # two small synthetic files
uv run python examples/make_data.py 900 500 data/b.zarr b
nextflow run examples/spatial -profile test                    # = --input examples/spatial/inputs.csv
```

The input is a CSV with one row per zarr AnnData file (`id,anndata`); each file needs counts in `X`, `layers["log1p"]` and
`obsm["spatial"]`, the same genes, and cell names that differ across files. Details: [docs/usage.md](docs/usage.md) and
[docs/output.md](docs/output.md).

Two runs show the errors:

```
$ nextflow run examples/spatial/miswired.nf -profile test     # UMAP with no PCA or neighbors before it
scanpy_umap on 'a' reads [[obsp, neighbors], [obsm, pca]], which no upstream step provides.
    available: [[layers, log1p], [layers, null], [obs, batch], [obs, cell_type], …]
```

This one is never submitted. Concatenation checks its inputs when its task starts, after the filtering has run:

```
$ uv run python examples/make_data.py 900 400 data/c.zarr c     # 400 genes instead of 500
$ nextflow run examples/spatial --input examples/spatial/inputs_misaligned.csv --outdir results_bad
ValueError: the inputs have different genes (var_names, or their order); only inputs with the same genes can be concatenated
```

## Documentation

- [Usage](docs/usage.md): installation, the example's input files and parameters, running on a cluster
- [Output](docs/output.md): what the example publishes
- [Development](docs/development.md): how the field checks work, the module and record contract, adding a module, tests

## Roadmap

- [ ] Move the field checks in [`lib/AnnDataFields.groovy`](lib/AnnDataFields.groovy) into the nf-anndata plugin
      ([nictru/nf-anndata](https://github.com/nictru/nf-anndata); proposed in
      [selmanozleyen/nf-anndata#1](https://github.com/selmanozleyen/nf-anndata/pull/1)), so pipelines no longer copy `lib/`.
- [ ] Publish the Python package (`src/anndata_fields`) so each module's `environment.yml` can install it; then add containers.
- [ ] Upstream the library fixes this relies on (VirtualiZarr, anndata; see [docs/development.md](docs/development.md#upstream-fixes)).
- [ ] nf-test tests for each module and subworkflow, as nf-core/modules has.
- [ ] Move the modules to nf-core/modules once nf-core's static-types module spec is final.

## Credits

Written by Selman Özleyen. Built with [scanpy](https://scanpy.readthedocs.io), [squidpy](https://squidpy.readthedocs.io),
[anndata](https://anndata.readthedocs.io), [annbatch](https://github.com/scverse/annbatch),
[VirtualiZarr](https://github.com/zarr-developers/VirtualiZarr) and [Nextflow](https://www.nextflow.io). Modules follow
[nf-core](https://nf-co.re)'s draft specification for static types and records ([nf-core/website#4527](https://github.com/nf-core/website/pull/4527)).
