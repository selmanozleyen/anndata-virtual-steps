# Usage

## Installation

You need:

- Nextflow ≥ 26.10 (Java 17 or later). The modules use typed processes and records.
- [uv](https://docs.astral.sh/uv/) for the Python environment (it installs Python ≥ 3.13 if needed).
- Two patched libraries, checked out next to this repository until the fixes are released (see
  [development.md](development.md#upstream-fixes)). Their branches aren't published yet, so for now this only installs where they
  exist:
  - `../VirtualiZarr`: VirtualiZarr on branch `anndata`
  - `../anndata-rectilinear`: anndata on branch `rectilinear-lazy-read`

```bash
git clone https://github.com/selmanozleyen/anndata-virtual-steps && cd anndata-virtual-steps
uv sync    # scanpy, squidpy, anndata, VirtualiZarr, annbatch and the anndata-fields command (src/anndata_fields)
```

The example pipeline runs its modules in that environment (`.venv`). Each module also has an `environment.yml`, which will work
with conda once the patched libraries and `anndata-fields` are released.

## The example's input

[`examples/spatial`](../examples/spatial/main.nf) takes a CSV file with one row per AnnData file:

```csv
id,anndata
a,data/a.zarr
b,data/b.zarr
```

| column | |
|---|---|
| `id` | A short, unique name for the file, without spaces. It becomes the file's value in `obs["input_id"]` and the prefix of its intermediate files. |
| `anndata` | Path to a zarr (v3) AnnData. Relative paths are resolved from where you run `nextflow`. |

### Input requirements

Each file needs:

| field | used by |
|---|---|
| counts, in `X` (dense or CSR sparse) | `SCANPY_FILTERCELLS` (its `use` can point at another layer) |
| `layers["log1p"]`: log-normalised counts | `SCANPY_PCA` |
| `obsm["spatial"]`: cell coordinates | `SQUIDPY_SPATIALNEIGHBORSRADIUS` (the graph connects only cells from the same file) |

And none of the fields the steps write: `obs["n_genes"]`, `obsm["pca"]`, `obsm["umap"]`, … (a step won't overwrite a field; it
stops before it is submitted).

So the files can be concatenated:

- the same genes (`var_names`) in the same order;
- different cell names (`obs_names`). 10x barcodes often repeat across files: prefix them, e.g. `adata.obs_names = "a_" + adata.obs_names`;
- each field stored the same way in every file: `X` and layers all dense or all CSR, an `obs` column categorical in all or none, the
  same `obs.index.name`;
- `obsm` entries are dense arrays, and ordered categorical `obs` columns have the same categories in every file;
- no `obs["input_id"]` column: concatenation adds it.

Concatenation checks these when its task starts (after filtering) and says which one failed.

To convert an `.h5ad` file (or an older zarr):

```python
import anndata as ad
ad.settings.zarr_write_format = 3
ad.read_h5ad("a.h5ad").write_zarr("a.zarr")
```

## Running the example

From the repository's root:

```bash
nextflow run examples/spatial --input inputs.csv --outdir results
```

Add `-resume` to rerun only what changed. Parameters ([`examples/spatial/nextflow.config`](../examples/spatial/nextflow.config)):

| parameter | default | |
|---|---|---|
| `--input` | | The input CSV (required; `-profile test` uses `examples/spatial/inputs.csv`) |
| `--outdir` | `results` | Where the result is published |
| `--min_genes` | 45 | `SCANPY_FILTER`: minimum genes per cell |
| `--n_comps` | 30 | `SCANPY_PCA`: number of principal components |
| `--spatial_radius` | 50.0 | `SQUIDPY_SPATIALNEIGHBORSRADIUS`: neighbour radius, in the units of `obsm["spatial"]` |

The defaults fit the synthetic test data. Set `--min_genes` and `--spatial_radius` for your data. There is no normalisation, gene
selection or clustering: PCA runs on all genes of the `layers["log1p"]` you provide.

Every other setting is written out in [`examples/spatial/main.nf`](../examples/spatial/main.nf), next to the call:

```nextflow
pca = SCANPY_PCA(concat.map { v -> v + record(n_comps: params.n_comps, use: ['layers', 'log1p'], mask: null, out: ['obsm', 'pca']) })
```

`null` means "none" (here: no gene mask). Result names follow scanpy's newer names, which differ from scanpy 1.x defaults:
`obsm["pca"]` (not `X_pca`), `obsp["neighbors"]` and `obsp["neighbors_distances"]` (not `connectivities` and `distances`),
`obsm["umap"]`.

To rename the published file, set `ext.prefix` in a config file and pass it with `-c`:

```groovy
process {
    withName: 'ANNDATA_MATERIALIZE' { ext.prefix = 'my_atlas' }    // -> <outdir>/my_atlas.zarr
}
```

## Without Nextflow

The `anndata-fields` command runs the same operations on files directly:

```bash
uv run anndata-fields sort sorted.zarr my_data.zarr --by cell_type --by batch
uv run anndata-fields select kept.zarr cells.txt my_data.zarr          # cells.txt: one cell name per line
uv run anndata-fields concat joined.json --input a a.zarr --input b b.zarr
uv run anndata-fields materialize joined.zarr joined.json             # a plain zarr AnnData from a reference file
```

`select` and `sort` write annbatch's sharded layout (chunks along cells), ready for `concat`. Released anndata versions read their
sparse matrices with mismatched index dtypes, which our anndata branch fixes ([development.md](development.md#upstream-fixes));
`materialize` writes plain anndata.

## Running on a cluster

Pass your executor and resources in a config file, as with any Nextflow pipeline:

```groovy
process {
    executor = 'slurm'
    memory   = '32 GB'
}
```

The environment in `.venv` and the `work/` directory must be on a filesystem the cluster nodes can read (reference files point at
absolute paths in `work/`). Each step loads the fields it reads into memory; `ANNDATA_SELECT`, `ANNDATA_SORT` and
`ANNDATA_MATERIALIZE` load a whole file, so give those the most memory (`withName: 'ANNDATA_MATERIALIZE' { memory = '64 GB' }`).

## Test data

`examples/make_data.py N_OBS N_VARS OUT.zarr ID` writes a synthetic AnnData with sparse counts, `layers["log1p"]`, cell types,
batches and spatial coordinates. The cell names are prefixed with `ID`, so files made with different IDs can be concatenated.
