# Usage

## Installation

You need:

- Nextflow ≥ 26.10 (Java 17 or later). The modules use typed processes and records.
- [uv](https://docs.astral.sh/uv/) for the Python environment (it installs Python ≥ 3.13 if needed).
- Two patched libraries, checked out next to this repository until the fixes are released (see
  [development.md](development.md#upstream-fixes)):
  - `../VirtualiZarr`: VirtualiZarr on branch `anndata`
  - `../anndata-rectilinear`: anndata on branch `rectilinear-lazy-read`

```bash
git clone https://github.com/selmanozleyen/anndata-virtual-steps && cd anndata-virtual-steps
uv sync    # scanpy, squidpy, anndata, VirtualiZarr, annbatch and this pipeline's helper package (src/anndata_fields)
```

Run the pipeline from the repository's root: it uses the environment in `.venv`. Each module also has an `environment.yml`, which
will work with a conda profile once the patched libraries are released.

## Input files

A CSV file with one row per AnnData file:

```csv
id,anndata
a,/data/a.zarr
b,/data/b.zarr
```

| column | |
|---|---|
| `id` | A short name for the file, without spaces. It appears in task names and in intermediate file names. |
| `anndata` | Path to a zarr (v3) AnnData. |

### Input requirements

Each file needs:

| field | used by |
|---|---|
| counts, in `X` (dense or CSR sparse) | `SCANPY_FILTERCELLS`; set its `use` to filter on another layer (see [Changing a step](#changing-a-step)) |
| `layers["log1p"]`: log-normalised counts | `SCANPY_PCA` |
| `obsm["spatial"]`: cell coordinates | `SQUIDPY_SPATIALNEIGHBORSRADIUS` (the graph is built per input file) |

And, so the files can be concatenated:

- the same genes (`var_names`) in the same order;
- different cell names (`obs_names`). 10x barcodes often repeat across files: prefix them, e.g. `adata.obs_names = "a_" + adata.obs_names`;
- each field stored the same way in every file: `X` and layers all dense or all CSR, an `obs` column categorical in all or none, the
  same `obs.index.name`;
- `obsm` entries are dense arrays, and ordered categorical `obs` columns have the same categories in every file;
- no `obs["input_id"]` column: concatenation adds it.
- chunked along cells only. The example pipeline concatenates `ANNDATA_SELECT`'s copies, which are; to concatenate files directly,
  write them with annbatch's `write_sharded` (or pass them through `ANNDATA_SELECT`/`ANNDATA_SORT` first).

Concatenation checks these when it starts and says which one failed.

If a field a step reads is missing, the run stops when that step is about to start, with the missing field named. Steps before it
may already have run.

To convert an `.h5ad` file (or an older zarr):

```python
import anndata as ad
ad.settings.zarr_write_format = 3
ad.read_h5ad("a.h5ad").write_zarr("a.zarr")
```

## Running

```bash
nextflow run . --input inputs.csv --outdir results
```

Add `-resume` to rerun only what changed. `nextflow run . --help` lists the parameters:

| parameter | default | |
|---|---|---|
| `--input` | | The input CSV (required) |
| `--outdir` | | Where results are published (required) |
| `--publish_dir_mode` | `copy` | How results are published: `copy`, `symlink`, `link`, … (with `symlink`, the result points into `work/`) |
| `--min_genes` | 45 | `SCANPY_FILTERCELLS`: minimum genes per cell |
| `--n_comps` | 30 | `SCANPY_PCA`: number of principal components |
| `--spatial_radius` | 50.0 | `SQUIDPY_SPATIALNEIGHBORSRADIUS`: neighbour radius, in the units of `obsm["spatial"]` |

The defaults fit the synthetic test data. Set `--min_genes` and `--spatial_radius` for your data.

## Changing a step

Every step's settings are written out in [`workflows/anndata_steps.nf`](../workflows/anndata_steps.nf), next to the call:

```nextflow
pca = SCANPY_PCA(concat.map { s -> s + record(n_comps: params.n_comps, use: ['layers', 'log1p'], mask: null, out: ['obsm', 'pca']) })
```

`use` and `out` name AnnData fields as `[slot, key]`: `[obsm, pca]` is `adata.obsm["pca"]`, `[layers, null]` is `adata.X`. `null`
means "none" (here: no gene mask). Result names follow scanpy's newer names, which differ from scanpy 1.x defaults: `obsm["pca"]`
(not `X_pca`), `obsp["neighbors"]` and `obsp["neighbors_distances"]` (not `connectivities` and `distances`), `obsm["umap"]`.

To rename the published file, set `ext.prefix` in a config file and pass it with `-c`:

```groovy
process {
    withName: 'ANNDATA_MATERIALIZE' { ext.prefix = 'my_atlas' }    // -> <outdir>/my_atlas.zarr
}
```

## Running on a cluster

Pass your executor and resources in a config file, as with any Nextflow pipeline:

```groovy
process {
    executor = 'slurm'
    memory   = '32 GB'
}
```

The environment in `.venv` must be on a filesystem the cluster nodes can read. Each step loads the fields it reads into memory;
`ANNDATA_SELECT` and `ANNDATA_MATERIALIZE` load a whole file, so give those the most memory (`withName: 'ANNDATA_MATERIALIZE' { memory = '64 GB' }`).

## Test data

`dev/make_data.py N_OBS N_VARS OUT.zarr ID` writes a synthetic AnnData with sparse counts, `layers["log1p"]`, cell types, batches
and spatial coordinates. The cell names are prefixed with `ID`, so files made with different IDs can be concatenated.
