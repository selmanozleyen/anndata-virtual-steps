# Usage

## Installation

You need:

- Nextflow ≥ 26.10 (Java 17 or later). Its modules use typed processes and records.
- [uv](https://docs.astral.sh/uv/) for the Python environment.
- Two patched libraries, checked out next to this repository until the fixes are released (see
  [development.md](development.md#upstream-fixes)):
  - `../VirtualiZarr`: VirtualiZarr on branch `anndata`
  - `../anndata-rectilinear`: anndata on branch `rectilinear-lazy-read`

```bash
uv sync    # scanpy, squidpy, anndata, VirtualiZarr, annbatch and this pipeline's helper package (src/anndata_fields)
```

The pipeline runs its modules in that environment (`.venv`). Each module also ships an `environment.yml`, which will be usable
with `-profile conda` once the patched libraries are released.

## Samplesheet

A CSV file with one row per sample:

```csv
sample,anndata
sampleA,/data/sampleA.zarr
sampleB,/data/sampleB.zarr
```

| column | |
|---|---|
| `sample` | Sample name. Used in task names and output file names. |
| `anndata` | Path to a zarr (v3) AnnData store. |

All samples must have the same genes (`var_names`) in the same order, and different cell names (`obs_names`). The pipeline checks the
number of genes and the shapes of the matrices it concatenates before concatenating anything; different gene names with the same
count are caught when the concatenation runs.

## Running

```bash
nextflow run . --input samplesheet.csv --outdir results
```

Add `-resume` to rerun only what changed. `nextflow run . --help` lists the parameters:

| parameter | default | |
|---|---|---|
| `--input` | | Samplesheet (required) |
| `--outdir` | | Where results are published (required) |
| `--publish_dir_mode` | `copy` | How results are published: `copy`, `symlink`, `link`, … |
| `--min_genes` | 45 | `SCANPY_FILTER_CELLS`: minimum genes per cell |
| `--n_comps` | 30 | `SCANPY_PCA`: number of principal components |
| `--spatial_radius` | 50.0 | `SQUIDPY_SPATIAL_NEIGHBORS_RADIUS`: neighbour radius, in the units of `obsm["spatial"]` |

Each sample needs `layers["log1p"]` (PCA runs on it) and `obsm["spatial"]` plus `obs["sample"]` (the spatial graph is built per
sample). If one is missing, the step that reads it fails before anything is submitted and names the missing field.

## Changing a step

Every step's settings are written out in [`workflows/anndata_steps.nf`](../workflows/anndata_steps.nf), next to the call:

```nextflow
pca = SCANPY_PCA(concat.map { s -> s + record(n_comps: params.n_comps, use: ['layers', 'log1p'], mask: null, out: ['obsm', 'pca']) })
```

`use` and `out` are AnnData fields, written as `[slot, key]` lists: `[obsm, pca]` is `adata.obsm["pca"]`, `[layers, null]` is
`adata.X`. `null` means "none" (here: no gene mask). Output names follow scanpy's v2 names (`[obsm, pca]`, `[obsp, neighbors]`,
`[obsm, umap]`).

Output file names inside `work/` can be changed per step with `ext.prefix` in a config file, as in any nf-core pipeline:

```groovy
process {
    withName: 'SCANPY_PCA' { ext.prefix = { "${id}_pca_v2" } }
}
```

## Test data and the demo

```bash
uv run python dev/make_data.py 1300 500 data/sampleA.zarr A    # N_OBS N_VARS OUT [SAMPLE]
uv run python dev/make_data.py 900 500 data/sampleB.zarr B
nextflow run . -profile test
dev/demo.sh                                                     # tests + every run in this README -> dev/demo.log
```

`dev/make_data.py` writes a synthetic AnnData with sparse counts, `layers["log1p"]`, cell types, batches and spatial coordinates.
