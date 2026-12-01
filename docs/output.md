# Output

## Published: `<outdir>/concat.zarr`

One AnnData holding the concatenated samples and everything the pipeline computed. It is an ordinary zarr (v3) AnnData, written with
annbatch's sharded layout (chunks along cells), and doesn't depend on `work/`:

```python
import anndata as ad
adata = ad.read_zarr("results/concat.zarr")
```

| field | from |
|---|---|
| `X`, `layers["log1p"]`, `obs`, `var`, `obsm["spatial"]` | the input samples, filtered and concatenated |
| `obs["n_genes"]` | `SCANPY_FILTER_CELLS` |
| `obsm["pca"]`, `varm["pca"]`, `uns["pca"]` | `SCANPY_PCA` |
| `obsp["neighbors"]`, `obsp["neighbors_distances"]`, `uns["neighbors"]` | `SCANPY_NEIGHBORS` |
| `obsp["spatial_connectivities"]`, `obsp["spatial_distances"]`, `uns["spatial_neighbors"]` | `SQUIDPY_SPATIAL_NEIGHBORS_RADIUS` |
| `obsm["umap"]`, `uns["umap"]` | `SCANPY_UMAP` |

## In `work/`

Everything before the last step stays in `work/` and is small:

| file | written by | what it is |
|---|---|---|
| `<sample>_filter_cells.zarr`, `<sample>_filter_cells.obs_names.txt` | `SCANPY_FILTER_CELLS` | an output store with `obs["n_genes"]`, and the names of the cells to keep |
| `<sample>_selected.zarr` | `ANNDATA_SELECT` | the sample with only the kept cells: a new base |
| `concat.json` | `ANNDATA_VIRTUALCONCAT` | the samples concatenated as kerchunk references into the `_selected.zarr` stores |
| `concat_pca.zarr`, `concat_neighbors.zarr`, `concat_spatial_neighbors.zarr` | the steps | output stores: obs/var names plus only that step's fields |
| `concat_composed.json` | `ANNDATA_VIRTUALCOMPOSE` | the base and all output stores as one AnnData, as references |
| `concat_umap.zarr` | `SCANPY_UMAP` | an output store, written on top of the composed references |

An output store opens on its own (`ad.read_zarr("concat_pca.zarr")` gives an AnnData with the cell and gene names and the PCA
fields). Its root attribute `anndata_output` records which fields it holds, the base it was written for (a hash of the cell and gene
names) and the step's parameters. The reference files (`.json`) point into other files in `work/`, so they are valid only while those
exist.

Each module also sends its tool version to the `versions` topic; the pipeline doesn't publish a versions report yet.
