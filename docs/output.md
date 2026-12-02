# Output

## `<outdir>/concat.zarr`

One AnnData holding the filtered, concatenated input files and everything the pipeline computed. It is an ordinary zarr (v3) AnnData,
written with annbatch's sharded layout (chunks along cells):

```python
import anndata as ad
adata = ad.read_zarr("results/concat.zarr")
```

| field | from |
|---|---|
| `X`, every `layers` and `obsm` entry and `obs` column present in all input files | the input files, filtered and concatenated |
| `var` | the first input file |
| `obs["n_genes"]` | `SCANPY_FILTER_CELLS` |
| `obsm["pca"]`, `varm["pca"]`, `uns["pca"]` | `SCANPY_PCA` |
| `obsp["neighbors"]`, `obsp["neighbors_distances"]`, `uns["neighbors"]` | `SCANPY_NEIGHBORS` |
| `obsp["spatial_connectivities"]`, `obsp["spatial_distances"]`, `uns["spatial_neighbors"]` | `SQUIDPY_SPATIAL_NEIGHBORS_RADIUS` |
| `obsm["umap"]`, `uns["umap"]` | `SCANPY_UMAP` |

Not kept from the inputs: `uns`, `obsp`, `varm`, `varp`, and any `obs` column, `layers` or `obsm` entry missing from one of the files.
Cells are ordered by input file, with the files sorted by `id`.

With the default `--publish_dir_mode copy`, the result doesn't depend on `work/`. Intermediate files stay in `work/`
([development.md](development.md#intermediate-files) lists them). Tool versions aren't collected into a report yet.
