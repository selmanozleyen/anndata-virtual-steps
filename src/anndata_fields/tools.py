"""Adapters for tools whose API doesn't fit `tool(adata, **params)` writing the declared fields."""
import anndata as ad
import scanpy as sc
from anndata.acc import A

from anndata_fields import get, put


def filter_cells(adata, use, out, **kw):
    """sc.pp.filter_cells on the field `use` (any obs x var matrix, e.g. a counts layer), as a step: per-cell numbers
    to `out`, nothing dropped; returns the obs names to keep."""
    mask, counts = sc.pp.filter_cells(ad.AnnData(X=get(adata, A.to_json(use))), out=True, **kw)
    put(adata, A.to_json(out), counts)
    return list(adata.obs_names[mask])
