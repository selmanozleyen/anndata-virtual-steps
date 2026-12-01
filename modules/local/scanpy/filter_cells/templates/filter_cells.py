#!/usr/bin/env python3
import glob
import json
import os
import scanpy as sc
from anndata.acc import A
from anndata_fields import put, step


def filter_cells(adata, out, **kw):
    """Per-cell numbers to `out`, nothing dropped here; returns the obs names kept (ANNDATA_SELECT drops the rest)."""
    mask, counts = sc.pp.filter_cells(adata, out=True, **kw)
    put(adata, A.to_json(out), counts)
    return list(adata.obs_names[mask])


kept = step(json.loads(${anndata.decl_json}), "${base}", sorted(glob.glob("outputs/*")), "outputs/${task.ext.prefix}.zarr", filter_cells)
with open("${task.ext.prefix}.obs_names.txt", "w") as f:
    f.writelines(n + os.linesep for n in kept)
with open("version.txt", "w") as f:
    print(sc.__version__, file=f)
