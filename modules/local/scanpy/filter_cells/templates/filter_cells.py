#!/usr/bin/env python3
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


kept = step(json.loads(${fields.decl_json}), "${base}", "${outputs}".split(), "outputs/${prefix}.zarr", filter_cells)
with open("${prefix}.obs_names.txt", "w") as f:
    f.writelines(n + os.linesep for n in kept)
with open("versions.yml", "w") as f:
    print('"${task.process}":', file=f)
    print(f'  scanpy: "{sc.__version__}"', file=f)
