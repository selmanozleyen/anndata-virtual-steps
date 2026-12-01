#!/usr/bin/env python
"""One declared pipeline step: base + earlier outputs -> its own output store.

usage: run_step.py MODULE PARAMS_JSON OUT.zarr BASE [OUTPUT ...]    (MODULE: scanpy/pca, squidpy/spatial_neighbors_radius, ...)
"""
import importlib, json, sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "bin"))
import scanpy as sc
from fields import load, open_view, fields_of, put, write_output

MODULES = Path(__file__).resolve().parents[1] / "modules/nf-core"
FUNCS = {"scanpy/pca": "scanpy.pp.pca", "scanpy/neighbors": "scanpy.pp.neighbors", "scanpy/umap": "scanpy.tl.umap",
         "scanpy/highly_variable_genes": "scanpy.pp.highly_variable_genes", "scanpy/filter_cells": "run_step.filter_cells",
         "squidpy/spatial_neighbors_radius": "squidpy.gr.spatial_neighbors_radius"}


def function(module):
    mod, _, name = FUNCS[module].rpartition(".")
    return getattr(importlib.import_module(mod), name)


def run(module, decl, base, outputs):
    """Run the tool on the declared reads only; returns (adata after the step, fields before it, the tool's result)."""
    adata = open_view(base, outputs, only=decl["reads"]).to_memory()
    before = fields_of(adata)
    result = function(module)(adata, **decl["params"])  # params are the tool's kwargs
    return adata, before, result


def filter_cells(adata, out, **kw):
    """scanpy/filter_cells as the module runs it: per-cell numbers to `out`, kept names returned, nothing subset."""
    mask, counts = sc.pp.filter_cells(adata, out=True, **kw)
    put(adata, out, counts)
    return list(adata.obs_names[mask])


def step(module, params, base, outputs, out):
    """Run the tool on the declared reads and write an output store with only its fields."""
    decl = load(MODULES / module / "meta.yml", params)
    adata, before, _ = run(module, decl, base, outputs)
    return write_output(out, adata, decl, before, base)


if __name__ == "__main__":
    module, params, out, base, *outputs = sys.argv[1:]
    print(step(module, json.loads(params), base, outputs, out))
