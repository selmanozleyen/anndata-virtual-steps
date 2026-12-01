#!/usr/bin/env python
"""One declared pipeline step: base + earlier outputs -> its own output store.

usage: run_step.py MODULE PARAMS_JSON OUT.zarr BASE [OUTPUT ...]    (MODULE: scanpy/pca, squidpy/spatial_neighbors_knn, ...)
"""
import importlib, json, sys, warnings
from pathlib import Path
from fields import load, open_view, fields_of, write_output

MODULES = Path(__file__).resolve().parent / "modules"
FUNCS = {"scanpy/pca": "scanpy.pp.pca", "scanpy/neighbors": "scanpy.pp.neighbors", "scanpy/umap": "scanpy.tl.umap",
         "scanpy/highly_variable_genes": "scanpy.pp.highly_variable_genes", "scanpy/filter_cells": "scanpy.pp.filter_cells",
         "squidpy/spatial_neighbors_knn": "squidpy.gr.spatial_neighbors_knn"}


def function(module):
    mod, _, name = FUNCS[module].rpartition(".")
    with warnings.catch_warnings():  # squidpy 1.8.4 imports deprecated scanpy names at import time; only our calls count
        warnings.simplefilter("ignore", FutureWarning)
        return getattr(importlib.import_module(mod), name)


def step(module, params, base, outputs, out):
    decl = load(MODULES / module / "meta.yml", params)
    if decl["reindexes"]:
        raise ValueError(f"{decl['name']} reindexes {'/'.join(decl['reindexes'])}: its result is a new base, not an output")
    adata = open_view(base, outputs, only=decl["reads"]).to_memory()
    before = fields_of(adata)
    function(module)(adata, **params)  # params are the tool's kwargs
    return write_output(out, adata, decl, before, base)


if __name__ == "__main__":
    module, params, out, base, *outputs = sys.argv[1:]
    print(step(module, json.loads(params), base, outputs, out))
