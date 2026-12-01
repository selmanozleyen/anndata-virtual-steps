#!/usr/bin/env python
"""One declared pipeline step: base + earlier outputs -> its own output store, or a new base if it `reindexes`.

usage: run_step.py MODULE PARAMS_JSON OUT.zarr BASE [OUTPUT ...]    (MODULE: scanpy/pca, squidpy/spatial_neighbors_radius, ...)
"""
import importlib, json, sys, warnings
from pathlib import Path
from fields import load, open_view, fields_of, write_base, write_output

MODULES = Path(__file__).resolve().parent / "modules"
FUNCS = {"scanpy/pca": "scanpy.pp.pca", "scanpy/neighbors": "scanpy.pp.neighbors", "scanpy/umap": "scanpy.tl.umap",
         "scanpy/highly_variable_genes": "scanpy.pp.highly_variable_genes", "scanpy/filter_cells": "scanpy.pp.filter_cells",
         "squidpy/spatial_neighbors_radius": "squidpy.gr.spatial_neighbors_radius"}


def function(module):
    mod, _, name = FUNCS[module].rpartition(".")
    with warnings.catch_warnings():  # squidpy 1.8.4 imports deprecated scanpy names at import time; only our calls count
        warnings.simplefilter("ignore", FutureWarning)
        return getattr(importlib.import_module(mod), name)


def run(module, decl, base, outputs):
    """Run the tool on the declared reads only; returns (adata after the step, fields before it)."""
    adata = open_view(base, outputs, only=decl["reads"]).to_memory()
    before = fields_of(adata)
    function(module)(adata, **decl["params"])  # params are the tool's kwargs
    return adata, before


def step(module, params, base, outputs, out):
    """A step that keeps the obs/var index: writes an output store with only its fields."""
    decl = load(MODULES / module / "meta.yml", params)
    if decl["reindexes"]:
        raise ValueError(f"{decl['name']} reindexes {'/'.join(decl['reindexes'])}: use reindex(), its result is a new base")
    adata, before = run(module, decl, base, outputs)
    return write_output(out, adata, decl, before, base)


def reindex(module, params, base, outputs, out):
    """A step that changes the obs/var index (filtering, reordering): rewrites base + outputs as a new base."""
    decl = load(MODULES / module / "meta.yml", params)
    if not decl["reindexes"]:
        raise ValueError(f"{decl['name']} keeps the obs/var index: use step(), it writes an output")
    adata, before = run(module, decl, base, outputs)
    return write_base(out, open_view(base, outputs), adata, decl, before)


if __name__ == "__main__":
    module, params, out, base, *outputs = sys.argv[1:]
    params = json.loads(params)
    reindexes = load(MODULES / module / "meta.yml", params)["reindexes"]
    print((reindex if reindexes else step)(module, params, base, outputs, out))
