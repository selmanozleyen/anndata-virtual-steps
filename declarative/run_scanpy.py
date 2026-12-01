"""Run one declared scanpy step on base + deltas, write its delta.

usage: run_scanpy.py MODULE_DIR PARAMS_JSON OUT.zarr BASE [DELTA ...]
"""
import inspect, json, sys
from importlib.metadata import version
from pathlib import Path
import scanpy as sc
from fields import load, open_view, fields_of, write_delta

FUNCS = {"pca": sc.pp.pca, "neighbors": sc.pp.neighbors, "umap": sc.tl.umap,
         "highly_variable_genes": sc.pp.highly_variable_genes, "filter_cells": sc.pp.filter_cells}


def call(name, adata, decl):
    """Call the scanpy function with the decl's params (declaration-only params dropped)."""
    fn = FUNCS[name]
    fn(adata, **{k: v for k, v in decl["params"].items() if k in inspect.signature(fn).parameters})


if __name__ == "__main__":
    mdir, params, out, base, *deltas = sys.argv[1:]
    name = Path(mdir).name
    decl = load(f"{mdir}/meta.yml", json.loads(params))
    adata = open_view(base, deltas, only=decl["reads"]).to_memory()
    before = fields_of(adata)
    call(name, adata, decl)
    write_delta(out, adata, decl, before, by=f"scanpy.{name}@{version('scanpy')}")
    print(out, sorted(fields_of(adata) - before))
