#!/usr/bin/env python
"""One declared scanpy step: base + earlier outputs -> its own output store.

usage: run_scanpy.py MODULE PARAMS_JSON OUT.zarr BASE [OUTPUT ...]    (MODULE: pca, neighbors, umap, ...)
"""
import json, sys
from pathlib import Path
import scanpy as sc
from fields import load, open_view, fields_of, write_output

MODULES = Path(__file__).resolve().parent / "modules/scanpy"
FUNCS = {"pca": sc.pp.pca, "neighbors": sc.pp.neighbors, "umap": sc.tl.umap,
         "highly_variable_genes": sc.pp.highly_variable_genes, "filter_cells": sc.pp.filter_cells}


def step(name, params, base, outputs, out):
    decl = load(MODULES / name / "meta.yml", params)
    if decl["reindexes"]:
        raise ValueError(f"{decl['name']} reindexes {'/'.join(decl['reindexes'])}: its result is a new base, not an output")
    adata = open_view(base, outputs, only=decl["reads"]).to_memory()
    before = fields_of(adata)
    FUNCS[name](adata, **params)  # params are scanpy kwargs; field-valued ones are accessor strings
    return write_output(out, adata, decl, before, base)


if __name__ == "__main__":
    name, params, out, base, *outputs = sys.argv[1:]
    print(step(name, json.loads(params), base, outputs, out))
