#!/usr/bin/env python3
import json, platform
from pathlib import Path
import scanpy as sc
import yaml
from fields import fields_of, load, open_view, write_base

decl = load("${moduleDir}/meta.yml", json.loads('${args_json}'))
adata = open_view("${base}", "${outputs}".split(), only=decl["reads"]).to_memory()  # only the declared reads
before = fields_of(adata)

sc.pp.filter_cells(adata, **decl["params"])

Path("new").mkdir(exist_ok=True)  # reindexes obs: base + outputs, cut to the cells left, become a new base
write_base("new/${prefix}.zarr", open_view("${base}", "${outputs}".split()), adata, decl, before)
with open("versions.yml", "w") as f:
    yaml.dump({"${task.process}": {"python": platform.python_version(), "scanpy": sc.__version__}}, f)
