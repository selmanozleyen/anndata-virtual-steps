#!/usr/bin/env python3
import json, os, platform
from pathlib import Path
import scanpy as sc, yaml
from fields import fields_of, load, open_view, put, write_output

decl = load("${moduleDir}/meta.yml", json.loads('${args_json}'))
adata = open_view("${base}", "${outputs}".split(), only=decl["reads"]).to_memory()  # only the declared reads
before = fields_of(adata)

p = decl["params"]
mask, counts = sc.pp.filter_cells(adata, min_genes=p["min_genes"], min_counts=p["min_counts"], out=True)  # nothing subset
put(adata, p["out"], counts)

Path("outputs").mkdir(exist_ok=True)
write_output("outputs/${prefix}.zarr", adata, decl, before, "${base}")  # base obs/var + only the declared writes
with open("${prefix}.obs_names.txt", "w") as f:  # the cells kept, one per line, for ANNDATA_SELECT
    print(*adata.obs_names[mask], sep=os.linesep, file=f)
with open("versions.yml", "w") as f:
    yaml.dump({"${task.process}": {"python": platform.python_version(), "scanpy": sc.__version__}}, f)
