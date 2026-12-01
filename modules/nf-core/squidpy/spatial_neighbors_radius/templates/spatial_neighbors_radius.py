#!/usr/bin/env python3
import json, platform
from pathlib import Path
import squidpy as sq
import yaml
from fields import fields_of, load, open_view, write_output

decl = load("${moduleDir}/meta.yml", json.loads('${args_json}'))
adata = open_view("${base}", "${outputs}".split(), only=decl["reads"]).to_memory()  # only the declared reads
before = fields_of(adata)

sq.gr.spatial_neighbors_radius(adata, **decl["params"])

Path("outputs").mkdir(exist_ok=True)
write_output("outputs/${prefix}.zarr", adata, decl, before, "${base}")  # base obs/var + only the declared writes
with open("versions.yml", "w") as f:
    yaml.dump({"${task.process}": {"python": platform.python_version(), "squidpy": sq.__version__}}, f)
