#!/usr/bin/env python3
import json
import scanpy as sc
from anndata_fields import step

# the declared reads of base + outputs in, the declared writes out (an output store: obs/var names + those fields)
step(json.loads(${fields.decl_json}), "${base}", "${outputs}".split(), "outputs/${prefix}.zarr", sc.pp.highly_variable_genes)
with open("versions.yml", "w") as f:
    print('"${task.process}":', file=f)
    print(f'  scanpy: "{sc.__version__}"', file=f)
