#!/usr/bin/env python3
import glob
import json
import scanpy as sc
from anndata_fields import step

# the declared reads of base + outputs in, the declared writes out (an output store: obs/var names + those fields)
step(json.loads(${anndata.decl_json}), "${base}", sorted(glob.glob("outputs/*")), "outputs/${task.ext.prefix}.zarr", sc.pp.highly_variable_genes)
with open("version.txt", "w") as f:
    print(sc.__version__, file=f)
