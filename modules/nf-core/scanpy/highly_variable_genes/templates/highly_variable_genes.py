#!/usr/bin/env python3
import json, platform
import scanpy as sc, yaml
from anndata_fields import step

# the declared reads of base + outputs in, the declared writes out (an output store: obs/var names + those fields)
step(json.loads(${decl_json}), "${base}", "${outputs}".split(), "outputs/${prefix}.zarr", sc.pp.highly_variable_genes)
with open("versions.yml", "w") as f:
    yaml.dump({"${task.process}": {"python": platform.python_version(), "scanpy": sc.__version__}}, f)
