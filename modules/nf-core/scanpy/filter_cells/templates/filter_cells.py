#!/usr/bin/env python3
import json, os, platform
import scanpy as sc, yaml
from anndata_fields import filter_cells, step

# per-cell numbers to the declared `out`; nothing is dropped here: the kept names go to ANNDATA_SELECT
kept = step(json.loads(${decl_json}), "${base}", "${outputs}".split(), "outputs/${prefix}.zarr", filter_cells)
with open("${prefix}.obs_names.txt", "w") as f:
    f.writelines(n + os.linesep for n in kept)
with open("versions.yml", "w") as f:
    yaml.dump({"${task.process}": {"python": platform.python_version(), "scanpy": sc.__version__}}, f)
