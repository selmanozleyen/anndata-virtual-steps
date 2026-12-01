#!/usr/bin/env python3
import json, platform
import squidpy as sq, yaml
from anndata_fields import step

# the declared reads of base + outputs in, the declared writes out (an output store: obs/var names + those fields)
step(json.loads(${decl_json}), "${base}", "${outputs}".split(), "outputs/${prefix}.zarr", sq.gr.spatial_neighbors_radius)
with open("versions.yml", "w") as f:
    yaml.dump({"${task.process}": {"python": platform.python_version(), "squidpy": sq.__version__}}, f)
