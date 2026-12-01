#!/usr/bin/env python3
import glob
import json
import squidpy as sq
from anndata_fields import step

# the declared reads of base + outputs in, the declared writes out (an output store: obs/var names + those fields)
step(json.loads(${anndata.decl_json}), "${base}", sorted(glob.glob("outputs/*")), "outputs/${task.ext.prefix}.zarr", sq.gr.spatial_neighbors_radius)
with open("version.txt", "w") as f:
    print(sq.__version__, file=f)
