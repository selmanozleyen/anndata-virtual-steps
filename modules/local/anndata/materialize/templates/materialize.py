#!/usr/bin/env python3
import glob
import anndata
from anndata_fields import open_view, write_base

# ponytail: in memory; write the lazy view chunk-wise for big data
write_base("${task.ext.prefix}.zarr", open_view("${base}", sorted(glob.glob("outputs/*"))).to_memory())
with open("version.txt", "w") as f:
    print(anndata.__version__, file=f)
