#!/usr/bin/env python3
import anndata
from anndata_fields import open_view, write_base

# ponytail: in memory; write the lazy view chunk-wise for big data
write_base("${prefix}.zarr", open_view("${base}", "${outputs}".split()).to_memory())
with open("versions.yml", "w") as f:
    print('"${task.process}":', file=f)
    print(f'  anndata: "{anndata.__version__}"', file=f)
