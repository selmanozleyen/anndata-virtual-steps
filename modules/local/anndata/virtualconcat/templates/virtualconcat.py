#!/usr/bin/env python3
import anndata
from anndata_fields.concat import virtual_concat

virtual_concat("concat.json", "${bases}".split())
with open("versions.yml", "w") as f:
    print('"${task.process}":', file=f)
    print(f'  anndata: "{anndata.__version__}"', file=f)
