#!/usr/bin/env python3
import anndata
from anndata_fields.compose import virtual_compose

virtual_compose("${prefix}.json", "${base}", "${outputs}".split())
with open("versions.yml", "w") as f:
    print('"${task.process}":', file=f)
    print(f'  anndata: "{anndata.__version__}"', file=f)
