#!/usr/bin/env python3
import glob
import anndata
from anndata_fields.compose import virtual_compose

virtual_compose("${task.ext.prefix}.json", "${base}", sorted(glob.glob("outputs/*")))
with open("version.txt", "w") as f:
    print(anndata.__version__, file=f)
