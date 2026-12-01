#!/usr/bin/env python3
import glob
import anndata
from anndata_fields.concat import virtual_concat

virtual_concat("concat.json", sorted(glob.glob("in*/*"), key=lambda p: int(p.split("/")[0][2:])))
with open("version.txt", "w") as f:
    print(anndata.__version__, file=f)
