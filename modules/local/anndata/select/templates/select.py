#!/usr/bin/env python3
import glob
import anndata
from pathlib import Path
from anndata_fields import open_view
from anndata_fields.selection import write_selection

names = Path("${names}").read_text().splitlines()
write_selection("${task.ext.prefix}.zarr", open_view("${base}", sorted(glob.glob("outputs/*"))), names, "${axis}", ${make_unique ? 'True' : 'False'})
with open("version.txt", "w") as f:
    print(anndata.__version__, file=f)
