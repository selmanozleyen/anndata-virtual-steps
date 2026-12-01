#!/usr/bin/env python3
import anndata
from pathlib import Path
from anndata_fields import open_view
from anndata_fields.selection import write_selection

names = Path("${names}").read_text().splitlines()
write_selection("${prefix}.zarr", open_view("${base}", "${outputs}".split()), names, "${args.axis}", ${args.make_unique ? 'True' : 'False'})
with open("versions.yml", "w") as f:
    print('"${task.process}":', file=f)
    print(f'  anndata: "{anndata.__version__}"', file=f)
