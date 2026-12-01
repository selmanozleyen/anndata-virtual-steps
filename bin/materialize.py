#!/usr/bin/env python
"""MATERIALIZE: base (+ outputs) -> one self-contained zarr AnnData, for publishing. The one place the data is copied.

usage: materialize.py OUT.zarr BASE [OUTPUT ...]
"""
import sys
from anndata_fields import open_view

if __name__ == "__main__":
    out, base, *outputs = sys.argv[1:]
    open_view(base, outputs).to_memory().write_zarr(out)  # ponytail: in memory; write the lazy view chunk-wise for big data
    print(out)
