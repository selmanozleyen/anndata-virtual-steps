#!/usr/bin/env python
"""SELECT: base + outputs -> a new base re-indexed to a list of obs (or var) names: subset, reorder or repeat.

usage: anndata_select.py OUT.zarr AXIS NAMES.txt MAKE_UNIQUE BASE [OUTPUT ...]    (AXIS: obs | var; NAMES.txt: one name per line)
"""
import sys
from pathlib import Path
import pandas as pd
from anndata_fields import open_view


def write_selection(out, view, names, axis="obs", make_unique=False):
    """The view re-indexed to `names` along `axis`, written as a new base. Repeated names are an error unless
    `make_unique` (then anndata's `<axis>_names_make_unique`)."""
    names = pd.Index(names)
    if not len(names):
        raise ValueError(f"no {axis} names to select")
    if len(missing := names.difference(getattr(view, f"{axis}_names"))):
        raise KeyError(f"{len(missing)} {axis} names are not in the base, e.g. {list(missing[:3])}")
    if (dups := int(names.duplicated().sum())) and not make_unique:
        raise ValueError(f"{dups} {axis} names repeat; pass make_unique: true to rename them ({axis}_names_make_unique)")
    new = (view[names] if axis == "obs" else view[:, names]).to_memory()  # ponytail: in memory; write lazily for big data
    if make_unique:
        getattr(new, f"{axis}_names_make_unique")()
    new.write_zarr(out)
    return out


if __name__ == "__main__":
    out, axis, names, make_unique, base, *outputs = sys.argv[1:]
    write_selection(out, open_view(base, outputs), Path(names).read_text().splitlines(), axis, make_unique == "true")
    print(out)
