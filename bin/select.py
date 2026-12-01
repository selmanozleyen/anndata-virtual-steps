#!/usr/bin/env python
"""SELECT: base + outputs -> a new base re-indexed to a list of obs (or var) names: subset, reorder or repeat.

usage: select.py OUT.zarr AXIS NAMES.txt MAKE_UNIQUE BASE [OUTPUT ...]    (AXIS: obs | var; NAMES.txt: one name per line)
"""
import sys
from pathlib import Path
from fields import open_view, write_selection

if __name__ == "__main__":
    out, axis, names, make_unique, base, *outputs = sys.argv[1:]
    write_selection(out, open_view(base, outputs), Path(names).read_text().splitlines(), axis, make_unique == "true")
    print(out)
