"""`anndata-fields`: the command the pipeline's modules run.

  anndata-fields step TOOL DECL.json OUT.zarr BASE [OUTPUT ...] [--names FILE]
  anndata-fields select OUT.zarr NAMES.txt BASE [OUTPUT ...] [--axis obs|var] [--make-unique]
  anndata-fields sort OUT.zarr BASE [OUTPUT ...] --by OBS_COLUMN [--by OBS_COLUMN ...]
  anndata-fields compose OUT.json BASE [OUTPUT ...]
  anndata-fields concat OUT.json --input ID BASE [--input ID BASE ...]
  anndata-fields materialize OUT.zarr BASE [OUTPUT ...]
"""
import argparse
import importlib
import json
from pathlib import Path

from anndata_fields import open_view, step, write_result


def _tool(dotted):
    module, _, name = dotted.rpartition(".")
    return getattr(importlib.import_module(module), name)


def main(argv=None):
    parser = argparse.ArgumentParser(prog="anndata-fields")
    sub = parser.add_subparsers(dest="command", required=True)

    p = sub.add_parser("step", help="run TOOL (e.g. scanpy.pp.pca) on the declared reads, write an output store")
    p.add_argument("tool")
    p.add_argument("decl", type=Path)
    p.add_argument("out")
    p.add_argument("base")
    p.add_argument("outputs", nargs="*")
    p.add_argument("--names", help="write the tool's result, a list of names, here (one per line)")
    p = sub.add_parser("select", help="a new base with the cells (or genes) in NAMES, in that order")
    p.add_argument("out")
    p.add_argument("names", type=Path)
    p.add_argument("base")
    p.add_argument("outputs", nargs="*")
    p.add_argument("--axis", choices=["obs", "var"], default="obs")
    p.add_argument("--make-unique", action="store_true")
    p = sub.add_parser("sort", help="a new base with the cells ordered by obs columns (groups next to each other)")
    p.add_argument("out")
    p.add_argument("base")
    p.add_argument("outputs", nargs="*")
    p.add_argument("--by", action="append", required=True, metavar="OBS_COLUMN")
    p = sub.add_parser("compose", help="base + output stores as one kerchunk reference file")
    p.add_argument("out")
    p.add_argument("base")
    p.add_argument("outputs", nargs="*")
    p = sub.add_parser("concat", help="bases concatenated along obs, as one kerchunk reference file")
    p.add_argument("out")
    p.add_argument("--input", nargs=2, action="append", metavar=("ID", "BASE"), required=True)
    p = sub.add_parser("materialize", help="base + output stores as one self-contained zarr AnnData")
    p.add_argument("out")
    p.add_argument("base")
    p.add_argument("outputs", nargs="*")
    a = parser.parse_args(argv)

    if a.command == "step":
        result = step(json.loads(a.decl.read_text()), a.base, a.outputs, a.out, _tool(a.tool))
        if a.names:
            Path(a.names).write_text("".join(f"{n}\n" for n in result))
    elif a.command == "select":
        from anndata_fields.selection import write_selection
        write_selection(a.out, open_view(a.base, a.outputs), a.names.read_text().splitlines(), a.axis, a.make_unique)
    elif a.command == "sort":
        from anndata_fields.selection import sorted_names, write_selection
        view = open_view(a.base, a.outputs)
        write_selection(a.out, view, sorted_names(view, a.by))
    elif a.command == "compose":
        from anndata_fields.compose import virtual_compose
        virtual_compose(a.out, a.base, a.outputs)
    elif a.command == "concat":
        from anndata_fields.concat import virtual_concat
        virtual_concat(a.out, [b for _, b in a.input], ids=[i for i, _ in a.input])
    else:
        # ponytail: in memory; write the lazy view chunk-wise for big data
        write_result(a.out, open_view(a.base, a.outputs).to_memory())


if __name__ == "__main__":
    main()
