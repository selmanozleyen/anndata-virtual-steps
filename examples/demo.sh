#!/usr/bin/env bash
# Reproduces examples/demo.log: the tests, then the example pipeline's runs.
set -uo pipefail
cd "$(dirname "$0")/.."
NF=${NF:-nextflow}
run() { echo; echo "\$ ${*/#$NF/nextflow}"; "$@" 2>&1 | grep -v "is available\|^$\|^ -- Check '.nextflow.log'\|^Source block\|^  [a-z_]* = \|^Tip:"; }

[ -d data/a.zarr ] || uv run python examples/make_data.py 1300 500 data/a.zarr a
[ -d data/b.zarr ] || uv run python examples/make_data.py 900 500 data/b.zarr b
[ -d data/c.zarr ] || uv run python examples/make_data.py 900 400 data/c.zarr c   # 400 genes: not aligned with a

echo "### 1. tests: declarations vs the real scanpy/squidpy, output stores, SELECT/SORT, compose, concat, the Groovy checks"
uv run pytest -q -p no:cacheprovider 2>&1 | tail -1

echo; echo "### 2. the example pipeline (examples/spatial)"
run $NF run examples/spatial -profile test -ansi-log false                 # the chain
run $NF run examples/spatial -profile test -ansi-log false -resume         # nothing reruns
run $NF run examples/spatial/miswired.nf -profile test -ansi-log false     # UMAP first: fails before submission
run $NF run examples/spatial --input examples/spatial/inputs_misaligned.csv --outdir results_bad -ansi-log false   # 500 vs 400 genes: concat fails when it starts

echo; echo "### 3. what was published"
run find results -maxdepth 1
uv run python -W ignore - <<'PY'
import anndata as ad
from anndata_fields import fields_of
a = ad.read_zarr("results/concat.zarr")
print(f"\nresults/concat.zarr: a self-contained AnnData ({len(fields_of(a))} fields), readable without work/:\n{a}")
PY
