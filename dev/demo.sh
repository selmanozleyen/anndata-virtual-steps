#!/usr/bin/env bash
# Reproduces dev/demo.log: declaration check, then the pipeline the way an nf-core user runs it.
set -uo pipefail
cd "$(dirname "$0")/.."
NF=${NF:-nextflow}
run() { echo; echo "\$ ${*/#$NF/nextflow}"; "$@" 2>&1 | grep -v "is available\|^$\|^ -- Check '.nextflow.log'\|^Source block\|^  [a-z_]* = \|^Tip:\|no process matching config selector"; }

[ -d data/a.zarr ] || uv run python dev/make_data.py 1300 500 data/a.zarr a
[ -d data/b.zarr ] || uv run python dev/make_data.py 900 500 data/b.zarr b
[ -d data/c.zarr ] || uv run python dev/make_data.py 900 400 data/c.zarr c   # 400 genes: not aligned with a

echo "### 1. declarations vs the real scanpy/squidpy"
uv run pytest -q -p no:cacheprovider 2>&1 | tail -1

echo; echo "### 2. the pipeline CLI (nf-schema: --help, validation; lib/AnnDataFields.groovy: field and shape checks before submission)"
run $NF run . --help
run $NF run . --input assets/inputs.csv -ansi-log false                      # no --outdir: validation error
run $NF run . --input assets/inputs.csv --outdir results -ansi-log false     # the good chain
run $NF run . --input assets/inputs.csv --outdir results -ansi-log false -resume   # nothing reruns
run $NF run . --entry MISWIRED --input assets/inputs.csv --outdir results -ansi-log false   # UMAP first: fails before submission
run $NF run . --entry SORT --input assets/inputs.csv --sort_by cell_type,batch --outdir results_sorted -ansi-log false   # each file sorted by obs columns
run $NF run . --input dev/inputs_misaligned.csv --outdir results_bad -ansi-log false  # n_vars 500 vs 400: concat fails when it starts

echo; echo "### 3. what was published"
run find results -maxdepth 2 -not -path "*/pipeline_info*"
uv run python -W ignore - <<'PY'
import glob
import anndata as ad
from anndata_fields import fields_of
out = glob.glob("results/*.zarr")[0]
a = ad.read_zarr(out)
print(f"\n{out}: a self-contained AnnData ({len(fields_of(a))} fields), readable without work/:\n{a}")
PY
