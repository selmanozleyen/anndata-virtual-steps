#!/usr/bin/env bash
# Reproduces dev/demo.log: declaration check, then the pipeline the way an nf-core user runs it.
set -uo pipefail
cd "$(dirname "$0")/.."
NF=${NF:-~/.local/bin/nextflow}
run() { echo; echo "\$ ${*/#$NF/nextflow}"; "$@" 2>&1 | grep -v "is available\|^$\|^ -- Check '.nextflow.log'\|^Source block\|^  [a-z_]* = \|^  checkFields\|^  template\|^Tip:\|no process matching config selector"; }

[ -d data/sampleA.zarr ] || uv run python dev/make_data.py 1300 500 data/sampleA.zarr A
[ -d data/sampleB.zarr ] || uv run python dev/make_data.py 900 500 data/sampleB.zarr B
[ -d data/sampleC.zarr ] || uv run python dev/make_data.py 900 400 data/sampleC.zarr C   # 400 genes: not aligned with A

echo "### 1. declarations vs the real scanpy/squidpy"
uv run pytest -q -p no:cacheprovider -W ignore 2>&1 | tail -1

echo; echo "### 2. the pipeline CLI (nf-schema: --help, validation; nf-anndata: field and shape checks before submission)"
run $NF run . --help
run $NF run . --input assets/samplesheet.csv -ansi-log false                      # no --outdir: validation error
run $NF run . --input assets/samplesheet.csv --outdir results -ansi-log false     # the good chain
run $NF run . --input assets/samplesheet.csv --outdir results -ansi-log false -resume   # nothing reruns
run $NF run dev/miswired.nf --input assets/samplesheet.csv --outdir results -ansi-log false   # UMAP first: fails before submission
run $NF run . --input dev/samplesheet_misaligned.csv --outdir results_bad -ansi-log false  # n_vars 500 vs 400: concat fails before submission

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
