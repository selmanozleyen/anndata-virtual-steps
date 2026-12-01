#!/usr/bin/env bash
# Reproduces dev/demo.log: declaration check, then the pipeline the way an nf-core user runs it.
set -uo pipefail
cd "$(dirname "$0")/.."
NF=${NF:-~/.local/bin/nextflow}
run() { echo; echo "\$ ${*/#$NF/nextflow}"; "$@" 2>&1 | grep -v "is available\|^$\|^ -- Check '.nextflow.log'\|^Source block\|^  [a-z_]* = \|^  checkFields\|^  template\|^Tip:"; }

[ -d data/sampleA.zarr ] || uv run python dev/make_data.py 1300 500 data/sampleA.zarr A
[ -d data/sampleB.zarr ] || uv run python dev/make_data.py 900 500 data/sampleB.zarr B

echo "### 1. declarations vs the real scanpy/squidpy"
uv run python dev/check_declarations.py | grep -v "^   \|INFO"

echo; echo "### 2. the pipeline CLI (nf-schema: --help, parameter and samplesheet validation)"
run $NF run . --help
run $NF run . --input assets/samplesheet.csv -ansi-log false                      # no --outdir: validation error
run $NF run . --input assets/samplesheet.csv --outdir results -ansi-log false     # the good chain
run $NF run . --input assets/samplesheet.csv --outdir results --miswired -ansi-log false   # UMAP first: fails before submission

echo; echo "### 3. what was published"
run find results -maxdepth 2 -not -path "*/pipeline_info*"
uv run python -W ignore - <<'PY'
import glob, os, sys
sys.path.insert(0, "bin")
import anndata as ad, zarr
from fields import ATTR, fields_of, open_view
from virtual_compose import open_refs
composed, umap = glob.glob("results/compose/*.json")[0], glob.glob("results/umap/*.zarr")[0]
print(f"\n{composed} ({os.path.getsize(composed)/1e3:.0f} kB of refs):", ad.read_zarr(open_refs(composed)))
print(f"\n{umap} (only what SCANPY_UMAP wrote, plus the base's obs/var):", ad.read_zarr(umap))
print(f"\nits attrs: {zarr.open_group(umap).attrs[ATTR]}")
print(f"\ncomposed + umap = {len(fields_of(open_view(composed, [umap])))} fields:", sorted(fields_of(open_view(composed, [umap]))))
PY
