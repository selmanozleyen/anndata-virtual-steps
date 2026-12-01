#!/usr/bin/env bash
# Reproduces demo.log: declaration check, good chain, miswired chain, composed view of the good chain.
set -uo pipefail
cd "$(dirname "$0")"
NF=${NF:-~/.local/bin/nextflow}
[ -d ../data/small.zarr ] || uv run python ../make_data.py 2000 500 ../data/small.zarr
echo "### check_declarations.py"; uv run python check_declarations.py
cd nf
echo "### good chain: PCA -> NEIGHBORS -> UMAP"; $NF run main.nf -ansi-log false 2>&1 | grep -v "is available"
echo "### miswired chain: UMAP -> PCA -> NEIGHBORS"; $NF run main.nf -ansi-log false --chain miswired 2>&1 | grep -E "reads|available:|completed=" 
cd ..
echo "### composed view of the good chain (base + 3 deltas)"
uv run python -W ignore - <<'PY'
import glob, zarr
from fields import open_view, fields_of
d = {p.split("/")[-1].split(".")[0]: p for p in glob.glob("nf/work/*/*/*.delta.zarr") if not __import__("os").path.islink(p)}
v = open_view("../data/small.zarr", [d["pca"], d["neighbors"], d["umap"]])
print(sorted(fields_of(v)))
print(zarr.open_group(d["umap"]).attrs["anndata_delta"])
PY
