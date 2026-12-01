#!/usr/bin/env bash
# Reproduces demo.log: declaration check, good chain (+ VIRTUAL_COMPOSE), miswired chain, the composed store.
set -uo pipefail
cd "$(dirname "$0")"
NF=${NF:-~/.local/bin/nextflow}
[ -d ../data/small.zarr ] || uv run python ../make_data.py 2000 500 ../data/small.zarr
echo "### check_declarations.py"; uv run python check_declarations.py
cd nf
echo "### good chain: PCA -> NEIGHBORS -> UMAP -> VIRTUAL_COMPOSE"; $NF run main.nf -ansi-log false 2>&1 | grep -v "is available"
echo "### miswired chain: UMAP -> PCA -> NEIGHBORS"; $NF run main.nf -ansi-log false --chain miswired 2>&1 | grep -E "reads|available:|completed=" 
cd ..
echo "### VIRTUAL_COMPOSE output of the good chain: one AnnData, chunks are refs into base + deltas"
uv run python -W ignore - <<'PY'
import glob, os, sys
sys.path.insert(0, "..")
import anndata as ad, zarr
from fields import fields_of
from icechunk_overlay import read
from overlay import real_bytes
out = max(glob.glob("nf/work/*/*/small.icechunk"), key=os.path.getmtime)
a = ad.experimental.read_lazy(read(out))
print(f"{real_bytes(out)/1e3:.0f} kB written for", a)
print(sorted(fields_of(a)))
deltas = [p for p in glob.glob("nf/work/*/*/umap.delta.zarr") if not os.path.islink(p)]
print(zarr.open_group(max(deltas, key=os.path.getmtime)).attrs["anndata_delta"])
PY
