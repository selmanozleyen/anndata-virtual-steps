#!/usr/bin/env bash
# Reproduces demo.log: declaration check, good chain, miswired chain, the good chain's result.
set -uo pipefail
cd "$(dirname "$0")"
NF=${NF:-~/.local/bin/nextflow}
[ -d data/small.zarr ] || uv run python make_data.py 2000 500 data/small.zarr
echo "### check_declarations.py"; uv run python check_declarations.py
cd nf
echo "### good chain: SCANPY_FILTER_CELLS (new base) -> SCANPY_PCA -> SCANPY_NEIGHBORS -> SQUIDPY_SPATIAL_NEIGHBORS_RADIUS -> VIRTUAL_COMPOSE -> SCANPY_UMAP"; $NF run main.nf -ansi-log false 2>&1 | grep -v "is available"
echo "### miswired chain: SCANPY_UMAP -> SCANPY_PCA -> SCANPY_NEIGHBORS"; $NF run main.nf -ansi-log false --chain miswired 2>&1 | grep -E "reads|available:|completed=" 
cd ..
echo "### result of the good chain: composed refs (base + pca + neighbors + spatial neighbors) + SCANPY_UMAP's output on top"
uv run python -W ignore - <<'PY'
import glob, os
import anndata as ad, zarr
from fields import ATTR, fields_of, open_view
real_bytes = lambda p: sum(f.stat().st_size for f in __import__("pathlib").Path(p).rglob("*") if f.is_file())
latest = lambda pat: max((p for p in glob.glob(pat) if not os.path.islink(p)), key=os.path.getmtime)
composed, umap = latest("nf/work/*/*/small.json"), latest("nf/work/*/*/outputs/scanpy_umap.zarr")
print(f"VIRTUAL_COMPOSE wrote {os.path.getsize(composed)/1e3:.0f} kB of kerchunk refs")
v = open_view(composed, [umap])
print("composed + umap:", sorted(fields_of(v)))
alone = ad.read_zarr(umap)
print(f"umap.zarr on its own ({real_bytes(umap)/1e3:.0f} kB):", alone)
print(zarr.open_group(umap).attrs[ATTR])
PY
