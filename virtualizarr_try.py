"""Try VirtualiZarr's own path: ZarrParser -> ManifestStore -> xarray DataTree -> Icechunk.

Prints where it breaks for AnnData's on-disk encoding.
"""
import sys, traceback
from pathlib import Path
from obstore.store import LocalStore
from virtualizarr.parsers import ZarrParser
from virtualizarr.registry import ObjectStoreRegistry

src = Path(sys.argv[1] if len(sys.argv) > 1 else "data/input.zarr").resolve()
url = f"file://{src}"
ms = ZarrParser()(url=url, registry=ObjectStoreRegistry({"file://": LocalStore()}))
print("1. ZarrParser -> ManifestStore: OK (sharded arrays, nested groups parsed)")
for step, fn in [("2. ManifestStore.to_virtual_datatree()", lambda: ms.to_virtual_datatree()),
                 ("3. ManifestStore.to_virtual_dataset(group='X')", lambda: ms.to_virtual_dataset(group="X"))]:
    try:
        fn(); print(step, ": OK")
    except Exception as e:
        print(step, ": FAILS ->", type(e).__name__, str(e).splitlines()[0][:300])
try:
    import anndata as ad
    print("4. ad.read_zarr(ManifestStore) (in-memory, not persisted):", ad.read_zarr(ms).shape)
except Exception as e:
    print("4. ad.read_zarr(ManifestStore) : FAILS ->", type(e).__name__, str(e).splitlines()[0][:300])
