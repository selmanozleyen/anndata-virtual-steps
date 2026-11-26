<!-- Draft issue for https://github.com/zarr-developers/VirtualiZarr (not posted). Checked: no existing issue; bug present on main @ 903860c. -->

# `ManifestStore.get` returns the parent's metadata for keys that don't exist

`ManifestStore.get("<missing>/zarr.json")` returns the metadata of the deepest node it could reach, instead of
`None`. Any node path that doesn't exist therefore looks like it exists, and opens as a copy of its parent.

```python
import tempfile, zarr
from obstore.store import LocalStore
from virtualizarr.parsers import ZarrParser
from virtualizarr.registry import ObjectStoreRegistry

p = tempfile.mkdtemp() + "/x.zarr"
root = zarr.open_group(p, mode="w")
root.create_group("sub").create_array("a", shape=(3,), dtype="i4")[:] = [1, 2, 3]

ms = ZarrParser()(url=f"file://{p}", registry=ObjectStoreRegistry({"file://": LocalStore()}))
g = zarr.open_group(ms, mode="r")
print("missing" in g)   # True, expected False
print("sub.x" in g)     # True, expected False
```

## Cause

Two places in `virtualizarr/manifests/store.py` combine to cause this:

1. `_get_deepest_group_or_array` stops at the first key part that doesn't match, and returns
   `node, suffix or var`. That drops the unmatched part: `"missing/zarr.json"` comes back as `(root, "zarr.json")`.
2. `get` then checks `suffix.endswith("zarr.json")` and returns `node.metadata`, which is the root's.

## Fix (tested)

```diff
-    # Can't traverse deeper - return last node and remainder
-    return node, suffix or var
+    # Can't traverse deeper - return last node and the full unmatched remainder
+    return node, key
```
```diff
-        if suffix.endswith("zarr.json"):
+        if suffix == "zarr.json":
             # Return metadata
             return node.metadata.to_buffer_dict(...)["zarr.json"]
+        elif suffix.endswith("zarr.json"):
+            return None  # node path doesn't exist
```

Separately, `exists()` raises `NotImplementedError`. With the fix above it could be
`return await self.get(key, default_buffer_prototype()) is not None` for metadata keys.

## Why it matters: AnnData

`anndata.read_zarr(ManifestStore)` hits `RecursionError` because of this. For backwards compatibility, anndata
probes for legacy keys like `"raw.var" in f`. The store says yes and hands back the root group, which contains
`X`, so anndata recurses into `/raw.var/X/X/X/…`.

With the two-line fix, `anndata.read_zarr(ManifestStore)` and `anndata.experimental.read_lazy(ManifestStore)` work
**directly, with no Icechunk and nothing persisted**. They read back identical to the original for a 200k × 2k
AnnData from:
- a sharded zarr v3 store;
- an uncompressed `.h5ad`;
- a gzip `.h5ad`.

This covers sparse X and layers, categoricals, and partial row reads of X. The h5ad cases also need #1142, for
`column-order` (#1139). That makes `ManifestStore` a working runtime translation layer (#603) for h5ad → zarr API.
