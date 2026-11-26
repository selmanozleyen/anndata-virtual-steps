<!-- Draft issue for zarr-developers/VirtualiZarr (not posted). No existing issue; present on main @ 903860c. -->

# `ManifestStore.get` returns the parent's `zarr.json` for nodes that don't exist

```python
import tempfile, zarr
from obstore.store import LocalStore
from virtualizarr.parsers import ZarrParser
from virtualizarr.registry import ObjectStoreRegistry

p = tempfile.mkdtemp() + "/x.zarr"
zarr.open_group(p, mode="w").create_group("sub")
ms = ZarrParser()(url=f"file://{p}", registry=ObjectStoreRegistry({"file://": LocalStore()}))
print("missing" in zarr.open_group(ms, mode="r"))  # True, expected False
```

`_get_deepest_group_or_array` drops the unmatched part of the key (`return node, suffix or var`). So
`"missing/zarr.json"` resolves to `(root, "zarr.json")`, and `get` returns the root's metadata.

Impact: `anndata.read_zarr(ManifestStore)` recurses until `RecursionError`. anndata probes legacy keys
(`"raw.var" in f`), gets the root group back, and descends `/raw.var/X/X/X/…`.

Fix:

```diff
     # Can't traverse deeper - return last node and remainder
-    return node, suffix or var
+    return node, key
```
```diff
         if suffix.endswith("zarr.json"):
-            # Return metadata
+            if suffix != "zarr.json":
+                return None  # node doesn't exist
             return node.metadata.to_buffer_dict(prototype=default_buffer_prototype())[
```

Results:
- The existing tests are unchanged: `test_manifests`, `test_parsers/{test_zarr,test_hdf,test_kerchunk,test_icechunk}` and `test_writers` give the same results as main.
- With the fix, `anndata.read_zarr` and `read_lazy` on a `ManifestStore` read back identical to the source for a 200k × 2k AnnData.
  For h5ad sources this also needs #1142 (#1139).

Happy to open a PR with a regression test.
