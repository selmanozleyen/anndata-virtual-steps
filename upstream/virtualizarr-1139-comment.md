<!-- Draft comment for https://github.com/zarr-developers/VirtualiZarr/issues/1139 (not posted) -->

Another HDF5 format affected by this: AnnData `.h5ad` (scverse). A dataframe group (`obs`, `var`) stores its columns in a `column-order` attribute as a string array. With a single column, `["gene_type"]` comes back as `"gene_type"`, and `anndata` then iterates the characters when reading the virtualized store (`KeyError: 'g'`).

```python
import tempfile
import anndata as ad, numpy as np, pandas as pd
from obstore.store import LocalStore
from virtualizarr.parsers import HDFParser
from virtualizarr.registry import ObjectStoreRegistry

p = tempfile.mktemp(suffix=".h5ad")
var = pd.DataFrame({"gene_type": pd.Categorical(["coding", "lnc"])}, index=["g0", "g1"])
ad.AnnData(np.ones((3, 2), np.float32), var=var).write_h5ad(p)

group = HDFParser()(url=f"file://{p}", registry=ObjectStoreRegistry({"file://": LocalStore()}))._group
print(group.groups["var"].metadata.attributes["column-order"])
# 2.8.0:           gene_type
# #1142 (909f480): ['gene_type']
```

I tested #1142 end to end on a 200k × 2k h5ad: sparse `X` and `layers`, categorical `obs`/`var`, uncompressed and gzip. I parsed it with `HDFParser`, wrote the manifests to Icechunk, and read it back with `anndata.read_zarr` and `anndata.experimental.read_lazy`. Everything matches the original, including partial row reads of sparse `X`. On 2.8.0 the same run fails on `var` unless I patch `column-order` back into a list. With #1142 no patch is needed and no flag either: h5ad has no `_NCProperties` / `_Netcdf4Dimid`, so the automatic default does the right thing.

On the `HDFParser` vs `NetCDF4Parser` question: a second, unrelated format (after NWB) depending on `(1,)` ≠ `()` suggests not squeezing should be the plain-HDF5 default, with squeezing as netCDF-specific behaviour.

(Side note, separate from this issue: to write AnnData's manifests to Icechunk I had to bypass `.vz.to_icechunk`, since AnnData arrays have no `dimension_names`. A small xarray-free `ManifestGroup` → Icechunk loop that reuses `write_manifest_to_icechunk` works. Happy to open a separate issue if that's of interest.)
