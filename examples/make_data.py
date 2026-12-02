"""Write a synthetic sparse AnnData with categorical obs and spatial coords.

usage: make_data.py N_OBS N_VARS OUT.zarr ID   (ID prefixes the cell names, so files with different IDs can be concatenated)
"""
import sys
import zlib
import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp
from anndata_fields import write_base

n_obs, n_vars, out, name = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3], sys.argv[4]
rng = np.random.default_rng(zlib.crc32(name.encode()))
X = sp.random(n_obs, n_vars, density=0.1, format="csr", dtype=np.float32, random_state=rng)
X.data = rng.poisson(3, X.nnz).astype(np.float32) + 1
obs = pd.DataFrame(
    {"cell_type": pd.Categorical(rng.choice([f"ct{i}" for i in range(20)], n_obs)),
     "batch": pd.Categorical(rng.choice(["b1", "b2", "b3"], n_obs)),
     "n_counts": np.asarray(X.sum(1)).ravel(),
     },
    index=[f"{name}_cell{i}" for i in range(n_obs)],
)
var = pd.DataFrame({"gene_type": pd.Categorical(rng.choice(["coding", "lnc"], n_vars))},
                   index=[f"gene{i}" for i in range(n_vars)])
adata = ad.AnnData(X, obs=obs, var=var, uns={"source": "synthetic"})
adata.layers["log1p"] = X.log1p()
adata.obsm["X_umap_old"] = rng.standard_normal((n_obs, 2)).astype(np.float32)
adata.obsm["spatial"] = rng.uniform(0, 1000, (n_obs, 2))
write_base(out, adata)
print(out, adata)
