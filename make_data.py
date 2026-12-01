"""Write a synthetic 200k x 2k sparse AnnData with categorical obs to data/input.zarr."""
import sys
import numpy as np, pandas as pd, scipy.sparse as sp, anndata as ad

n_obs, n_vars = (int(a) for a in sys.argv[1:3]) if len(sys.argv) > 2 else (200_000, 2_000)
out = sys.argv[3] if len(sys.argv) > 3 else "data/input.zarr"
rng = np.random.default_rng(0)
X = sp.random(n_obs, n_vars, density=0.1, format="csr", dtype=np.float32, random_state=rng)
X.data = rng.poisson(3, X.nnz).astype(np.float32) + 1
obs = pd.DataFrame(
    {"cell_type": pd.Categorical(rng.choice([f"ct{i}" for i in range(20)], n_obs)),
     "batch": pd.Categorical(rng.choice(["b1", "b2", "b3"], n_obs)),
     "n_counts": np.asarray(X.sum(1)).ravel()},
    index=[f"cell{i}" for i in range(n_obs)],
)
var = pd.DataFrame({"gene_type": pd.Categorical(rng.choice(["coding", "lnc"], n_vars))},
                   index=[f"gene{i}" for i in range(n_vars)])
adata = ad.AnnData(X, obs=obs, var=var, uns={"source": "synthetic"})
adata.layers["log1p"] = X.log1p()
adata.obsm["X_umap_old"] = rng.standard_normal((n_obs, 2)).astype(np.float32)
adata.obsm["spatial"] = rng.uniform(0, 1000, (n_obs, 2))
adata.write_zarr(out)
print(out, adata)
