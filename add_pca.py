"""ADD_PCA step: fit PCA on a subset of cells (obs names), project all cells, add obsm['X_pca'].

usage: add_pca.py IN.zarr SUBSET.txt OUT --mode {symlink,icechunk,copy} [--n-comps 50]
"""
import argparse, warnings
import numpy as np, anndata as ad, zarr
from sklearn.decomposition import PCA

warnings.filterwarnings("ignore", message="Consolidated metadata")


def pca_subset(src, names, n_comps=50, block=50_000):
    g = zarr.open_group(src, mode="r")
    X = ad.io.sparse_dataset(g["X"])                       # row-sliceable, reads only what's asked
    obs_names = ad.io.read_elem(g["obs"]).index
    idx = np.sort(obs_names.get_indexer(names))
    if (idx < 0).any():
        raise KeyError(f"{(idx < 0).sum()} subset names not in obs_names")
    pca = PCA(n_comps, svd_solver="arpack", random_state=0).fit(X[idx])
    return np.vstack([pca.transform(X[i:i + block]) for i in range(0, X.shape[0], block)]).astype(np.float32)


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("src"); p.add_argument("subset"); p.add_argument("out")
    p.add_argument("--mode", choices=["symlink", "icechunk", "copy"], default="symlink")
    p.add_argument("--n-comps", type=int, default=50)
    a = p.parse_args()
    emb = pca_subset(a.src, open(a.subset).read().split(), a.n_comps)
    if a.mode == "symlink":
        import overlay; overlay.overlay(a.src, a.out, "X_pca", emb)
    elif a.mode == "icechunk":
        import icechunk_overlay; icechunk_overlay.overlay(a.src, a.out, "X_pca", emb)
    else:
        adata = ad.read_zarr(a.src); adata.obsm["X_pca"] = emb; adata.write_zarr(a.out)
