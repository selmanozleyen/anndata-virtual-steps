"""Virtualize .zarr and .h5ad AnnData into Icechunk (+ new obsm) and check it reads back identical."""
import os, shutil, sys, time, warnings
import numpy as np, anndata as ad
import icechunk_overlay as ic
from overlay import real_bytes

warnings.filterwarnings("ignore")
ref = ad.read_zarr("data/input.zarr")
emb = np.random.default_rng(0).standard_normal((ref.n_obs, 50)).astype(np.float32)
print("| source | source size | repo bytes written (X_pca ≈ 37 MB of it) | time | `read_zarr` identical + new obsm | `read_lazy` (X rows, obs) |\n|---|---|---|---|---|---|")
for src in sys.argv[1:]:
    out = f"data/virt_{src.split('/')[-1]}.ic"; shutil.rmtree(out, ignore_errors=True)
    t = time.perf_counter(); ic.overlay(src, out, "X_pca", emb); dt = time.perf_counter() - t
    a = ad.read_zarr(ic.read(out))
    eq = ((a.X != ref.X).nnz == 0 and (a.layers["log1p"] != ref.layers["log1p"]).nnz == 0
          and a.obs.equals(ref.obs) and a.var.equals(ref.var) and a.uns == ref.uns
          and np.array_equal(a.obsm["X_umap_old"], ref.obsm["X_umap_old"]) and np.array_equal(a.obsm["X_pca"], emb))
    lz = ad.experimental.read_lazy(ic.read(out))
    lazy = ((lz.X[150_000:150_100].compute() != ref.X[150_000:150_100]).nnz == 0
            and lz.obs["cell_type"].values.tolist() == ref.obs["cell_type"].tolist())
    print(f"| `{src}` | {(real_bytes(src) if src.endswith('.zarr') else os.path.getsize(src))/1e6:.0f} MB | "
          f"{real_bytes(out)/1e6:.1f} MB | {dt:.1f} s | {eq} | {lazy} |")
