"""Compare full write_zarr copy vs symlink overlay vs Icechunk virtual refs.

usage: bench.py data/input.zarr data/subset.txt  -> prints a markdown table
"""
import hashlib, os, shutil, sys, time, warnings
import numpy as np, anndata as ad
import overlay, icechunk_overlay
from add_pca import pca_subset

warnings.filterwarnings("ignore")
src, subset = sys.argv[1:3]
work = "data/bench"; shutil.rmtree(work, ignore_errors=True); os.makedirs(work)


def tree_hash(p):
    h = hashlib.sha256()
    for d, ds, fs in sorted(os.walk(p)):
        for f in sorted(fs):
            h.update(f.encode()); h.update(open(os.path.join(d, f), "rb").read())
    return h.hexdigest()


def full_copy(src, out, key, val):
    a = ad.read_zarr(src); a.obsm[key] = val; a.write_zarr(out)


before = tree_hash(src)
ref = ad.read_zarr(src)
emb = pca_subset(src, open(subset).read().split())

methods = {
    "full copy (`write_zarr`)": (full_copy, lambda o: o),
    "symlink overlay": (overlay.overlay, lambda o: o),
    "Icechunk virtual refs": (icechunk_overlay.overlay, icechunk_overlay.read),
}
rows = []
for name, (write, opener) in methods.items():
    out = f"{work}/{name.split()[0]}.zarr"
    t = time.perf_counter(); write(src, out, "X_pca", emb); dt = time.perf_counter() - t
    a = ad.read_zarr(opener(out))
    eq = ((a.X != ref.X).nnz == 0 and a.obs.equals(ref.obs) and a.var.equals(ref.var)
          and np.array_equal(a.obsm["X_umap_old"], ref.obsm["X_umap_old"]) and a.uns == ref.uns
          and np.array_equal(a.obsm["X_pca"], emb))
    try:
        lz = ad.experimental.read_lazy(opener(out))
        rows_x = lz.X[150_000:150_100].compute()          # partial (sub-shard) read of sparse X
        lazy = (np.array_equal(np.asarray(lz.obsm["X_pca"][:100]), emb[:100])
                and (rows_x != ref.X[150_000:150_100]).nnz == 0 and lz.obs["cell_type"].values.tolist() == ref.obs["cell_type"].tolist())
    except Exception as e:
        lazy = f"fails: {type(e).__name__}"
    rows.append((name, overlay.real_bytes(out), dt, eq, lazy))

assert tree_hash(src) == before, "input store was modified!"
in_bytes = overlay.real_bytes(src)
print(f"input: {ref.n_obs} x {ref.n_vars}, X nnz={ref.X.nnz}, {in_bytes/1e6:.1f} MB on disk; "
      f"X_pca alone ({emb.nbytes/1e6:.1f} MB raw). Input unchanged after all runs: yes\n")
print("| method | bytes written | % of full copy | time | `read_zarr` identical + X_pca | `read_lazy` (X rows, obs, X_pca) |")
print("|---|---|---|---|---|---|")
full = rows[0][1]
for name, b, dt, eq, lazy in rows:
    print(f"| {name} | {b/1e6:.1f} MB | {100*b/full:.0f}% | {dt:.1f} s | {eq} | {lazy} |")
