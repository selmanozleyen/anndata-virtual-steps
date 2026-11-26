import sys, warnings
warnings.filterwarnings("ignore")
sys.path.insert(0, __file__.rsplit("/", 2)[0])
import anndata as ad, numpy as np
path, mode = sys.argv[1:3]
store = __import__("icechunk_overlay").read(path) if mode == "icechunk" else path
a = ad.read_zarr(store)
lz = ad.experimental.read_lazy(store)
print(f"CHECK {mode}: {a.shape}, obs={list(a.obs.columns)}, obsm={sorted(a.obsm)}, "
      f"X.sum={a.X.sum():.0f}, X_pca[0,:3]={np.round(a.obsm['X_pca'][0, :3], 3)}, lazy={lz.shape}")
