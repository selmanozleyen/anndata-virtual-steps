"""Fails if a module's declared reads/writes stop matching what scanpy actually does.

For each (module, params): run the scanpy function on an AnnData holding ONLY the declared reads
(sufficient), check new fields == declared writes (+ dtype/shape), check each required read is
needed (dropping it raises or causes an undeclared write), and shape changes iff `rebases`.
Then round-trip PCA -> NEIGHBORS -> UMAP through delta stores with the helper.
usage: uv run python check_declarations.py
"""
import tempfile, warnings
from importlib.metadata import version
from pathlib import Path
import numpy as np, pandas as pd, scipy.sparse as sp, anndata as ad, scanpy as sc
from fields import load, select, fields_of, get, write_delta, open_view, base_hash, _check
from run_scanpy import call
from virtual_compose import virtual_compose, read  # read = icechunk_overlay.read
from overlay import real_bytes

warnings.filterwarnings("ignore")
warnings.filterwarnings("error", category=FutureWarning)  # no deprecated scanpy API (attributed to the caller, so no module= filter)
MOD = Path(__file__).parent / "modules/scanpy"
PCA = {"n_comps": 20, "use": "X", "mask": None, "out": "obsm.X_pca"}
NEIGHBORS = {"n_neighbors": 15, "use": "obsm.X_pca", "out": "obsp.neighbors"}
UMAP = {"use": "obsp.neighbors", "rep": "obsm.X_pca", "out": "obsm.X_umap"}
CASES = [
    ("pca", PCA),
    ("pca", {"n_comps": 10, "use": "layers.counts", "mask": "var.highly_variable", "out": "obsm.pca"}),
    ("neighbors", NEIGHBORS),
    ("neighbors", {"n_neighbors": 10, "use": "obsm.X_pca", "out": "obsp.nn"}),
    ("umap", UMAP),
    ("umap", {"use": "obsp.nn", "rep": "obsm.X_pca", "out": "obsm.um"}),
    ("highly_variable_genes", {"n_top_genes": 50, "use": "X", "batch": None}),
    ("highly_variable_genes", {"n_top_genes": 50, "use": "X", "batch": "obs.batch"}),
    ("filter_cells", {"min_genes": 45, "min_counts": None, "out": "obs.n_genes"}),
    ("filter_cells", {"min_genes": None, "min_counts": 150, "out": "obs.n_counts"}),
]


def full():
    """One AnnData holding every input any case reads (300 x 200, so n_vars > 50 like real data)."""
    rng = np.random.default_rng(0)
    X = sp.random(300, 200, density=0.2, format="csr", dtype=np.float32, random_state=rng)
    X.data = (rng.poisson(3, X.nnz) + 1).astype(np.float32)
    a = ad.AnnData(X, obs=pd.DataFrame({"batch": rng.choice(["a", "b"], 300)}, index=[f"c{i}" for i in range(300)]),
                   var=pd.DataFrame(index=[f"g{i}" for i in range(200)]))
    a.layers["counts"] = a.X.copy()
    sc.pp.normalize_total(a); sc.pp.log1p(a)
    sc.pp.highly_variable_genes(a, n_top_genes=50, use="X")
    sc.pp.pca(a, **PCA)
    sc.pp.neighbors(a, **NEIGHBORS)
    sc.pp.neighbors(a, n_neighbors=10, use="obsm.X_pca", out="obsp.nn")
    return a


def run(name, decl, a, paths):
    a = select(a, paths).copy()
    before = fields_of(a)
    call(name, a, decl)
    return a, fields_of(a) - before


def check_case(name, params, src):
    decl = load(MOD / name / "meta.yml", params)
    reads, writes = decl["reads"], decl["writes"]
    a, new = run(name, decl, src, reads)  # sufficient: runs on the declared reads alone
    assert new == set(writes), f"{name} {params}: wrote {sorted(new)}, declared {sorted(writes)}"
    for p in writes:
        _check(p, get(a, p), writes[p], a.shape)
    assert (a.shape != src.shape) == decl["rebases"], f"{name}: shape {src.shape}->{a.shape}, rebases={decl['rebases']}"
    for r in reads:  # necessary: without it, fail or touch undeclared fields
        try:
            _, new = run(name, decl, src, set(reads) - {r})
        except Exception:
            continue
        assert new - set(writes), f"{name} {params}: ran fine without declared read {r}"
    print(f"ok {name:22} {params}\n   reads  {sorted(reads)}\n   writes {sorted(writes)}")


def check_roundtrip(src, tmp):
    base = f"{tmp}/base.zarr"
    select(src, ["X", "obs.batch", "layers.counts"]).write_zarr(base)
    deltas = []
    for name, params in [("pca", PCA), ("neighbors", NEIGHBORS), ("umap", UMAP)]:
        decl = load(MOD / name / "meta.yml", params)
        a = open_view(base, deltas, only=decl["reads"]).to_memory()
        before = fields_of(a); call(name, a, decl)
        deltas.append(write_delta(f"{tmp}/{name}.zarr", a, decl, before, by=f"scanpy.{name}"))
    v = open_view(base, deltas)
    assert {"obsm.X_pca", "obsm.X_umap", "obsp.neighbors", "uns.neighbors", "obs.batch"} <= fields_of(v)
    np.testing.assert_allclose(v.obsm["X_pca"].compute(), src.obsm["X_pca"], rtol=1e-4, atol=1e-4)
    assert abs(v.obsp["neighbors"].compute() - src.obsp["neighbors"]).max() < 1e-5
    vc = f"{tmp}/composed.icechunk"  # VIRTUAL_COMPOSE: same AnnData, chunks are refs into base + deltas
    virtual_compose(vc, base, deltas)
    c = ad.experimental.read_lazy(read(vc))
    assert fields_of(c) == fields_of(v) and base_hash(c) == base_hash(v), sorted(fields_of(c) ^ fields_of(v))
    np.testing.assert_array_equal(c.obsm["X_umap"].compute(), v.obsm["X_umap"].compute())
    assert real_bytes(vc) < 50_000, real_bytes(vc)
    m = v[:50].to_memory()
    assert m.obsm["X_umap"].shape == (50, 2) and m.uns["X_pca"]["variance"].shape == (20,)
    errs = []
    for f in [lambda: open_view(base, [], only=load(MOD / "umap/meta.yml", UMAP)["reads"]),     # missing fields
              lambda: open_view(f"{tmp}/other.zarr", deltas),                                     # other base
              lambda: write_delta(f"{tmp}/x.zarr", m, {**load(MOD / "pca/meta.yml", PCA), "writes": {}}, set(), "x"),
              lambda: load(MOD / "pca/meta.yml", {**PCA, "key_added": "pc"}),                     # undeclared param
              lambda: load(MOD / "pca/meta.yml", {"n_comps": 20, "use": "X", "mask": None}),     # implicit `out`
              lambda: load(MOD / "pca/meta.yml", {**PCA, "out": "obsm.X_pca.0"})]:               # not a whole field
        try:
            f(); errs.append(None)
        except Exception as e:
            errs.append(f"{type(e).__name__}: {e}")
    print("errors:", *errs, sep="\n   ")
    assert None not in errs



if __name__ == "__main__":
    print(f"scanpy {version('scanpy')}, anndata {version('anndata')}")
    src = full()
    for name, params in CASES:
        check_case(name, params, src)
    with tempfile.TemporaryDirectory() as tmp:
        select(src[:200], ["X"]).write_zarr(f"{tmp}/other.zarr")
        check_roundtrip(src, tmp)
    print("all declarations match scanpy")
