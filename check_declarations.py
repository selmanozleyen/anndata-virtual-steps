"""Fails if a module's declared reads/writes stop matching what the tool (scanpy, squidpy) actually does.

For each (module, params): run the scanpy function on an AnnData holding ONLY the declared reads
(sufficient), check new fields == declared writes (+ shape), check each required read is
needed (dropping it raises or causes an undeclared write), and obs_names/var_names change iff `reindexes` says so.
Then SCANPY_PCA -> SCANPY_NEIGHBORS as output stores, SCANPY_FILTER_CELLS rewriting them into a new base, VIRTUAL_COMPOSE,
and SCANPY_UMAP on top of the composed store.
usage: uv run python check_declarations.py
"""
import tempfile, warnings
from importlib.metadata import version
from pathlib import Path
import numpy as np, pandas as pd, scipy.sparse as sp, anndata as ad, scanpy as sc
from fields import load, select, fields_of, get, write_output, open_view, base_hash, read_lazy, _check
from run_step import MODULES as MOD, function, reindex, step
from virtual_compose import virtual_compose

warnings.filterwarnings("ignore")
warnings.filterwarnings("error", category=FutureWarning)  # no deprecated API in our calls (attributed to the caller, so no module= filter)
PCA = {"n_comps": 20, "use": "X", "mask": None, "out": "obsm.pca"}  # scanpy v2-preset names
NEIGHBORS = {"n_neighbors": 15, "use": "obsm.pca", "out": "obsp.neighbors"}
UMAP = {"use": "obsp.neighbors", "rep": "obsm.pca", "out": "obsm.umap"}
CASES = [
    ("scanpy/pca", PCA),
    ("scanpy/pca", {"n_comps": 10, "use": "layers.counts", "mask": "var.highly_variable", "out": "obsm.pca_counts"}),
    ("scanpy/neighbors", NEIGHBORS),
    ("scanpy/neighbors", {"n_neighbors": 10, "use": "obsm.pca", "out": "obsp.nn"}),
    ("scanpy/umap", UMAP),
    ("scanpy/umap", {"use": "obsp.nn", "rep": "obsm.pca", "out": "obsm.um"}),
    ("scanpy/highly_variable_genes", {"n_top_genes": 50, "use": "X", "batch": None}),
    ("scanpy/highly_variable_genes", {"n_top_genes": 50, "use": "X", "batch": "obs.batch"}),
    ("scanpy/filter_cells", {"min_genes": 45, "min_counts": None, "out": "obs.n_genes"}),
    ("scanpy/filter_cells", {"min_genes": None, "min_counts": 150, "out": "obs.n_counts"}),
    ("squidpy/spatial_neighbors_radius", {"spatial_key": "spatial", "library_key": None, "radius": 10.0, "key_added": "spatial"}),
    ("squidpy/spatial_neighbors_radius", {"spatial_key": "xy", "library_key": "batch", "radius": 20.0, "key_added": "rad"}),
]


def full():
    """One AnnData holding every input any case reads (300 x 200, so n_vars > 50 like real data)."""
    rng = np.random.default_rng(0)
    X = sp.random(300, 200, density=0.2, format="csr", dtype=np.float32, random_state=rng)
    X.data = (rng.poisson(3, X.nnz) + 1).astype(np.float32)
    obs = pd.DataFrame({"batch": pd.Categorical(rng.choice(["a", "b"], 300))}, index=[f"c{i}" for i in range(300)])
    a = ad.AnnData(X, obs=obs, var=pd.DataFrame(index=[f"g{i}" for i in range(200)]))
    a.obsm["spatial"] = rng.uniform(0, 100, (300, 2))
    a.obsm["xy"] = a.obsm["spatial"] * 2
    a.layers["counts"] = a.X.copy()
    sc.pp.normalize_total(a); sc.pp.log1p(a)
    sc.pp.highly_variable_genes(a, n_top_genes=50, use="X")
    sc.pp.pca(a, **PCA)
    sc.pp.neighbors(a, **NEIGHBORS)
    sc.pp.neighbors(a, n_neighbors=10, use="obsm.pca", out="obsp.nn")
    return a


def run(name, decl, a, paths):
    a = select(a, paths).copy()
    before = fields_of(a)
    function(name)(a, **decl["params"])
    return a, fields_of(a) - before


def check_case(name, params, src):
    decl = load(MOD / name / "meta.yml", params)
    reads, writes = decl["reads"], decl["writes"]
    a, new = run(name, decl, src, reads)  # sufficient: runs on the declared reads alone
    assert new == set(writes), f"{name} {params}: wrote {sorted(new)}, declared {sorted(writes)}"
    for p in writes:
        _check(p, get(a, p), writes[p], a.shape)
    changed = [ax for ax in ("obs", "var") if not getattr(a, f"{ax}_names").equals(getattr(src, f"{ax}_names"))]
    assert changed == decl["reindexes"], f"{name}: {changed} index changed, reindexes={decl['reindexes']}"
    for r in reads:  # necessary: without it, fail or touch undeclared fields
        try:
            _, new = run(name, decl, src, set(reads) - {r})
        except Exception:
            continue
        assert new - set(writes), f"{name} {params}: ran fine without declared read {r}"
    print(f"ok {name:30} {params}\n   reads  {sorted(reads)}\n   writes {sorted(writes)}")


def check_roundtrip(src, tmp):
    base = f"{tmp}/base.zarr"
    select(src, ["X", "obs.batch", "layers.counts"]).write_zarr(base)
    outs = [step("scanpy/pca", PCA, base, [], f"{tmp}/pca.zarr")]
    outs.append(step("scanpy/neighbors", NEIGHBORS, base, outs, f"{tmp}/neighbors.zarr"))
    alone = ad.read_zarr(outs[0])  # self-sufficient: base annotations + only what PCA wrote
    assert fields_of(alone) == {"obs.batch", "obsm.pca", "varm.pca", "uns.pca"} and alone.shape == src.shape, fields_of(alone)
    np.testing.assert_allclose(alone.obsm["pca"], src.obsm["pca"], rtol=1e-4, atol=1e-4)
    v = open_view(base, outs)
    assert abs(v.obsp["neighbors"].compute() - src.obsp["neighbors"]).max() < 1e-5
    vc = f"{tmp}/composed.json"  # VIRTUAL_COMPOSE: one AnnData as kerchunk refs into base + outputs
    virtual_compose(vc, base, outs)
    c = read_lazy(vc)
    assert fields_of(c) == fields_of(v) and base_hash(c) == base_hash(v), sorted(fields_of(c) ^ fields_of(v))
    assert Path(vc).stat().st_size < 100_000, Path(vc).stat().st_size  # references only
    assert c.uns["pca"]["params"] == v.uns["pca"]["params"] and c.uns["neighbors"]["params"] == v.uns["neighbors"]["params"]
    FILTER = {"min_genes": 45, "min_counts": None, "out": "obs.n_genes"}  # reindexes obs: base + outputs rewritten as a new base
    nb = reindex("scanpy/filter_cells", FILTER, base, outs, f"{tmp}/filtered.zarr")
    f = ad.read_zarr(nb)
    assert 0 < f.n_obs < src.n_obs and fields_of(f) == fields_of(v) | {"obs.n_genes"}, (f.shape, fields_of(f) ^ fields_of(v))
    np.testing.assert_array_equal(f.obsm["pca"], alone[f.obs_names].obsm["pca"])  # earlier outputs carried, rows cut
    u = step("scanpy/umap", UMAP, vc, [], f"{tmp}/umap.zarr")  # UMAP on top of the composed store
    m = open_view(vc, [u])[:50].to_memory()
    assert m.obsm["umap"].shape == (50, 2) and m.uns["pca"]["variance"].shape == (20,) and "obsp.neighbors" in fields_of(m)
    assert fields_of(ad.read_zarr(u)) == {"obs.batch", "obsm.umap", "uns.umap"}
    print("errors:")
    for want, f in [
        (KeyError, lambda: open_view(base, [], only=load(MOD / "scanpy/umap/meta.yml", UMAP)["reads"])),  # missing fields
        (ValueError, lambda: open_view(f"{tmp}/other.zarr", outs)),                                 # other base
        (ValueError, lambda: write_output(f"{tmp}/x.zarr", m, {**load(MOD / "scanpy/pca/meta.yml", PCA), "writes": {}}, set(), base)),
        (ValueError, lambda: load(MOD / "scanpy/pca/meta.yml", {**PCA, "key_added": "pc"})),               # undeclared param
        (ValueError, lambda: load(MOD / "scanpy/pca/meta.yml", {"n_comps": 20, "use": "X", "mask": None})),  # implicit `out`
        (ValueError, lambda: load(MOD / "scanpy/pca/meta.yml", {**PCA, "out": "obsm.pca.0"})),             # not a whole field
        (ValueError, lambda: step("scanpy/filter_cells", FILTER, base, [], f"{tmp}/fc.zarr")),        # reindexes: use reindex()
        (ValueError, lambda: reindex("scanpy/pca", PCA, base, [], f"{tmp}/pc.zarr")),                  # keeps the index: use step()
        (ValueError, lambda: open_view(nb, outs)),                                                   # old outputs vs the new base
    ]:
        try:
            f()
        except want as e:
            print(f"   {type(e).__name__}: {e}")
        else:
            raise AssertionError(f"expected {want.__name__}")



if __name__ == "__main__":
    print(f"scanpy {version('scanpy')}, anndata {version('anndata')}")
    src = full()
    for name, params in CASES:
        check_case(name, params, src)
    with tempfile.TemporaryDirectory() as tmp:
        select(src[:200], ["X"]).write_zarr(f"{tmp}/other.zarr")
        check_roundtrip(src, tmp)
    print("all declarations match the tools")
