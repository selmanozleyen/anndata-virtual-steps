"""Module declarations vs what the tools (scanpy, squidpy) actually do, plus output stores, SELECT, compose and concat.

Each case runs the tool on an AnnData holding ONLY its declared reads (they suffice), checks it wrote exactly the
declared writes with the declared shapes, that each read is needed, and that obs/var never change (only SELECT does).
Declarations are resolved by the nf-anndata plugin (dev/declarations.nf), like in the pipeline.
usage: uv run pytest
"""
import json, os, subprocess
from pathlib import Path
import numpy as np, pandas as pd, scipy.sparse as sp, anndata as ad, scanpy as sc, squidpy as sq, pytest, zarr
from anndata.acc import A
from anndata_fields import (X, _writes, base_hash, fields_of, filter_cells, kwargs, open_refs, open_view, read_lazy,
                            select, step, write_output)
from anndata_select import write_selection  # bin/anndata_select.py
from virtual_compose import virtual_compose
from virtual_concat import concat_array, virtual_concat

ROOT = Path(__file__).resolve().parents[1]
TOOLS = {"scanpy/pca": sc.pp.pca, "scanpy/neighbors": sc.pp.neighbors, "scanpy/umap": sc.tl.umap,
         "scanpy/highly_variable_genes": sc.pp.highly_variable_genes, "scanpy/filter_cells": filter_cells,
         "squidpy/spatial_neighbors_radius": sq.gr.spatial_neighbors_radius}
CASES = {  # scanpy v2-preset names
    "pca": ("scanpy/pca", {"n_comps": 20, "use": X, "mask": None, "out": ["obsm", "pca"]}),
    "pca_counts": ("scanpy/pca", {"n_comps": 10, "use": ["layers", "counts"], "mask": ["var", "highly_variable"], "out": ["obsm", "pca_counts"]}),
    "pca_default_n": ("scanpy/pca", {"n_comps": None, "use": X, "mask": None, "out": ["obsm", "pca50"]}),
    "neighbors": ("scanpy/neighbors", {"n_neighbors": 15, "use": ["obsm", "pca"], "out": ["obsp", "neighbors"]}),
    "neighbors_nn": ("scanpy/neighbors", {"n_neighbors": 10, "use": ["obsm", "pca"], "out": ["obsp", "nn"]}),
    "umap": ("scanpy/umap", {"use": ["obsp", "neighbors"], "rep": ["obsm", "pca"], "out": ["obsm", "umap"]}),
    "umap_nn": ("scanpy/umap", {"use": ["obsp", "nn"], "rep": ["obsm", "pca"], "out": ["obsm", "um"]}),
    "hvg": ("scanpy/highly_variable_genes", {"n_top_genes": 50, "use": X, "batch": None}),
    "hvg_batch": ("scanpy/highly_variable_genes", {"n_top_genes": 50, "use": X, "batch": ["obs", "batch"]}),
    "filter_genes": ("scanpy/filter_cells", {"min_genes": 45, "min_counts": None, "out": ["obs", "n_genes"]}),
    "filter_counts": ("scanpy/filter_cells", {"min_genes": None, "min_counts": 150, "out": ["obs", "n_counts"]}),
    "spatial": ("squidpy/spatial_neighbors_radius", {"spatial_key": "spatial", "library_key": None, "radius": 10.0, "key_added": "spatial"}),
    "spatial_batch": ("squidpy/spatial_neighbors_radius", {"spatial_key": "xy", "library_key": "batch", "radius": 20.0, "key_added": "rad"}),
}


@pytest.fixture(scope="session")
def decls(tmp_path_factory):
    """Every case's declaration, resolved by the plugin in one nextflow run."""
    tmp = tmp_path_factory.mktemp("decls")
    (tmp / "cases.json").write_text(json.dumps(list(CASES.values())))
    nf = os.environ.get("NF", str(Path.home() / ".local/bin/nextflow"))
    subprocess.run([nf, "-q", "run", ROOT / "dev/declarations.nf", "--cases", tmp / "cases.json", "--out", tmp / "decls.json"],
                   cwd=ROOT, check=True, capture_output=True)
    return dict(zip(CASES, json.loads((tmp / "decls.json").read_text())))


@pytest.fixture(scope="session")
def src():
    """One AnnData holding every input any case reads (300 x 200, so n_vars > 50 like real data)."""
    rng = np.random.default_rng(0)
    m = sp.random(300, 200, density=0.2, format="csr", dtype=np.float32, random_state=rng)
    m.data = (rng.poisson(3, m.nnz) + 1).astype(np.float32)
    obs = pd.DataFrame({"batch": pd.Categorical(rng.choice(["a", "b"], 300))}, index=[f"c{i}" for i in range(300)])
    a = ad.AnnData(m, obs=obs, var=pd.DataFrame(index=[f"g{i}" for i in range(200)]))
    a.obsm["spatial"] = rng.uniform(0, 100, (300, 2))
    a.obsm["xy"] = a.obsm["spatial"] * 2
    a.layers["counts"] = a.X.copy()
    sc.pp.normalize_total(a); sc.pp.log1p(a)
    sc.pp.highly_variable_genes(a, n_top_genes=50, use=A.X)
    sc.pp.pca(a, n_comps=20, use=A.X, mask=None, out=A.obsm["pca"])
    sc.pp.neighbors(a, n_neighbors=15, use=A.obsm["pca"], out=A.obsp["neighbors"])
    sc.pp.neighbors(a, n_neighbors=10, use=A.obsm["pca"], out=A.obsp["nn"])
    return a


def run(name, decl, a, reads):
    a = select(a, reads).copy()
    TOOLS[CASES[name][0]](a, **kwargs(decl))
    return a


@pytest.mark.parametrize("name", CASES)
def test_declaration_matches_tool(name, decls, src):
    decl = decls[name]
    a = run(name, decl, src, decl["reads"])  # sufficient: runs on the declared reads alone
    _writes(a, decl)                         # wrote exactly the declared writes, with the declared shapes
    assert a.obs_names.equals(src.obs_names) and a.var_names.equals(src.var_names), "only SELECT changes obs/var"
    for r in decl["reads"]:  # necessary: without it, the tool fails or touches undeclared fields
        fewer = [f for f in decl["reads"] if f != r]
        try:
            a = run(name, decl, src, fewer)
        except Exception:
            continue
        with pytest.raises(ValueError, match="undeclared writes"):
            _writes(a, {**decl, "reads": fewer})


def test_outputs_select_compose(decls, src, tmp_path):
    base = str(tmp_path / "base.zarr")
    select(src, [X, ("obs", "batch"), ("layers", "counts")]).write_zarr(base)
    outs = [f"{tmp_path}/pca.zarr", f"{tmp_path}/neighbors.zarr"]
    step(decls["pca"], base, [], outs[0], sc.pp.pca)
    step(decls["neighbors"], base, outs[:1], outs[1], sc.pp.neighbors)
    alone = ad.read_zarr(outs[0])  # obs/var names + only what PCA wrote; annotations stay in the base
    assert fields_of(alone) == {("obsm", "pca"), ("varm", "pca"), ("uns", "pca")} and alone.shape == src.shape
    assert alone.obs_names.equals(src.obs_names) and alone.var_names.equals(src.var_names)
    np.testing.assert_allclose(alone.obsm["pca"], src.obsm["pca"], rtol=1e-4, atol=1e-4)
    v = open_view(base, outs)
    assert abs(v.obsp["neighbors"].compute() - src.obsp["neighbors"]).max() < 1e-5

    vc = f"{tmp_path}/composed.json"  # VIRTUAL_COMPOSE: one AnnData as kerchunk refs into base + outputs
    virtual_compose(vc, base, outs)
    c = read_lazy(vc)
    assert fields_of(c) == fields_of(v) and base_hash(c) == base_hash(v)
    assert Path(vc).stat().st_size < 100_000  # references only
    assert c.uns["pca"]["params"] == v.uns["pca"]["params"]

    kept = step(decls["filter_genes"], base, outs, f"{tmp_path}/filter.zarr", filter_cells)  # an ordinary step + names
    nb = write_selection(f"{tmp_path}/filtered.zarr", open_view(base, [*outs, f"{tmp_path}/filter.zarr"]), kept)  # SELECT
    f = ad.read_zarr(nb)
    assert 0 < f.n_obs < src.n_obs and fields_of(f) == fields_of(v) | {("obs", "n_genes")}
    np.testing.assert_array_equal(f.obsm["pca"], alone[f.obs_names].obsm["pca"])  # earlier outputs carried, rows cut
    names = list(src.obs_names[[5, 3, 3]])  # reorder + repeat
    r = ad.read_zarr(write_selection(f"{tmp_path}/rep.zarr", open_view(base, outs), names, make_unique=True))
    assert list(r.obs_names) == [names[0], names[1], names[1] + "-1"] and np.array_equal(r.obsm["pca"], alone[names].obsm["pca"])

    u = f"{tmp_path}/umap.zarr"
    step(decls["umap"], vc, [], u, sc.tl.umap)  # UMAP on top of the composed store
    m = open_view(vc, [u])[:50].to_memory()
    assert m.obsm["umap"].shape == (50, 2) and m.uns["pca"]["variance"].shape == (20,) and ("obsp", "neighbors") in fields_of(m)
    assert fields_of(ad.read_zarr(u)) == {("obsm", "umap"), ("uns", "umap")}

    select(src[:200], [X]).write_zarr(f"{tmp_path}/other.zarr")
    for want, match, fn in [
        (KeyError, "required fields missing", lambda: open_view(base, [], only=decls["umap"]["reads"])),
        (ValueError, "was written for base", lambda: open_view(f"{tmp_path}/other.zarr", outs)),
        (ValueError, "was written for base", lambda: open_view(nb, outs)),  # old outputs vs the new base
        (ValueError, "undeclared writes", lambda: write_output(f"{tmp_path}/x.zarr", m, {**decls["pca"], "writes": []})),
        (FileExistsError, "ext.prefix", lambda: write_output(outs[0], alone, decls["pca"])),
        (ValueError, "repeat", lambda: write_selection(f"{tmp_path}/d.zarr", open_view(base, outs), names)),
        (KeyError, "not in the base", lambda: write_selection(f"{tmp_path}/k.zarr", open_view(base, outs), ["nope"])),
        (ValueError, "no obs names", lambda: write_selection(f"{tmp_path}/e.zarr", open_view(base, outs), [])),
    ]:
        with pytest.raises(want, match=match):
            fn()


def test_virtual_concat(src, tmp_path):
    """VIRTUAL_CONCAT equals ad.concat (eager, and lazily across the boundary); seams with partial chunks are exact."""
    for i, h in enumerate([src[:180], src[180:]]):  # 300 cells -> two samples with distinct names
        h = h.copy(); h.obs["sample"] = pd.Categorical([f"s{i}"] * h.n_obs)  # categories differ: merged and inlined
        select(h, [X, ("layers", "counts"), ("obs", "batch"), ("obs", "sample"), ("obsm", "spatial")]).write_zarr(f"{tmp_path}/s{i}.zarr")
    out = virtual_concat(f"{tmp_path}/concat.json", [f"{tmp_path}/s0.zarr", f"{tmp_path}/s1.zarr"])
    want = ad.concat([ad.read_zarr(f"{tmp_path}/s{i}.zarr") for i in (0, 1)])
    got = ad.read_zarr(open_refs(out))
    assert (got.X != want.X).nnz == 0 and (got.layers["counts"] != want.layers["counts"]).nnz == 0
    assert np.array_equal(got.obsm["spatial"], want.obsm["spatial"]) and got.obs_names.equals(want.obs_names)
    assert list(got.obs["sample"].astype(str)) == list(want.obs["sample"].astype(str)) and list(got.obs.columns) == ["batch", "sample"]
    lz = read_lazy(out)[170:190].to_memory()
    assert (lz.X != want[170:190].X).nnz == 0
    assert fields_of(read_lazy(out)) == {X, ("layers", "counts"), ("obs", "batch"), ("obs", "sample"), ("obsm", "spatial")}
    # seams: sharded sources whose last inner chunk is partial (padded on disk) are re-encoded and inlined
    rng = np.random.default_rng(1)
    parts = [rng.random((n, 3), dtype=np.float32) for n in (95, 70, 41)]
    for i, x in enumerate(parts):
        zarr.create_array(f"{tmp_path}/seam{i}", name="x", data=x, shards=(60, 3), chunks=(20, 3))
    refs = concat_array([tmp_path / f"seam{i}" for i in range(3)], "x")
    assert sum(isinstance(v, str) and v.startswith("base64:") for v in refs.values()) == 3, "one re-encoded seam per source"
    (tmp_path / "seam.json").write_text(json.dumps({"version": 1, "refs": {"zarr.json": json.dumps({"zarr_format": 3, "node_type": "group"})} | refs}))
    x = zarr.open_group(open_refs(tmp_path / "seam.json"), mode="r")["x"]
    assert x.read_chunk_sizes[0] == (20, 20, 20, 20, 15, 20, 20, 20, 10, 20, 20, 1)
    np.testing.assert_array_equal(x[:], np.concatenate(parts))
