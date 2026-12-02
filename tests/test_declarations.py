"""Module declarations vs what the tools (scanpy, squidpy) actually do, plus output stores, SELECT, compose and concat.

Each case runs the tool on an AnnData holding ONLY its declared reads (they suffice), checks it wrote exactly the
declared writes with the declared shapes, that each read is needed, and that obs/var never change (only SELECT does).
Declarations are resolved by lib/AnnDataFields.groovy (via tests/declarations.nf), as in a pipeline.
usage: uv run pytest
"""
import json
import os
import shutil
import subprocess
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import pytest
import scanpy as sc
import scipy.sparse as sp
import squidpy as sq
import zarr
from anndata.acc import A
from anndata_fields import (X, base_hash, check_writes, fields_of, kwargs, open_refs, open_view, read_lazy, select, step,
                            write_base, write_output, write_result)
from anndata_fields.compose import virtual_compose
from anndata_fields.concat import concat_array, virtual_concat
from anndata_fields.selection import sorted_names, write_selection
from anndata_fields.tools import filter_cells

ROOT = Path(__file__).resolve().parents[1]


TOOLS = {"scanpy/pca": sc.pp.pca, "scanpy/neighbors": sc.pp.neighbors, "scanpy/umap": sc.tl.umap,
         "scanpy/filtercells": filter_cells,
         "squidpy/spatialneighborsradius": sq.gr.spatial_neighbors_radius}
CASES = {  # scanpy v2-preset names
    "pca": ("scanpy/pca", {"n_comps": 20, "use": X, "mask": None, "out": ["obsm", "pca"]}),
    "pca_counts": ("scanpy/pca", {"n_comps": 10, "use": ["layers", "counts"], "mask": ["var", "highly_variable"], "out": ["obsm", "pca_counts"]}),
    "pca_default_n": ("scanpy/pca", {"n_comps": None, "use": X, "mask": None, "out": ["obsm", "pca50"]}),
    "neighbors": ("scanpy/neighbors", {"n_neighbors": 15, "use": ["obsm", "pca"], "out": ["obsp", "neighbors"]}),
    "neighbors_nn": ("scanpy/neighbors", {"n_neighbors": 10, "use": ["obsm", "pca"], "out": ["obsp", "nn"]}),
    "umap": ("scanpy/umap", {"use": ["obsp", "neighbors"], "rep": ["obsm", "pca"], "out": ["obsm", "umap"]}),
    "umap_nn": ("scanpy/umap", {"use": ["obsp", "nn"], "rep": ["obsm", "pca"], "out": ["obsm", "um"]}),
    "filter_genes": ("scanpy/filtercells", {"min_genes": 45, "min_counts": None, "use": X, "out": ["obs", "n_genes"]}),
    "filter_counts": ("scanpy/filtercells", {"min_genes": None, "min_counts": 150, "use": ["layers", "counts"], "out": ["obs", "n_counts"]}),
    "spatial": ("squidpy/spatialneighborsradius", {"spatial_key": "spatial", "library_key": None, "radius": 10.0, "key_added": "spatial"}),
    "spatial_batch": ("squidpy/spatialneighborsradius", {"spatial_key": "xy", "library_key": "batch", "radius": 20.0, "key_added": "rad"}),
}


def groovy(cases, tmp):
    """Run lib/AnnDataFields.groovy on cases ([kind, ...]) in one nextflow run; a result or {"error": message} each."""
    (tmp / "cases.json").write_text(json.dumps(cases))
    nf = os.environ.get("NF") or shutil.which("nextflow")
    subprocess.run([nf, "-q", "run", ROOT / "tests/declarations.nf", "-lib", ROOT / "lib", "--cases", tmp / "cases.json", "--out", tmp / "out.json"],
                   cwd=ROOT, check=True, capture_output=True)
    return json.loads((tmp / "out.json").read_text())


BAD = {  # declarations that must fail, not silently drop entries
    "out is not passed": ("scanpy/pca", {"n_comps": 20, "use": X, "mask": None}),
    "not a whole field": ("scanpy/pca", {"n_comps": 20, "use": X, "mask": None, "out": ["obsm", "pca", 0]}),
    "can't put key_added": ("squidpy/spatialneighborsradius", {"spatial_key": "spatial", "library_key": None, "radius": 10.0, "key_added": ["x"]}),
}


@pytest.fixture(scope="session")
def decls(tmp_path_factory):
    """Every case's declaration (and the BAD ones' errors), resolved by lib/AnnDataFields.groovy in one nextflow run."""
    cases = list(CASES.items()) + list(BAD.items())
    out = groovy([["decl", m, p] for _, (m, p) in cases], tmp_path_factory.mktemp("decls"))
    return {name: r for (name, _), r in zip(cases, out)}


@pytest.mark.parametrize("message", BAD)
def test_bad_declarations_fail(message, decls):
    assert message in decls[message].get("error", ""), decls[message]


def test_groovy_reads_what_python_reads(src, tmp_path):
    """lib/AnnDataFields.anndataMeta (zarr metadata only) sees the fields anndata sees."""
    base = write_base(f"{tmp_path}/base.zarr", src)
    assert {tuple(f) for f in groovy([["meta", base]], tmp_path)[0]} == fields_of(read_lazy(base))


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
    sc.pp.normalize_total(a)
    sc.pp.log1p(a)
    sc.pp.highly_variable_genes(a, n_top_genes=50, use=A.X)
    sc.pp.pca(a, n_comps=20, use=A.X, mask=None, out=A.obsm["pca"])
    sc.pp.neighbors(a, n_neighbors=15, use=A.obsm["pca"], out=A.obsp["neighbors"])
    sc.pp.neighbors(a, n_neighbors=10, use=A.obsm["pca"], out=A.obsp["nn"])
    return a


@pytest.fixture
def stores(decls, src, tmp_path):
    """A base (annbatch-sharded) + PCA and neighbors output stores."""
    base = write_base(f"{tmp_path}/base.zarr", select(src, [X, ("obs", "batch"), ("layers", "counts")]))
    outs = [f"{tmp_path}/pca.zarr", f"{tmp_path}/neighbors.zarr"]
    step(decls["pca"], base, [], outs[0], sc.pp.pca)
    step(decls["neighbors"], base, outs[:1], outs[1], sc.pp.neighbors)
    return base, outs


def run(name, decl, a, reads):
    a = select(a, reads).copy()
    TOOLS[CASES[name][0]](a, **kwargs(decl))
    return a


@pytest.mark.parametrize("name", CASES)
def test_declaration_matches_tool(name, decls, src):
    decl = decls[name]
    a = run(name, decl, src, decl["reads"])  # sufficient: runs on the declared reads alone
    check_writes(a, decl)                    # wrote exactly the declared writes, with the declared shapes
    assert a.obs_names.equals(src.obs_names) and a.var_names.equals(src.var_names), "only SELECT changes obs/var"
    for r in decl["reads"]:  # necessary: without it, the tool fails or touches undeclared fields
        fewer = [f for f in decl["reads"] if f != r]
        try:
            a = run(name, decl, src, fewer)
        except Exception:
            continue
        with pytest.raises(ValueError, match="undeclared writes"):
            check_writes(a, {**decl, "reads": fewer})


def test_sparse_matrices_usable(src, tmp_path):
    """Bases (annbatch: smallest index dtype) read back usable; the published file stores one index dtype."""
    b = ad.read_zarr(write_base(f"{tmp_path}/b.zarr", select(src, [X, ("obsp", "neighbors")])))
    assert b.X.indices.dtype == b.X.indptr.dtype and len(b.obsp["neighbors"].nonzero()[0]) == b.obsp["neighbors"].nnz
    r = write_result(f"{tmp_path}/r.zarr", b)
    g = zarr.open_group(r, mode="r")
    assert all(g[f"{m}/indices"].dtype == g[f"{m}/indptr"].dtype for m in ("X", "obsp/neighbors"))


def test_output_stores(stores, src):
    base, outs = stores
    alone = ad.read_zarr(outs[0])  # obs/var names + only what PCA wrote; annotations stay in the base
    assert fields_of(alone) == {("obsm", "pca"), ("varm", "pca"), ("uns", "pca")} and alone.obs_names.equals(src.obs_names)
    np.testing.assert_allclose(alone.obsm["pca"], src.obsm["pca"], rtol=1e-4, atol=1e-4)
    v = open_view(base, outs)
    assert abs(v.obsp["neighbors"].compute() - src.obsp["neighbors"]).max() < 1e-5 and ("obs", "batch") in fields_of(v)


def test_compose_refuses_other_bases_outputs(stores, src, tmp_path):
    base, outs = stores
    other = write_base(f"{tmp_path}/other.zarr", select(src[::-1], [X]))  # same cells, other order
    with pytest.raises(ValueError, match="was written for base"):
        virtual_compose(f"{tmp_path}/c.json", other, outs)


def test_compose_then_step(stores, decls, tmp_path):
    base, outs = stores
    vc = virtual_compose(f"{tmp_path}/composed.json", base, outs)  # one AnnData as kerchunk refs into base + outputs
    c, v = read_lazy(vc), open_view(base, outs)
    assert fields_of(c) == fields_of(v) and base_hash(c) == base_hash(v) and Path(vc).stat().st_size < 100_000
    u = f"{tmp_path}/umap.zarr"
    step(decls["umap"], vc, [], u, sc.tl.umap)  # UMAP on top of the composed store
    m = open_view(vc, [u])[:50].to_memory()
    assert m.obsm["umap"].shape == (50, 2) and m.uns["pca"]["variance"].shape == (20,)
    assert fields_of(ad.read_zarr(u)) == {("obsm", "umap"), ("uns", "umap")}


def test_filter_then_select(stores, decls, src, tmp_path):
    base, outs = stores
    kept = step(decls["filter_genes"], base, outs, f"{tmp_path}/filter.zarr", filter_cells)  # an ordinary step + names
    nb = write_selection(f"{tmp_path}/filtered.zarr", open_view(base, [*outs, f"{tmp_path}/filter.zarr"]), kept)
    f = ad.read_zarr(nb)
    assert 0 < f.n_obs < src.n_obs and ("obs", "n_genes") in fields_of(f) and ("obsp", "neighbors") in fields_of(f)
    np.testing.assert_array_equal(f.obsm["pca"], ad.read_zarr(outs[0])[f.obs_names].obsm["pca"])  # carried, rows cut
    names = list(src.obs_names[[5, 3, 3]])  # reorder + repeat
    r = ad.read_zarr(write_selection(f"{tmp_path}/rep.zarr", open_view(base, outs), names, make_unique=True))
    assert list(r.obs_names) == [names[0], names[1], names[1] + "-1"]
    with pytest.raises(ValueError, match="was written for base"):
        open_view(nb, outs)  # old outputs vs the new base


def test_sort(stores, tmp_path):
    base, outs = stores
    view = open_view(base, outs)
    s = ad.read_zarr(write_selection(f"{tmp_path}/sorted.zarr", view, sorted_names(view, ["batch"])))
    assert s.obs["batch"].is_monotonic_increasing and sorted(s.obs_names) == sorted(view.obs_names)
    np.testing.assert_array_equal(s.obsm["pca"], ad.read_zarr(outs[0])[s.obs_names].obsm["pca"])  # outputs carried along


@pytest.mark.parametrize(("error", "match", "call"), [
    (KeyError, "required fields missing", lambda d, b, o, t: open_view(b, [], only=d["umap"]["reads"])),
    (ValueError, "undeclared writes", lambda d, b, o, t: write_output(f"{t}/x.zarr", open_view(b, o).to_memory(), {**d["pca"], "writes": []})),
    (FileExistsError, "ext.prefix", lambda d, b, o, t: write_output(o[0], ad.read_zarr(o[0]), d["pca"])),
    (ValueError, "repeat", lambda d, b, o, t: write_selection(f"{t}/s.zarr", open_view(b, o), ["c3", "c3"])),
    (KeyError, "not in the base", lambda d, b, o, t: write_selection(f"{t}/s.zarr", open_view(b, o), ["nope"])),
    (ValueError, "no obs names", lambda d, b, o, t: write_selection(f"{t}/s.zarr", open_view(b, o), [])),
])
def test_errors(error, match, call, stores, decls, tmp_path):
    with pytest.raises(error, match=match):
        call(decls, *stores, tmp_path)


def test_virtual_concat(src, tmp_path):
    """VIRTUALCONCAT equals ad.concat (eager, and lazily across the boundary), categoricals included."""
    for i, h in enumerate([src[:180], src[180:]]):  # 300 cells -> two samples with distinct names, sharded bases
        h = h.copy()
        h.obs["sample"] = pd.Categorical([f"s{i}"] * h.n_obs)  # categories differ: merged and inlined
        h.obs["level"] = pd.Categorical([i + 1, i + 2] * (h.n_obs // 2))  # int categories, differing: merged, ints kept
        h.obs["grade"] = pd.Categorical(["lo", "hi"] * (h.n_obs // 2), categories=["lo", "hi"], ordered=True)  # same: referenced
        write_base(f"{tmp_path}/s{i}.zarr", select(h, [X, ("layers", "counts"), ("obs", "batch"), ("obs", "sample"), ("obs", "level"), ("obs", "grade"), ("obsm", "spatial")]))
    out = virtual_concat(f"{tmp_path}/concat.json", [f"{tmp_path}/s0.zarr", f"{tmp_path}/s1.zarr"], ids=["a", "b"])
    want = ad.concat([ad.read_zarr(f"{tmp_path}/s{i}.zarr") for i in (0, 1)], label="input_id", keys=["a", "b"])
    got = ad.read_zarr(open_refs(out))
    assert (got.X != want.X).nnz == 0 and (got.layers["counts"] != want.layers["counts"]).nnz == 0
    assert np.array_equal(got.obsm["spatial"], want.obsm["spatial"]) and got.obs_names.equals(want.obs_names)
    pd.testing.assert_frame_equal(got.obs, want.obs)  # categoricals like ad.concat: int categories stay ints, order kept
    assert got.obs["level"].cat.categories.dtype.kind == "i" and got.obs["grade"].cat.ordered
    lz = read_lazy(out)[170:190].to_memory()
    assert (lz.X != want[170:190].X).nnz == 0


@pytest.mark.parametrize("change", ["dense X", "categorical vs strings", "index name"])
def test_concat_refuses_different_layouts(change, src, tmp_path):
    parts = [src[:150].copy(), src[150:].copy()]
    for h in parts:
        h.obs["kind"] = pd.Categorical(["x"] * h.n_obs)
    if change == "dense X":
        parts[1].X = parts[1].X.toarray()
    elif change == "categorical vs strings":
        parts[1].obs["kind"] = parts[1].obs["kind"].astype(str)
    else:
        parts[1].obs.index.name = "cell_id"
    srcs = [write_base(f"{tmp_path}/p{i}.zarr", select(h, [X, ("obs", "kind")])) for i, h in enumerate(parts)]
    with pytest.raises(ValueError, match="stored differently|different name"):
        virtual_concat(f"{tmp_path}/c.json", srcs)


def test_concat_seams(tmp_path):
    """Sharded sources whose last inner chunk is partial (padded on disk) are re-encoded and inlined; column chunks refused."""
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
    zarr.create_array(f"{tmp_path}/cols", name="x", data=parts[0], chunks=(20, 2))
    with pytest.raises(ValueError, match="split a non-concat dim"):
        concat_array([tmp_path / "cols", tmp_path / "cols"], "x")
