"""AnnData field ids, steps that write only their declared fields, and the views that combine them. See README.md.

A field id is anndata.acc's JSON form (A.to_json): ["obsm", "pca"], ["obs", "batch"], ["layers", None] for X, plus
["uns", <top-level key>]; tuples here, lists in JSON. Declarations come resolved from the nf-anndata plugin
(`declaration(moduleDir, args)`): {name, params, field_params, reads: [field], writes: [{field, shape?}]}.
"""
import hashlib
from pathlib import Path
import anndata as ad, fsspec, pandas as pd, zarr
from anndata.acc import A

ATTR = "anndata_output"
MAPS = ("obsm", "varm", "obsp", "varp", "layers", "uns")
X = ("layers", None)


def field(f):
    """A field id -> tuple: [slot, key] with a string key, or [layers, null] for X."""
    f = tuple(f)
    if f != X and not (len(f) == 2 and f[0] in ("obs", "var", *MAPS) and isinstance(f[1], str)):
        raise ValueError(f"{list(f)} is not a whole field: [slot, key], or [layers, null] for X")
    return f


def kwargs(decl):
    """The tool's keyword arguments: params, with field-valued ones as anndata.acc refs (A.obsm["pca"], A.X)."""
    return {k: A.from_json(v) if k in decl["field_params"] and v is not None else v for k, v in decl["params"].items()}


def fields_of(adata):
    f = {X} if adata.X is not None else set()
    f |= {("obs", c) for c in adata.obs.columns} | {("var", c) for c in adata.var.columns}
    for s in MAPS:
        f |= {(s, k) for k in getattr(adata, s).keys() if k is not None}  # lazy layers lists a None key
    return f


def get(adata, f):
    slot, key = field(f)
    return adata.X if (slot, key) == X else getattr(adata, slot)[key]


def put(adata, f, value):
    slot, key = field(f)
    if (slot, key) == X:
        adata.X = value
    else:
        getattr(adata, slot)[key] = value


def base_hash(adata):
    """Hash of obs_names + var_names: outputs only combine with the base they were written for."""
    h = hashlib.sha256()
    for names in (adata.obs_names, adata.var_names):
        h.update("\0".join(map(str, names)).encode() + b"\1")
    return h.hexdigest()[:16]


def select(adata, fields):
    """New AnnData (lazy or not) holding only `fields`; obs/var names and shape kept."""
    keep = {field(f) for f in fields}
    cols = lambda s: [c for c in getattr(adata, s).columns if (s, c) in keep]
    maps = {s: {k: v for k, v in getattr(adata, s).items() if k is not None and (s, k) in keep} for s in MAPS}
    return ad.AnnData(X=adata.X if X in keep else None, obs=adata.obs[cols("obs")],
                      var=adata.var[cols("var")], **maps)


def open_refs(refs):
    """Read-only zarr store over a kerchunk reference file (VIRTUAL_COMPOSE / VIRTUAL_CONCAT results)."""
    zarr.config.set({"array.rectilinear_chunks": True})  # VIRTUAL_CONCAT refs use rectilinear chunk grids
    fs = fsspec.filesystem("reference", fo=str(Path(refs).resolve()), remote_protocol="file", asynchronous=True)
    return zarr.storage.FsspecStore(fs, read_only=True)


def read_lazy(base):
    """read_lazy of a .zarr/.h5ad path, or of a kerchunk reference file (.json)."""
    return ad.experimental.read_lazy(open_refs(base) if str(base).endswith(".json") else base)


def open_view(base, outputs=(), only=None):
    """read_lazy(base) + the fields earlier steps' outputs provide. With `only` (a decl's reads): fail if one is
    missing, and keep only those."""
    a = read_lazy(base)
    h = base_hash(a)
    for out in outputs:
        meta = zarr.open_group(out, mode="r").attrs[ATTR]
        if meta["base"] != h:
            raise ValueError(f"output {out} was written for base {meta['base']}, this base is {h} ({base})")
        o = ad.experimental.read_lazy(out)
        for f in meta["fields"]:
            put(a, f, get(o, f))
    if only is None:
        return a
    if missing := [list(f) for f in only if field(f) not in fields_of(a)]:
        raise KeyError(f"required fields missing from {base} + {len(outputs)} outputs: {missing}")
    return select(a, only)


def _writes(adata, decl):
    """The step's declared writes, after checking them against what it did to an AnnData holding only its reads."""
    reads = {field(f) for f in decl["reads"]}
    writes = {field(w["field"]): w.get("shape") for w in decl["writes"]}
    have = fields_of(adata)
    undeclared = [list(f) for f in sorted(have - reads - set(writes), key=str)]
    missing = [list(f) for f in writes if f not in have]
    if undeclared or missing:
        raise ValueError(f"{decl['name']}: undeclared writes {undeclared}, declared but not written {missing}")
    dims = {"n_obs": adata.n_obs, "n_vars": adata.n_vars}
    for f, shape in writes.items():
        if shape and any(d is not None and dims.get(d, d) != g for d, g in zip(shape, get(adata, f).shape, strict=True)):
            raise ValueError(f"{decl['name']}: {list(f)} has shape {get(adata, f).shape}, declared {shape}")
    return sorted(writes, key=str)


def write_output(out, adata, decl):
    """Write a step's output: obs/var names only (annotations stay in the base) + the declared writes of `adata`
    (after the step ran on only its reads), as a zarr AnnData. Fails on an undeclared or missing write, or a shape
    mismatch."""
    if Path(out).exists():
        raise FileExistsError(f"{out} exists (an input output store has that name): give this step its own ext.prefix")
    fields = _writes(adata, decl)
    o = ad.AnnData(obs=pd.DataFrame(index=adata.obs_names), var=pd.DataFrame(index=adata.var_names))
    for f in fields:
        put(o, f, get(adata, f))
    o.write_zarr(out)
    zarr.open_group(out, mode="r+").attrs[ATTR] = {
        "fields": [list(f) for f in fields], "base": base_hash(adata), "params": decl["params"]}  # params: provenance
    return out


def step(decl, base, outputs, out, tool):
    """Run `tool(adata, **kwargs)` on an AnnData holding only the declared reads of base + outputs, then write the
    output store `out`. Returns the tool's result."""
    adata = open_view(base, outputs, only=decl["reads"]).to_memory()
    result = tool(adata, **kwargs(decl))
    Path(out).parent.mkdir(exist_ok=True)
    write_output(out, adata, decl)
    return result


def filter_cells(adata, out, **kw):
    """sc.pp.filter_cells as a step: per-cell numbers to `out`, nothing subset; returns the obs names kept."""
    import scanpy as sc
    mask, counts = sc.pp.filter_cells(adata, out=True, **kw)
    put(adata, A.to_json(out), counts)
    return list(adata.obs_names[mask])
