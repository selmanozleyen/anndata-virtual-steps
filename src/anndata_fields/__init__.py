"""AnnData field ids, steps that write only their declared fields, and the views that combine them. See docs/development.md.

A field id is anndata.acc's JSON form (A.to_json): ["obsm", "pca"], ["obs", "batch"], ["layers", None] for X, plus
["uns", <top-level key>]; tuples here, lists in JSON. Declarations come resolved from lib/AnnDataFields.groovy:
{name, params, field_params, reads: [field], writes: [{field, shape?}]}. Modules call this package through
`anndata-fields` (cli.py).
"""
import hashlib
from pathlib import Path
import anndata as ad
import fsspec
import pandas as pd
import zarr
from anndata.acc import A

ATTR = "anndata_output"
MAPS = ("obsm", "varm", "obsp", "varp", "layers", "uns")
X = ("layers", None)


def kwargs(decl):
    """The tool's keyword arguments: params, with field-valued ones as anndata.acc refs (A.obsm["pca"], A.X)."""
    return {k: A.from_json(v) if k in decl["field_params"] and v is not None else v for k, v in decl["params"].items()}


def keys(mapping):
    """Keys of an AnnData mapping; a lazily read `layers` also lists X as a None key."""
    return [k for k in mapping.keys() if k is not None]


def fields_of(adata):
    f = {X} if adata.X is not None else set()
    f |= {("obs", c) for c in adata.obs.columns} | {("var", c) for c in adata.var.columns}
    for s in MAPS:
        f |= {(s, k) for k in keys(getattr(adata, s))}
    return f


def get(adata, f):
    slot, key = f
    return adata.X if (slot, key) == X else getattr(adata, slot)[key]


def put(adata, f, value):
    slot, key = f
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
    keep = {tuple(f) for f in fields}
    maps = {s: {k: getattr(adata, s)[k] for k in keys(getattr(adata, s)) if (s, k) in keep} for s in MAPS}
    return ad.AnnData(X=adata.X if X in keep else None, **maps,
                      **{df: getattr(adata, df)[[c for c in getattr(adata, df).columns if (df, c) in keep]] for df in ("obs", "var")})


def open_refs(refs):
    """Read-only zarr store over a kerchunk reference file (VIRTUALCOMPOSE / VIRTUALCONCAT results)."""
    zarr.config.set({"array.rectilinear_chunks": True})  # VIRTUALCONCAT refs use rectilinear chunk grids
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
    if missing := [list(f) for f in only if tuple(f) not in fields_of(a)]:
        raise KeyError(f"required fields missing from {base} + {len(outputs)} outputs: {missing}")
    return select(a, only)


def check_writes(adata, decl):
    """The step's declared writes, after checking them against what it did to an AnnData holding only its reads."""
    reads = {tuple(f) for f in decl["reads"]}
    writes = {tuple(w["field"]): w.get("shape") for w in decl["writes"]}
    have = fields_of(adata)
    undeclared = [list(f) for f in sorted(have - reads - set(writes), key=str)]
    missing = [list(f) for f in writes if f not in have]
    if undeclared or missing:
        raise ValueError(f"{decl['name']}: undeclared writes {undeclared}, declared but not written {missing}")
    dims = {"n_obs": adata.n_obs, "n_vars": adata.n_vars}
    for f, shape in writes.items():
        got = get(adata, f).shape if shape else None
        if shape and (len(shape) != len(got) or any(d is not None and dims.get(d, d) != g for d, g in zip(shape, got))):
            raise ValueError(f"{decl['name']}: {list(f)} has shape {got}, declared {shape}")
    return sorted(writes, key=str)


def _new(out):
    if Path(out).exists():
        raise FileExistsError(f"{out} exists (an input has that name): give this step another ext.prefix")
    return out


def write_output(out, adata, decl):
    """Write a step's output: obs/var names only (annotations stay in the base) + the declared writes of `adata`
    (after the step ran on only its reads), as a zarr AnnData. Fails on an undeclared or missing write, or a shape
    mismatch."""
    _new(out)
    fields = check_writes(adata, decl)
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
    write_output(out, adata, decl)
    return result


def write_base(out, adata):
    """Write `adata` as a new base: annbatch's sharded layout (chunks and shards along obs only, which concat needs)."""
    from annbatch import write_sharded
    write_sharded(zarr.open_group(_new(out), mode="w"), adata)
    return out


def write_result(out, adata):
    """Write `adata` for people to use: plain anndata zarr (annbatch stores sparse indices in their smallest dtype,
    which stock anndata readers don't handle yet)."""
    adata.write_zarr(_new(out))
    return out
