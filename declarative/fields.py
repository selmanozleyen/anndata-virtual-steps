"""Declared AnnData fields for pipeline steps, and steps that write only their outputs.

A step reads a **base** AnnData plus earlier steps' **outputs** and writes its own output: a self-sufficient zarr
AnnData with the base's annotations (obs/var, so names and shape) and only the fields the step wrote, e.g.
obsm.pca + varm.pca + uns.pca. Root attr `anndata_output` lists those fields and the base they belong to.

Field = anndata accessor string, parsed by anndata itself (`anndata.acc.A.resolve`): `X`,
`layers.k`, `obs.col`, `var.col`, `obsm.k`, `varm.k`, `obsp.k`, `varp.k`; obs/var/layers split on the first dot, in
obsm/varm a second dot is a column (a slice, rejected). Plus `uns.<key>`: anndata 0.13.4 has no uns accessor and
scverse/anndata#2750 (merged, unreleased) reads `uns.a.b` as nested `uns["a"]["b"]`, so only top-level keys.

Every param in a declaration is required (no defaults); null is allowed and means "none".
Templates: `${p}` (value; the entry is dropped if p is null), `${p#*.}` (the key of a field-valued p: "obsm.pca" -> "pca").
Entry option `when: p` keeps the entry only if p is not null.
"""
import hashlib, json, re
from pathlib import Path
import anndata as ad, numpy as np, yaml, zarr
from anndata.acc import A

ATTR = "anndata_output"
_T = re.compile(r"\$\{(\w+)(#\*\.)?\}")


def split(path):
    """Field -> (slot, key); ("X", None) for X. Parsed by anndata (A.resolve), plus top-level uns."""
    if path.startswith("uns."):  # drop once anndata's A.resolve knows uns (anndata#2750)
        if "." in path[4:] or not path[4:]:
            raise ValueError(f"{path!r}: nested uns paths (uns.a.b = uns['a']['b'] in anndata#2750) are not fields; use uns.<top-level key>")
        return "uns", path[4:]
    parts = A.to_json(A.resolve(path))  # ["layers", None] for X, ["obsm", "pca"], ["obsm", "pca", 0] for a column
    if len(parts) != 2:
        raise ValueError(f"{path!r} is part of an array ({parts}), not a whole field")
    return ("X", None) if parts == ["layers", None] else tuple(parts)


def name(path):
    """Canonical dotted spelling."""
    slot, key = split(path)
    return slot if key is None else f"{slot}.{key}"


def _sub(s, p):
    """Expand templates in s; None if a referenced param is null."""
    if any(p[m[1]] is None for m in _T.finditer(s)):
        return None
    return _T.sub(lambda m: split(p[m[1]])[1] if m[2] else str(p[m[1]]), s)


def _resolve(entries, p):
    out = {}
    for k, spec in (entries or {}).items():
        spec = dict(spec or {})
        if spec.get("when") and p[spec.pop("when")] is None or (k := _sub(k, p)) is None:
            continue
        k = name(k)
        if "shape" in spec:
            spec["shape"] = [int(_sub(d, p)) if isinstance(d, str) and "$" in d else d for d in spec["shape"]]
        out[k] = spec
    return out


def _axes(v):
    """`reindexes: obs` / `[obs, var]` -> sorted list; only obs and var."""
    axes = sorted({v} if isinstance(v, str) else set(v or ()))
    if set(axes) - {"obs", "var"}:
        raise ValueError(f"reindexes must be obs and/or var, got {v!r}")
    return axes


def load(meta_yml, params):
    """The `anndata:` section of a module's meta.yml, resolved with params (all must be given)."""
    meta = yaml.safe_load(open(meta_yml))
    a = meta["anndata"]
    declared = set(a.get("params") or [])
    if extra := set(params) - declared:
        raise ValueError(f"{meta_yml}: params {sorted(extra)} not declared under anndata.params")
    if missing := declared - set(params):
        raise ValueError(f"{meta_yml}: params must be explicit, missing {sorted(missing)}")
    return {"name": meta["name"], "params": dict(params), "reindexes": _axes(a.get("reindexes")),
            "reads": _resolve(a.get("reads"), params), "writes": _resolve(a.get("writes"), params)}


def fields_of(adata):
    f = {"X"} if adata.X is not None else set()
    f |= {f"obs.{c}" for c in adata.obs.columns} | {f"var.{c}" for c in adata.var.columns}
    for s in ("obsm", "varm", "obsp", "varp", "layers", "uns"):
        f |= {f"{s}.{k}" for k in getattr(adata, s).keys() if k is not None}  # lazy layers lists a None key
    return f


def get(adata, path):
    slot, key = split(path)
    return adata.X if slot == "X" else getattr(adata, slot)[key]


def base_hash(adata):
    h = hashlib.sha256(json.dumps(list(adata.shape)).encode())
    for names in (adata.obs_names, adata.var_names):
        h.update("\0".join(map(str, names)).encode() + b"\1")
    return h.hexdigest()[:16]


def select(adata, paths):
    """New AnnData (lazy or not) holding only `paths`; obs/var names and shape kept."""
    keep = set(paths)
    cols = lambda s: [c for c in getattr(adata, s).columns if f"{s}.{c}" in keep]
    maps = {s: {k: v for k, v in getattr(adata, s).items() if k is not None and f"{s}.{k}" in keep}
            for s in ("obsm", "varm", "obsp", "varp", "layers", "uns")}
    return ad.AnnData(X=adata.X if "X" in keep else None, obs=adata.obs[cols("obs")],
                      var=adata.var[cols("var")], **maps)


def read_lazy(base):
    """read_lazy of a .zarr/.h5ad path, or of a VIRTUAL_COMPOSE kerchunk reference file (.json)."""
    if str(base).endswith(".json"):
        from virtual_compose import read  # virtualizarr only when needed
        base = read(base)
    return ad.experimental.read_lazy(base)


def open_view(base, outputs=(), only=None):
    """read_lazy(base) + the fields earlier steps' outputs provide. With `only` (a decl's reads): attach and keep
    only those, fail if a non-optional one is missing or its recorded semantics differ."""
    a = read_lazy(base)
    h, sem = base_hash(a), {}
    for out in outputs:
        meta = zarr.open_group(out, mode="r").attrs[ATTR]
        if meta["base"] != h:
            raise ValueError(f"output {out} was written for base {meta['base']}, this base is {h} ({base})")
        o = ad.experimental.read_lazy(out)
        for path in meta["fields"]:
            if only is not None and path not in only:
                continue
            slot, key = split(path)
            if slot == "X":
                a.X = o.X
            else:
                getattr(a, slot)[key] = getattr(o, slot)[key]
            sem[path] = meta["semantics"].get(path)
    if only is None:
        return a
    have = fields_of(a)
    missing = [p for p, s in only.items() if not s.get("optional") and p not in have]
    if missing:
        raise KeyError(f"required fields missing from {base} + {len(outputs)} outputs: {missing}")
    bad = [f"{p}: want {s['semantics']}, got {sem[p]}" for p, s in only.items()
           if s.get("semantics") and sem.get(p) and sem[p] != s["semantics"]]
    if bad:
        raise ValueError(f"semantics mismatch: {bad}")
    return select(a, only)


def _check(path, v, spec, shape):
    dims = {"n_obs": shape[0], "n_vars": shape[1]}
    if "dtype" in spec and str(getattr(v, "dtype", None)) != spec["dtype"]:
        raise TypeError(f"{path}: dtype {getattr(v, 'dtype', type(v).__name__)}, declared {spec['dtype']}")
    if "shape" in spec and tuple(v.shape) != tuple(dims.get(d, d) for d in spec["shape"]):
        raise ValueError(f"{path}: shape {v.shape}, declared {spec['shape']}")


def write_output(out, adata, decl, before, base):
    """Write a step's output: the base's obs/var annotations + the declared `writes` of `adata` (after the step ran),
    as a self-sufficient zarr AnnData. Fails if the step created a field it didn't declare or skipped a non-optional
    one, on a dtype/shape mismatch, or if the step changes the obs/var index (`reindexes`: write a new base instead)."""
    writes, have = decl["writes"], fields_of(adata)
    if decl["reindexes"]:
        raise ValueError(f"{decl['name']} reindexes {'/'.join(decl['reindexes'])}: write a new base, not an output")
    undeclared = sorted(have - set(before) - set(writes))
    missing = sorted(p for p, s in writes.items() if not s.get("optional") and p not in have)
    if undeclared or missing:
        raise ValueError(f"{decl['name']}: undeclared writes {undeclared}, declared but not written {missing}")
    b = read_lazy(base)
    o = select(b, {f"{s}.{c}" for s in ("obs", "var") for c in getattr(b, s).columns}).to_memory()  # annotations only
    fields = sorted(p for p in writes if p in have)
    for path in fields:
        v = get(adata, path)
        _check(path, v, writes[path], adata.shape)
        slot, key = split(path)
        if slot == "X":
            o.X = v
        else:
            getattr(o, slot)[key] = v
    o.write_zarr(out)
    zarr.open_group(out, mode="r+").attrs[ATTR] = {
        "fields": fields, "base": base_hash(adata),
        "semantics": {p: s["semantics"] for p, s in writes.items() if s.get("semantics")},
        "params": json.loads(json.dumps(decl["params"], default=str))}
    return out
