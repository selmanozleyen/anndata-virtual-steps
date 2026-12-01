"""Declared AnnData fields for pipeline steps, and steps that write only their outputs. See README.md."""
import hashlib, re
import anndata as ad, pandas as pd, yaml, zarr
from anndata.acc import A

zarr.config.set({"array.rectilinear_chunks": True})  # VIRTUAL_CONCAT results use rectilinear chunk grids
ATTR = "anndata_output"
MAPS = ("obsm", "varm", "obsp", "varp", "layers", "uns")
_T = re.compile(r"\$\{(\w+)(#\*\.)?\}")


def split(path):
    """Field -> (slot, key); ("X", None) for X. Parsed by anndata (A.resolve), plus top-level uns."""
    if path.startswith("uns."):  # drop once anndata's A.resolve knows uns (anndata#2750 reads uns.a.b as nested)
        if "." in path[4:] or not path[4:]:
            raise ValueError(f"{path!r}: use uns.<top-level key>")
        return "uns", path[4:]
    parts = A.to_json(A.resolve(path))  # ["layers", None] for X, ["obsm", "pca"], ["obsm", "pca", 0] for a column
    if len(parts) != 2:
        raise ValueError(f"{path!r} is part of an array ({parts}), not a whole field")
    return ("X", None) if parts == ["layers", None] else tuple(parts)


def _sub(s, p):
    """Expand templates in s; None if a referenced param is null."""
    if any(p[m[1]] is None for m in _T.finditer(s)):
        return None
    return _T.sub(lambda m: split(p[m[1]])[1] if m[2] else str(p[m[1]]), s)


def _resolve(entries, p):
    out = {}
    for k, spec in (entries or {}).items():
        spec = dict(spec or {})
        when = spec.pop("when", None)
        if (when and p[when] is None) or (k := _sub(k, p)) is None:
            continue
        split(k)  # validate
        if "shape" in spec:
            spec["shape"] = [int(_sub(d, p)) if isinstance(d, str) and "$" in d else d for d in spec["shape"]]
        out[k] = spec
    return out


def load(meta_yml, params):
    """The `anndata:` section of a module's meta.yml, resolved with params (all must be given)."""
    meta = yaml.safe_load(open(meta_yml))
    a = meta["anndata"]
    declared = set(a.get("params") or [])
    if extra := set(params) - declared:
        raise ValueError(f"{meta_yml}: params {sorted(extra)} not declared under anndata.params")
    if missing := declared - set(params):
        raise ValueError(f"{meta_yml}: params must be explicit, missing {sorted(missing)}")
    return {"name": meta["name"], "params": dict(params),
            "reads": _resolve(a.get("reads"), params), "writes": _resolve(a.get("writes"), params)}


def fields_of(adata):
    f = {"X"} if adata.X is not None else set()
    f |= {f"obs.{c}" for c in adata.obs.columns} | {f"var.{c}" for c in adata.var.columns}
    for s in MAPS:
        f |= {f"{s}.{k}" for k in getattr(adata, s).keys() if k is not None}  # lazy layers lists a None key
    return f


def get(adata, path):
    slot, key = split(path)
    return adata.X if slot == "X" else getattr(adata, slot)[key]


def put(adata, path, value):
    slot, key = split(path)
    if slot == "X":
        adata.X = value
    else:
        getattr(adata, slot)[key] = value


def base_hash(adata):
    """Hash of obs_names + var_names: outputs only combine with the base they were written for."""
    h = hashlib.sha256()
    for names in (adata.obs_names, adata.var_names):
        h.update("\0".join(map(str, names)).encode() + b"\1")
    return h.hexdigest()[:16]


def select(adata, paths):
    """New AnnData (lazy or not) holding only `paths`; obs/var names and shape kept."""
    keep = set(paths)
    cols = lambda s: [c for c in getattr(adata, s).columns if f"{s}.{c}" in keep]
    maps = {s: {k: v for k, v in getattr(adata, s).items() if k is not None and f"{s}.{k}" in keep} for s in MAPS}
    return ad.AnnData(X=adata.X if "X" in keep else None, obs=adata.obs[cols("obs")],
                      var=adata.var[cols("var")], **maps)


def read_lazy(base):
    """read_lazy of a .zarr/.h5ad path, or of a VIRTUAL_COMPOSE kerchunk reference file (.json)."""
    if str(base).endswith(".json"):
        from virtual_compose import open_refs  # virtualizarr only when needed
        base = open_refs(base)
    return ad.experimental.read_lazy(base)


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
        for path in meta["fields"]:
            put(a, path, get(o, path))
    if only is None:
        return a
    if missing := [p for p in only if p not in fields_of(a)]:
        raise KeyError(f"required fields missing from {base} + {len(outputs)} outputs: {missing}")
    return select(a, only)


def _check(path, v, spec, shape):
    dims = {"n_obs": shape[0], "n_vars": shape[1]}
    if "shape" in spec and tuple(v.shape) != tuple(dims.get(d, d) for d in spec["shape"]):
        raise ValueError(f"{path}: shape {v.shape}, declared {spec['shape']}")


def _writes(adata, decl, before):
    """The step's declared writes, after checking them against what it actually did."""
    writes, have = decl["writes"], fields_of(adata)
    undeclared = sorted(have - set(before) - set(writes))
    missing = sorted(p for p in writes if p not in have)
    if undeclared or missing:
        raise ValueError(f"{decl['name']}: undeclared writes {undeclared}, declared but not written {missing}")
    for path in writes:
        _check(path, get(adata, path), writes[path], adata.shape)
    return sorted(writes)


def write_output(out, adata, decl, before, base):
    """Write a step's output: the base's obs/var + the declared `writes` of `adata` (after the step ran), as a
    self-sufficient zarr AnnData. Fails on an undeclared new field, a declared field not written, or a shape
    mismatch."""
    fields = _writes(adata, decl, before)
    b = read_lazy(base)
    o = ad.AnnData(obs=b.obs, var=b.var).to_memory()  # annotations only
    for path in fields:
        put(o, path, get(adata, path))
    o.write_zarr(out)
    zarr.open_group(out, mode="r+").attrs[ATTR] = {
        "fields": fields, "base": base_hash(adata), "params": decl["params"]}
    return out


def write_selection(out, view, names, axis="obs", make_unique=False):
    """SELECT: the view (base + outputs) re-indexed to `names` along `axis` (subset, reorder or repeat), written as a
    new base. Repeated names are an error unless `make_unique`, which applies anndata's `<axis>_names_make_unique`."""
    names = pd.Index(names)
    if len(missing := names.difference(getattr(view, f"{axis}_names"))):
        raise KeyError(f"{len(missing)} {axis} names are not in the base, e.g. {list(missing[:3])}")
    if (dups := int(names.duplicated().sum())) and not make_unique:
        raise ValueError(f"{dups} {axis} names repeat; pass make_unique: true to rename them ({axis}_names_make_unique)")
    new = (view[names] if axis == "obs" else view[:, names]).to_memory()  # ponytail: in memory; write lazily for big data
    if make_unique:
        getattr(new, f"{axis}_names_make_unique")()
    new.write_zarr(out)
    return out
