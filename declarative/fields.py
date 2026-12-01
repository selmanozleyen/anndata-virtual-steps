"""Declared AnnData fields for pipeline steps on top of the delta convention.

Field path = `slot.key`, split on the FIRST dot only (`obs.my.col` -> obs column "my.col").
`X` has no key. uns is addressed at top-level-key granularity: `uns.pca` is the whole uns["pca"] dict.
Templates in declaration keys/values: `${p}` (entry dropped if p unset), `${p:-word}` (word if p unset),
`${p:+word}` (word if p set, else ""). Keys that resolve to "" are dropped.
"""
import hashlib, json, re
import anndata as ad, numpy as np, yaml, zarr

SLOTS = ("obs", "var", "obsm", "varm", "obsp", "varp", "layers", "uns")
_T = re.compile(r"\$\{(\w+)(?::([-+])([^}]*))?\}")


def split(path):
    if path == "X":
        return "X", None
    slot, _, key = path.partition(".")
    if slot not in SLOTS or not key:
        raise ValueError(f"bad field path {path!r}: want X or <{'|'.join(SLOTS)}>.<key>")
    return slot, key


def _sub(s, p):
    """Expand templates in s; None if a required `${p}` is unset."""
    unset = []
    def f(m):
        v = p.get(m[1])
        v = None if v is None or v == "" else str(v)
        if m[2] == "-":
            return m[3] if v is None else v
        if m[2] == "+":
            return "" if v is None else m[3]
        if v is None:
            unset.append(m[1])
        return v or ""
    out = _T.sub(f, s)
    return None if unset else out


def _resolve(entries, p):
    out = {}
    for k, spec in (entries or {}).items():
        k = _sub(k, p)
        if not k:
            continue
        split(k)
        spec = dict(spec or {})
        if "shape" in spec:
            spec["shape"] = [int(_sub(d, p)) if isinstance(d, str) and "$" in d else d for d in spec["shape"]]
        out[k] = spec
    return out


def load(meta_yml, params=None):
    """The `anndata:` section of a module's meta.yml, with params resolved."""
    a = yaml.safe_load(open(meta_yml))["anndata"]
    unknown = set(params or {}) - set(a.get("params") or {})
    if unknown:
        raise ValueError(f"{meta_yml}: params {sorted(unknown)} not declared under anndata.params")
    p = {**(a.get("params") or {}), **(params or {})}
    return {"params": p, "rebases": bool(a.get("rebases")),
            "reads": _resolve(a.get("reads"), p), "writes": _resolve(a.get("writes"), p)}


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


def open_view(base, deltas=(), only=None):
    """read_lazy(base) + fields from delta stores. With `only` (a decl's reads): attach and keep only
    those, fail if a non-optional one is missing or its recorded semantics differ."""
    a = ad.experimental.read_lazy(base)
    h, sem = base_hash(a), {}
    for d in deltas:
        g = zarr.open_group(d, mode="r")
        meta = g.attrs["anndata_delta"]
        if meta["base"] != h:
            raise ValueError(f"delta {d} was written for base {meta['base']}, this base is {h} ({base})")
        for path in meta["provides"]:
            if only is not None and path not in only:
                continue
            slot, key = split(path)
            if slot == "X":
                a.X = ad.experimental.read_elem_lazy(g["X"])
            elif slot in ("obs", "var"):
                getattr(a, slot)[key] = ad.experimental.read_elem_lazy(g[slot])[key]
            elif slot == "uns":
                a.uns[key] = ad.io.read_elem(g["uns"][key])
            else:
                getattr(a, slot)[key] = ad.experimental.read_elem_lazy(g[slot][key])
            sem[path] = meta["semantics"].get(path)
    if only is None:
        return a
    have = fields_of(a)
    missing = [p for p, s in only.items() if not s.get("optional") and p not in have]
    if missing:
        raise KeyError(f"required fields missing from {base} + {len(deltas)} deltas: {missing}")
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


def write_delta(out, adata, decl, before, by):
    """Write the declared `writes` of `adata` (after the step ran) to a new delta zarr store.
    Fails if the step created a field it didn't declare, or skipped a non-optional one."""
    writes, have = decl["writes"], fields_of(adata)
    if decl["rebases"]:
        raise ValueError(f"{by} rebases (changes shape): write a new base, not a delta")
    undeclared = sorted(have - set(before) - set(writes))
    missing = sorted(p for p, s in writes.items() if not s.get("optional") and p not in have)
    if undeclared or missing:
        raise ValueError(f"{by}: undeclared writes {undeclared}, declared but not written {missing}")
    root = zarr.open_group(out, mode="w-")
    groups = {}
    for path in (p for p in writes if p in have):
        v = get(adata, path)
        _check(path, v, writes[path], adata.shape)
        slot, key = split(path)
        if slot == "X":
            ad.io.write_elem(root, "X", v)
        else:
            groups.setdefault(slot, {})[key] = v
    for slot, d in groups.items():
        if slot in ("obs", "var"):
            d = getattr(adata, slot)[list(d)]  # dataframe, indexed by the base's names
        ad.io.write_elem(root, slot, d)
    root.attrs["anndata_delta"] = {
        "provides": sorted(p for p in writes if p in have), "base": base_hash(adata), "by": by,
        "semantics": {p: s["semantics"] for p, s in writes.items() if s.get("semantics")},
        "params": json.loads(json.dumps(decl["params"], default=str))}
    return out
