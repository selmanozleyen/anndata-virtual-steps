"""VIRTUALCONCAT: AnnData zarr stores with the same var_names -> one AnnData concatenated along obs, as kerchunk refs.

The idea from zarr-developers/VirtualiZarr#1111 (comment by selmanozleyen): read each shard's index and reference every
inner chunk (virtual unsharding), re-encode only each source's last, partial inner chunk (inlined here), and describe
the per-chunk lengths with a Zarr rectilinear chunk grid. No source is rewritten.
- concatenated: X and layers (dense, or CSR: data/indices referenced, indptr re-based and inlined), dense obsm, and the
  obs columns present in every source (categoricals with differing categories are merged and inlined)
- from the first source: var (all var_names must match)
- added: obs["input_id"], which input each cell is from (when ids are given)
- dropped: uns, obsp, varm, varp (per source; not meaningful after concatenation)
Readers need `zarr.config["array.rectilinear_chunks"] = True` (anndata_fields.open_refs sets it).

Sources must be chunked along obs only (anndata_fields.write_base / annbatch.write_sharded does that).
"""
import base64
import json
from pathlib import Path
import anndata as ad
import numpy as np
import pandas as pd
import zarr

from anndata_fields import keys
from zarr.core.buffer import default_buffer_prototype
from zarr.core.sync import sync

MISSING = 2**64 - 1  # shard index entry of a chunk that was never written


def _meta(src, path):
    return json.loads((src / path / "zarr.json").read_text())


def _inline(data: bytes) -> str:
    return "base64:" + base64.b64encode(data).decode()


def _inner(meta):
    """(inner chunk shape, inner codecs, sharded?) of an array's metadata."""
    first = meta["codecs"][0]
    if first["name"] == "sharding_indexed":
        cfg = first["configuration"]
        assert cfg.get("index_location", "end") == "end" and [c["name"] for c in cfg["index_codecs"]] == ["bytes", "crc32c"]
        return cfg["chunk_shape"], cfg["codecs"], True
    return meta["chunk_grid"]["configuration"]["chunk_shape"], meta["codecs"], False


def _chunks(src, path):
    """(n_rows, [file, offset, length] or None if never written) per (inner) chunk along axis 0, in order."""
    meta = _meta(src, path)
    shape, grid = meta["shape"], meta["chunk_grid"]["configuration"]["chunk_shape"]
    inner, _, sharded = _inner(meta)
    if not inner[1:] == shape[1:] == grid[1:]:
        raise ValueError(f"{path}: chunks {inner} (shards {grid}) split a non-concat dim of shape {shape}; write the source chunked along obs only (annbatch.write_sharded)")
    sep = meta["chunk_key_encoding"]["configuration"]["separator"]
    tail = [0] * (len(shape) - 1)
    per_file = grid[0] // inner[0] if sharded else 1
    for s in range(-(-shape[0] // grid[0])):
        f = src / path / sep.join(["c", *map(str, [s, *tail])])
        index = np.full((per_file, 2), MISSING, "<u8")  # a shard that was never written (all fill value)
        if sharded and f.exists():
            nbytes = per_file * 16 + 4  # uint64 (offset, length) pairs + crc32c
            with open(f, "rb") as fh:
                fh.seek(-nbytes, 2)
                index = np.frombuffer(fh.read(nbytes)[:-4], "<u8").reshape(per_file, 2)
        for c in range(per_file):
            row0 = s * grid[0] + c * inner[0]
            if row0 >= shape[0]:
                return
            n = min(inner[0], shape[0] - row0)
            if not sharded:
                yield n, ([str(f), 0, f.stat().st_size] if f.exists() else None)
            else:
                off, length = map(int, index[c])
                yield n, (None if off == MISSING else [str(f), off, length])


def _encode(meta, codecs, data) -> bytes:
    """`data` encoded as one chunk with the given codec chain (a re-encoded seam chunk)."""
    store = zarr.storage.MemoryStore()
    m = {**meta, "shape": list(data.shape), "codecs": codecs, "attributes": {},
         "chunk_grid": {"name": "regular", "configuration": {"chunk_shape": list(data.shape)}},
         "chunk_key_encoding": {"name": "default", "configuration": {"separator": "/"}}}
    sync(store.set("zarr.json", default_buffer_prototype().buffer.from_bytes(json.dumps(m).encode())))
    zarr.open_array(store, mode="r+")[...] = data
    return sync(store.get("/".join(["c"] + ["0"] * data.ndim), default_buffer_prototype())).to_bytes()


def concat_array(srcs, path):
    """Refs of `path` concatenated along axis 0 over `srcs`: inner-chunk refs + inlined seams, rectilinear grid."""
    metas = [_meta(s, path) for s in srcs]
    codecs = _inner(metas[0])[1]
    for m in metas:
        if _inner(m)[1] != codecs or m["data_type"] != metas[0]["data_type"] or m["shape"][1:] != metas[0]["shape"][1:]:
            raise ValueError(f"{path}: sources differ in codecs, dtype or trailing shape")
    sizes, chunk_refs = [], []
    for src, m in zip(srcs, metas):
        inner_rows = _inner(m)[0][0]
        chunks = list(_chunks(src, path))
        for i, (n, ref) in enumerate(chunks):
            if i == len(chunks) - 1 and n < inner_rows and ref is not None:  # padded on disk: re-encode at its length
                row0 = m["shape"][0] - n
                ref = _inline(_encode(m, codecs, zarr.open_array(src / path, mode="r")[row0:]))
            sizes.append(n)
            chunk_refs.append(ref)
    trailing = metas[0]["shape"][1:]
    meta = {**metas[0], "shape": [sum(sizes), *trailing], "codecs": codecs,
            "chunk_grid": {"name": "rectilinear", "configuration": {"kind": "inline", "chunk_shapes": [sizes, *[[d] for d in trailing]]}},
            "chunk_key_encoding": {"name": "default", "configuration": {"separator": "/"}}}
    refs = {f"{path}/zarr.json": json.dumps(meta)}
    tail = "/0" * len(trailing)
    refs |= {f"{path}/c/{i}{tail}": r for i, r in enumerate(chunk_refs) if r is not None}
    return refs


def inline_elem(path, value):
    """Refs that inline `value`, written with anndata at `path` (for pieces that can't be referenced)."""
    store = zarr.storage.MemoryStore()
    root = zarr.open_group(store, mode="w")
    parent, _, name = path.rpartition("/")
    ad.io.write_elem(root.require_group(parent) if parent else root, name, value)
    keys = sync(_list(store))
    out = {}
    for k in keys:
        if k.startswith(path + "/") or k == f"{path}/zarr.json":
            b = sync(store.get(k, default_buffer_prototype())).to_bytes()
            out[k] = b.decode() if k.endswith("zarr.json") else _inline(b)
    return out


async def _list(store):
    return [k async for k in store.list()]


def copy_refs(src, path):
    """Refs of everything under `path` in a zarr directory store, as is (metadata inline, files referenced)."""
    out = {}
    for f in sorted((src / path).rglob("*")):
        if f.is_file():
            k = str(f.relative_to(src))
            out[k] = f.read_text() if f.name == "zarr.json" else [str(f), 0, f.stat().st_size]
    return out


def _group(attrs):
    return json.dumps({"zarr_format": 3, "node_type": "group", "attributes": attrs})


def _concat_matrix(srcs, path):
    attrs = _meta(srcs[0], path)["attributes"]
    if _meta(srcs[0], path).get("node_type") == "array":
        return concat_array(srcs, path)
    if attrs["encoding-type"] != "csr_matrix":
        raise NotImplementedError(f"{path}: {attrs['encoding-type']} can't be concatenated along obs")
    indptrs = [zarr.open_array(s / path / "indptr", mode="r")[:] for s in srcs]
    nnz = np.cumsum([0] + [int(p[-1]) for p in indptrs[:-1]])
    indptr = np.concatenate([indptrs[0]] + [p[1:] + o for p, o in zip(indptrs[1:], nnz[1:])])
    shape = [sum(_meta(s, path)["attributes"]["shape"][0] for s in srcs), attrs["shape"][1]]
    return ({f"{path}/zarr.json": _group({**attrs, "shape": shape})} | concat_array(srcs, f"{path}/data")
            | concat_array(srcs, f"{path}/indices") | inline_elem(f"{path}/indptr", indptr))  # int64: the total nnz may not fit the sources' dtype


def _check_layout(srcs, path):
    """`path` must be stored the same way in every source (array or group, encoding, dtype)."""
    layouts = {(m.get("node_type"), m.get("attributes", {}).get("encoding-type"), m.get("data_type"))
               for m in (_meta(s, path) for s in srcs)}
    if len(layouts) > 1:
        raise ValueError(f"{path} is stored differently across the inputs {sorted(layouts, key=str)}; write it the same way in every input")


def _concat_column(srcs, path):
    m = _meta(srcs[0], path)
    if m.get("node_type") == "array":
        return concat_array(srcs, path)
    if m["attributes"]["encoding-type"] == "categorical":
        cats = [ad.io.read_elem(zarr.open_group(s / path, mode="r")["categories"]) for s in srcs]
        if all(np.array_equal(c, cats[0]) for c in cats):
            return {f"{path}/zarr.json": json.dumps(m)} | concat_array(srcs, f"{path}/codes") | copy_refs(srcs[0], f"{path}/categories")
        values = [ad.io.read_elem(zarr.open_group(s / path, mode="r")) for s in srcs]
        if any(v.ordered for v in values):  # ad.concat makes these plain object columns, which can't be written
            raise NotImplementedError(f"{path}: ordered categoricals with different categories can't be concatenated")
        return inline_elem(path, pd.api.types.union_categoricals(values))  # categories merged, their dtype kept
    children = [k.name for k in (srcs[0] / path).iterdir() if k.is_dir()]  # nullable-*: mask + values
    refs = {f"{path}/zarr.json": json.dumps(m)}
    for c in children:
        refs |= concat_array(srcs, f"{path}/{c}")
    return refs


def virtual_concat(out, sources, ids=None):
    """Concatenate `sources` along obs as kerchunk refs; with `ids`, obs["input_id"] says which source each cell is from."""
    srcs = [Path(s).resolve() for s in sources]
    lazy = [ad.experimental.read_lazy(s) for s in srcs]
    if any(not a.var_names.equals(lazy[0].var_names) for a in lazy):
        raise ValueError("the inputs have different genes (var_names, or their order); only inputs with the same genes can be concatenated")
    if not pd.Index(np.concatenate([a.obs_names for a in lazy])).is_unique:
        raise ValueError("the inputs share cell names (obs_names); make them unique, e.g. prefix them with the input's id")

    def common(slot):
        return [k for k in keys(getattr(lazy[0], slot)) if all(k in getattr(a, slot) for a in lazy)]

    if len({_meta(s, "obs")["attributes"]["_index"] for s in srcs}) > 1:
        raise ValueError("the obs index has a different name across the inputs; give it the same name (obs.index.name) in every input")

    refs = {"zarr.json": _group(_meta(srcs[0], ".")["attributes"])}  # root without the first source's consolidated metadata
    refs |= copy_refs(srcs[0], "var")
    for slot in ("layers", "obsm", "obsp", "uns", "varm", "varp"):
        refs[f"{slot}/zarr.json"] = _group({"encoding-type": "dict", "encoding-version": "0.1.0"})
    if lazy[0].X is not None and all(a.X is not None for a in lazy):
        _check_layout(srcs, "X")
        refs |= _concat_matrix(srcs, "X")
    for k in common("layers"):
        _check_layout(srcs, f"layers/{k}")
        refs |= _concat_matrix(srcs, f"layers/{k}")
    for k in common("obsm"):
        _check_layout(srcs, f"obsm/{k}")
        if _meta(srcs[0], f"obsm/{k}").get("node_type") != "array":
            raise NotImplementedError(f"obsm/{k} is a {_meta(srcs[0], f'obsm/{k}')['attributes'].get('encoding-type')}: only dense obsm can be concatenated")
        refs |= concat_array(srcs, f"obsm/{k}")
    obs = _meta(srcs[0], "obs")["attributes"]
    cols = [c for c in obs["column-order"] if all(c in a.obs.columns for a in lazy)]  # on-disk order
    for c in [obs["_index"], *cols]:
        _check_layout(srcs, f"obs/{c}")
        refs |= _concat_column(srcs, f"obs/{c}")
    if ids is not None:
        if "input_id" in cols:
            raise ValueError('obs["input_id"] exists in the inputs; concat adds it (which input each cell is from)')
        refs |= inline_elem("obs/input_id", pd.Categorical(np.repeat(ids, [a.n_obs for a in lazy]), categories=list(dict.fromkeys(ids))))
        cols.append("input_id")
    refs["obs/zarr.json"] = _group({**obs, "column-order": cols})
    Path(out).write_text(json.dumps({"version": 1, "refs": refs}, indent=1))
    return out

