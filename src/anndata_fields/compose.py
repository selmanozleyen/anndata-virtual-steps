"""VIRTUALCOMPOSE: base + step outputs -> one AnnData as a kerchunk reference file. No data is copied.

The base (.zarr or .h5ad) and each output are turned into Zarr-v3 kerchunk refs by VirtualiZarr's parsers and
`manifestgroup_to_kerchunk_refs`; a base that is already refs (.json, e.g. a VIRTUALCONCAT result) is used as is.
From each output only its fields (attrs["anndata_output"]["fields"]) are added, obs/var columns appended to
column-order. The result is one readable JSON mapping every zarr key to its metadata or [file, offset, length];
`anndata_fields.open_refs(out)` opens it for ad.read_zarr / read_lazy, and it can be the base of further steps (same base hash).
Valid only while the referenced files exist and are unchanged (kerchunk refs don't check that).

Needs our VirtualiZarr branch (`anndata`, see docs/development.md) for the xarray-free writer and #1142.

"""
import json
from pathlib import Path
import zarr
from obstore.store import LocalStore
from virtualizarr.parsers import HDFParser, ZarrParser
from obspec_utils.registry import ObjectStoreRegistry
from virtualizarr.writers.kerchunk import manifestgroup_to_kerchunk_refs
from anndata_fields import ATTR, X, base_hash, read_lazy

REGISTRY = ObjectStoreRegistry({"file://": LocalStore()})


def refs_of(src):
    """kerchunk refs of an AnnData store: a .json already is refs; .zarr/.h5ad are parsed by VirtualiZarr."""
    src = Path(src).resolve()
    if src.suffix == ".json":
        return json.loads(src.read_text())["refs"]
    parser = HDFParser() if src.suffix in (".h5ad", ".h5", ".hdf5") else ZarrParser()
    return manifestgroup_to_kerchunk_refs(parser(url=f"file://{src}", registry=REGISTRY).group)["refs"]


def virtual_compose(out, base, outputs=()):
    refs = refs_of(base)
    h = base_hash(read_lazy(base))
    for o in outputs:
        src = refs_of(o)
        attrs = zarr.open_group(o, mode="r").attrs[ATTR]
        if attrs["base"] != h:
            raise ValueError(f"output {o} was written for base {attrs['base']}, this base is {h} ({base})")
        for f in attrs["fields"]:
            slot, key = f
            if (slot, key) == X:
                raise NotImplementedError(f"{o}: an output X would shadow the base X")
            node = f"{slot}/{key}"
            if f"{node}/zarr.json" in refs:
                raise ValueError(f"{f} from {o} already exists in the composed store")
            refs.setdefault(f"{slot}/zarr.json", src[f"{slot}/zarr.json"])  # a slot group the base lacks
            refs |= {k: v for k, v in src.items() if k.startswith(node + "/")}
            if slot in ("obs", "var"):
                group = json.loads(refs[f"{slot}/zarr.json"])
                group["attributes"]["column-order"] = [*group["attributes"]["column-order"], key]
                refs[f"{slot}/zarr.json"] = json.dumps(group)
    Path(out).write_text(json.dumps({"version": 1, "refs": refs}, indent=1))
    return out

