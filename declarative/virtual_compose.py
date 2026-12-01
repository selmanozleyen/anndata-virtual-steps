#!/usr/bin/env python
"""VIRTUAL_COMPOSE: base + step outputs -> one AnnData as a kerchunk reference file. No data is copied.

VirtualiZarr's parsers turn the base (.zarr or .h5ad) and each output into chunk manifests (file, offset, length).
Each output's fields (attrs["anndata_output"]["fields"], not its copy of the base annotations) are grafted into the
base's tree, and the tree is written as Zarr-v3 kerchunk refs: one readable JSON mapping every zarr key to its
metadata or [file, offset, length]. `open_refs(out)` opens it as a zarr store (KerchunkJSONParser -> ManifestStore), so
`ad.read_zarr` / `read_lazy` work, and it can be the base of further steps (same base hash).
Valid only while the referenced files exist and are unchanged (kerchunk refs don't check that).

Needs our VirtualiZarr branch (~/projects/VirtualiZarr, branch `anndata`): ManifestStore returning None for missing
keys, kerchunk v3 refs with nested groups, an xarray-free ManifestGroup -> kerchunk writer, and #1142.

usage: virtual_compose.py OUT.json BASE [OUTPUT ...]
"""
import json, sys
from pathlib import Path
import zarr
from obstore.store import LocalStore
from virtualizarr.manifests import ManifestArray, ManifestGroup
from virtualizarr.parsers import HDFParser, KerchunkJSONParser, ZarrParser
from virtualizarr.registry import ObjectStoreRegistry
from virtualizarr.writers.kerchunk import manifestgroup_to_kerchunk_refs
from fields import ATTR, split

REGISTRY = ObjectStoreRegistry({"file://": LocalStore()})


def parse(src) -> ManifestGroup:
    src = Path(src).resolve()
    parser = HDFParser() if src.suffix in (".h5ad", ".h5", ".hdf5") else ZarrParser()
    return parser(url=f"file://{src}", registry=REGISTRY)._group


def graft(tree: ManifestGroup, slot: str, key: str, node) -> ManifestGroup:
    """`tree` with `node` added as `slot/key` (ManifestGroups are rebuilt, `.groups`/`.arrays` are copies)."""
    sub = tree.groups[slot]  # anndata writes every slot group, even empty
    if key in sub.arrays or key in sub.groups:
        raise ValueError(f"{slot}.{key} already exists in the composed store")
    attrs = dict(sub.metadata.attributes)
    if slot in ("obs", "var"):
        attrs["column-order"] = [*attrs["column-order"], key]
    arr, grp = isinstance(node, ManifestArray), isinstance(node, ManifestGroup)
    sub = ManifestGroup(arrays={**sub.arrays, **({key: node} if arr else {})},
                        groups={**sub.groups, **({key: node} if grp else {})}, attributes=attrs)
    return ManifestGroup(arrays=tree.arrays, groups={**tree.groups, slot: sub}, attributes=tree.metadata.attributes)


def virtual_compose(out, base, outputs=()):
    tree = parse(base)
    for o in outputs:
        src = parse(o)
        for field in zarr.open_group(o, mode="r").attrs[ATTR]["fields"]:
            slot, key = split(field)
            if slot == "X":
                raise NotImplementedError(f"{o}: an output X would shadow the base X")
            tree = graft(tree, slot, key, src.groups[slot][key])
    Path(out).write_text(json.dumps(manifestgroup_to_kerchunk_refs(tree), indent=1))
    return out


def open_refs(out):
    """Read-only zarr store (VirtualiZarr ManifestStore) over a kerchunk reference file."""
    return KerchunkJSONParser()(url=f"file://{Path(out).resolve()}", registry=REGISTRY)


if __name__ == "__main__":
    out, base, *outputs = sys.argv[1:]
    print(virtual_compose(out, base, outputs))
