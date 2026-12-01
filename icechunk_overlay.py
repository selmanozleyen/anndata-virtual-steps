"""Virtual AnnData in Icechunk, without xarray.

overlay(src, out, key, value): src is an AnnData .zarr (v2/v3, sharded ok) or .h5ad.
VirtualiZarr parses src into a ManifestStore (chunk refs: file, offset, length); we write
that tree straight into an Icechunk repo (metadata + virtual refs; tiny inlined chunks such
as HDF5 vlen strings become native), add obsm/<key> natively, and commit.
VirtualiZarr's own writer (`.vz.to_icechunk`) goes through xarray and needs `dimension_names`,
which AnnData arrays don't have; `write_manifest_group` below is the xarray-free replacement.
"""
import os
from dataclasses import replace
os.environ.setdefault("ICECHUNK_LOG", "error")
from pathlib import Path
import anndata as ad, icechunk, zarr
from obstore.store import LocalStore
from virtualizarr.manifests import ManifestGroup
from virtualizarr.parsers import HDFParser, ZarrParser
from virtualizarr.registry import ObjectStoreRegistry
from virtualizarr.writers.icechunk import write_manifest_to_icechunk
from zarr.core.group import GroupMetadata
from zarr.core.chunk_key_encodings import DefaultChunkKeyEncoding
from zarr.core.buffer import default_buffer_prototype
from zarr.core.sync import sync

LOCAL = icechunk.credentials.LocalFileSystemAccess


def parse(src: Path) -> ManifestGroup:
    parser = HDFParser() if src.suffix in (".h5ad", ".h5", ".hdf5") else ZarrParser()
    return parser(url=f"file://{src}", registry=ObjectStoreRegistry({"file://": LocalStore()}))._group


def write_manifest_group(group: ManifestGroup, store, path: str = "") -> None:
    """Write a ManifestGroup tree (metadata + virtual refs) into an Icechunk store. No xarray."""
    proto = default_buffer_prototype()
    meta_key = lambda p: f"{p}/zarr.json" if p else "zarr.json"
    attrs = dict(group.metadata.attributes)
    if isinstance(attrs.get("column-order"), str):  # HDFParser collapses 1-element attr arrays to scalars
        attrs["column-order"] = [attrs["column-order"]]
    sync(store.set(meta_key(path), GroupMetadata(attributes=attrs).to_buffer_dict(proto)["zarr.json"]))
    for name, arr in group.arrays.items():
        write_manifest_array(arr, store, f"{path}/{name}".lstrip("/"))
    for name, sub in group.groups.items():
        write_manifest_group(sub, store, f"{path}/{name}".lstrip("/"))


def write_manifest_array(arr, store, path: str) -> None:
    """Write one ManifestArray (metadata + virtual refs) at `path`; its parent group must exist."""
    parent, _, name = path.rpartition("/")
    # Icechunk only accepts "c/i/j" chunk keys; VirtualiZarr's metadata can carry "." separators
    meta = replace(arr.metadata, chunk_key_encoding=DefaultChunkKeyEncoding(separator="/"))
    sync(store.set(f"{path}/zarr.json", meta.to_buffer_dict(default_buffer_prototype())["zarr.json"]))
    write_manifest_to_icechunk(store, zarr.open_group(store, path=parent, mode="r+"), name, arr.manifest, (0,) * arr.ndim)


def overlay(src, out, key, value):
    src = Path(src).resolve()
    prefix = f"file://{src.parent}/"
    cfg = icechunk.RepositoryConfig.default()
    cfg.set_virtual_chunk_container(icechunk.VirtualChunkContainer(prefix, icechunk.local_filesystem_store(str(src.parent))))
    repo = icechunk.Repository.create(icechunk.local_filesystem_storage(str(out)), cfg,
                                      authorize_virtual_chunk_access={prefix: LOCAL})
    session = repo.writable_session("main")
    write_manifest_group(parse(src), session.store)
    ad.io.write_elem(zarr.open_group(session.store, mode="r+")["obsm"], key, value)
    return session.commit(f"add obsm/{key}")


def read(out):
    """Read-only zarr store for ad.read_zarr / read_lazy. Authorizes the repo's own file:// containers."""
    storage = icechunk.local_filesystem_storage(str(out))
    vccs = icechunk.Repository.fetch_config(storage).virtual_chunk_containers
    repo = icechunk.Repository.open(storage, authorize_virtual_chunk_access={p: LOCAL for p in vccs})
    return repo.readonly_session("main").store
