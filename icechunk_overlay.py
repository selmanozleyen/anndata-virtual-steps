"""Virtual-reference overlay with Icechunk.

out/ = Icechunk repo whose metadata is copied from `src`, whose existing chunks are
*virtual refs* (file:// path + offset + length) into src's chunk/shard files, and
whose new obsm/<key> is stored natively. Readers must open it via Icechunk: `read(out)`.
"""
import json, os
os.environ.setdefault("ICECHUNK_LOG", "error")
from pathlib import Path
import anndata as ad, icechunk, zarr
from zarr.core.buffer import default_buffer_prototype
from zarr.core.sync import sync

LOCAL = icechunk.credentials.LocalFileSystemAccess


def overlay(src, out, key, value):
    src = Path(src).resolve()
    prefix = f"file://{src}/"
    cfg = icechunk.RepositoryConfig.default()
    cfg.set_virtual_chunk_container(icechunk.VirtualChunkContainer(prefix, icechunk.local_filesystem_store(str(src))))
    repo = icechunk.Repository.create(icechunk.local_filesystem_storage(str(out)), cfg,
                                      authorize_virtual_chunk_access={prefix: LOCAL})
    session = repo.writable_session("main")
    store = session.store
    buf = default_buffer_prototype().buffer
    for d, _, files in os.walk(src):
        for f in files:
            p = Path(d) / f
            k = str(p.relative_to(src))
            if f == "zarr.json":
                meta = json.loads(p.read_bytes())
                meta.pop("consolidated_metadata", None)  # icechunk doesn't use it
                sync(store.set(k, buf.from_bytes(json.dumps(meta).encode())))
            else:  # a chunk (anndata 0.13 default: a whole shard file) -> virtual ref
                store.set_virtual_ref(k, f"file://{p}", offset=0, length=p.stat().st_size)
    ad.io.write_elem(zarr.open_group(store, mode="r+")["obsm"], key, value)
    return session.commit(f"add obsm/{key}")


def read(out):
    """Read-only zarr store for ad.read_zarr / read_lazy. Authorizes the repo's own file:// containers."""
    storage = icechunk.local_filesystem_storage(str(out))
    vccs = icechunk.Repository.fetch_config(storage).virtual_chunk_containers
    repo = icechunk.Repository.open(storage, authorize_virtual_chunk_access={p: LOCAL for p in vccs})
    return repo.readonly_session("main").store
