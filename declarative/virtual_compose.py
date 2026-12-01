"""VIRTUAL_COMPOSE: base + deltas -> one Icechunk AnnData whose chunks are virtual refs into them.

Nothing is copied: VirtualiZarr parses the base (.zarr or .h5ad) and each delta into chunk refs, and the
xarray-free writer in ../icechunk_overlay.py writes them into one repo. Only the delta fields in each delta's
`provides` are grafted in (obs/var columns appended to column-order). Read it with icechunk_overlay.read(out).
Valid only while the base and delta files exist (Icechunk checks their mtimes on read).

usage: virtual_compose.py OUT.icechunk BASE [DELTA ...]
"""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from icechunk_overlay import LOCAL, parse, read, write_manifest_array, write_manifest_group  # first: sets ICECHUNK_LOG
import anndata as ad, icechunk, zarr
from fields import split


def virtual_compose(out, base, deltas=()):
    srcs = [Path(p).resolve() for p in (base, *deltas)]
    prefixes = sorted({f"file://{p.parent}/" for p in srcs})
    cfg = icechunk.RepositoryConfig.default()
    for p in prefixes:
        cfg.set_virtual_chunk_container(icechunk.VirtualChunkContainer(p, icechunk.local_filesystem_store(p[7:])))
    repo = icechunk.Repository.create(icechunk.local_filesystem_storage(str(out)), cfg,
                                      authorize_virtual_chunk_access={p: LOCAL for p in prefixes})
    session = repo.writable_session("main")
    store = session.store
    write_manifest_group(parse(srcs[0]), store)
    root = zarr.open_group(store, mode="r+")
    for d in srcs[1:]:
        tree = parse(d)
        for path in zarr.open_group(d, mode="r").attrs["anndata_delta"]["provides"]:
            slot, key = split(path)
            if slot == "X":
                raise NotImplementedError(f"{d}: a delta X would shadow the base X")  # ponytail: delete base X nodes first if needed
            if slot not in root:
                ad.io.write_elem(root, slot, {})
            if key in root[slot]:
                raise ValueError(f"{path} from {d} already exists in the composed store")
            node = tree.groups[slot]
            (write_manifest_group if key in node.groups else write_manifest_array)(
                node.groups.get(key) or node.arrays[key], store, f"{slot}/{key}")
            if slot in ("obs", "var"):
                g = root[slot]
                g.attrs["column-order"] = [*g.attrs["column-order"], key]
    return session.commit(f"virtual compose of {srcs[0].name} + {len(deltas)} deltas")


if __name__ == "__main__":
    out, base, *deltas = sys.argv[1:]
    print(out, virtual_compose(out, base, deltas))
