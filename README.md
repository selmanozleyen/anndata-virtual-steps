# anndata-virtual-steps

Pipeline steps on AnnData zarr stores (scverse / nf-core) that **never copy the input**:

- Each step declares the fields it reads and writes (`meta.yml`, `anndata:` section; field paths are anndata accessor strings like `obsm.pca`).
- Each step writes an **output**: a normal AnnData with the base's obs/var and only the fields it wrote (`pca.zarr` = `obsm.pca`, `varm.pca`, `uns.pca`).
- `VIRTUAL_COMPOSE` combines base + outputs into one AnnData made of **VirtualiZarr references** (a kerchunk JSON of `[file, offset, length]`), copying no data. Later steps
  run on top of it.
- Nextflow carries the available fields in `meta.fields` and fails a miswired step before submitting it.

Everything is in [`declarative/`](declarative/README.md): declaration syntax, Python helpers, the Nextflow demo, what scanpy 1.13 actually reads and writes,
and open questions.

```bash
uv sync                                                    # needs ../VirtualiZarr on branch `anndata` (see declarative/README.md)
uv run python make_data.py 2000 500 data/small.zarr
cd declarative && ./demo.sh                                # check + Nextflow good/miswired chains -> demo.log
```

## Caveats for references into Nextflow work dirs

These were measured in earlier experiments in this repo (see git history before `anndata-virtual-steps`). They apply to any output that points into another task's files:
- The composed refs are valid only while the base and the outputs exist. `nextflow clean` or `cleanup = true` breaks them, and kerchunk refs don't detect changed files.
- `publishDir mode: 'copy'` copies only the JSON. To publish something self-contained, materialize it: `ad.read_zarr(read(out)).write_zarr(...)`.
- `-resume` hashes a directory input by its own path, size and mtime, so a chunk changed in place inside it doesn't invalidate the cache. Treat bases as immutable, or use `cache 'deep'`.
- In containers, the referenced paths (e.g. an external `/lustre/...` base) must be bind-mounted.

[`upstream/`](upstream/) holds drafted VirtualiZarr issues; the fixes themselves are on the local VirtualiZarr branch `anndata`.
