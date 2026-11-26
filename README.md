# zarr-overlay-demo

Question: can a pipeline step "add" a field (`obsm["X_pca"]`) to an AnnData zarr store **without
copying the input**, so the output still opens as one normal AnnData, and is that safe under Nextflow?

Short answer: **yes on a POSIX filesystem (Lustre) with a symlink overlay.** It reads back identically,
`-resume` behaves, and downstream tasks read it fine. The catch is that the output is only valid while the
input it points at exists. Icechunk virtual refs work too, but the output is no longer a plain zarr path,
so they only pay off on object storage. VirtualiZarr's own writer fails on AnnData, but its parsers plus a 25-line xarray-free writer work, and that also virtualizes existing `.h5ad` files.

Versions: anndata 0.13.4, zarr 3.4.2, icechunk 2.4.0, virtualizarr 2.8.0, Nextflow 26.10.2, macOS APFS
(local POSIX; Lustre symlink semantics are the same).

## Approaches

| | how | file |
|---|---|---|
| full copy | `read_zarr` → add obsm → `write_zarr` (nf-core convention today) | `bench.py` |
| **symlink overlay** | `out/` = real dir. Every top-level element (`X`, `obs`, `var`, `layers`, `uns`, …) and every existing `obsm/*` is a symlink to the *resolved* input path. Only `obsm/X_pca/`, `obsm/zarr.json` and the root `zarr.json` are real. Root is re-consolidated (`zarr.consolidate_metadata`), because anndata 0.13 writes consolidated metadata into the root `zarr.json`. Nothing is ever written through a symlink. | `overlay.py` (~25 lines) |
| **Icechunk virtual refs** | VirtualiZarr's parser (`ZarrParser`, or `HDFParser` for `.h5ad`) turns the input into chunk references (file, offset, length). Our own xarray-free writer (`write_manifest_group`, about 25 lines) writes that tree into an Icechunk repo: metadata plus virtual refs, with tiny inlined chunks such as HDF5 strings stored natively. The new array is written natively, then committed. anndata 0.13 writes **sharded** arrays, so one ref = one whole shard file, and the sharding codec does sub-shard reads through byte ranges. | `icechunk_overlay.py` |
| VirtualiZarr | `ZarrParser` → `ManifestStore` → `.to_virtual_datatree()` → `.vz.to_icechunk()` | `virtualizarr_try.py` |

## Results: 200k × 2k sparse X (40M nnz) + `layers["log1p"]`, categorical obs, 168 MB input, PCA with 50 components

`uv run python bench.py data/input.zarr data/subset.txt` (output in `bench.log`):

| method | bytes written | % of full copy | time | `read_zarr` identical + X_pca | `read_lazy` (X row slice, categorical obs, X_pca) |
|---|---|---|---|---|---|
| full copy (`write_zarr`) | 205.2 MB | 100% | 3.1 s | ✅ | ✅ |
| symlink overlay | 37.2 MB | 18% | 0.1 s | ✅ | ✅ |
| Icechunk virtual refs | 37.1 MB | 18% | 0.1 s | ✅ | ✅ |

- Almost all of the overlay's 37 MB is X_pca itself (200k × 50 float32). The overlay overhead is **under 0.1 MB**
  (metadata, links or manifests), and it does **not grow with the input**. A full copy grows linearly with input
  size, so on a 300 GB store the full copy costs 300 GB and the overlay still costs the same few KB plus X_pca.
- The input tree hash is checked before and after all runs and is unchanged.
- "Identical" means X (sparse), obs (incl. categoricals), var, uns and the existing obsm are equal, and the new obsm equals the computed embedding.

### VirtualiZarr: the parser works, the writer doesn't (`virtualizarr_try.py`)

1. `ZarrParser` / `HDFParser` → `ManifestStore`: **works**. It handles nested groups, sharded v3 arrays and
   h5ad, and keeps all AnnData attributes.
2. VirtualiZarr's writer (`ManifestStore.to_virtual_datatree()` → `.vz.to_icechunk()`) **fails** with
   `KeyError: Zarr object is missing the dimension_names metadata which is required for xarray`. It goes
   through xarray, and AnnData's encoding (sparse `X/{data,indices,indptr}`, categorical
   `codes/categories`, `_index`, `uns`) has no dimensions. `to_virtual_dataset(group=...)` fails with
   `ManifestStore does not yet support nested groups`.
3. **Fix: skip xarray.** `icechunk_overlay.write_manifest_group` walks the `ManifestGroup` tree, writes each
   group's and array's `zarr.json`, and reuses VirtualiZarr's own `write_manifest_to_icechunk` for the
   chunks. Two AnnData-specific fixes were needed:
   - Chunk keys are forced to `/` separators, because Icechunk rejects `c.1`.
   - HDFParser collapses 1-element attribute arrays to scalars (a netCDF habit, `v.size == 1 → v.flatten()[0]`).
     A one-column dataframe's `column-order: ["gene_type"]` becomes `"gene_type"`, and anndata then iterates
     its characters. The writer turns it back into a list. This is worth an upstream issue.

### Virtual AnnData from `.zarr` **and `.h5ad`** (`uv run python virtualize_check.py data/input.zarr data/input.h5ad data/input_gz.h5ad`, output in `virtualize.log`)

| source | source size | repo bytes written (X_pca ≈ 37 MB of it) | time | `read_zarr` identical + new obsm | `read_lazy` (X rows, obs) |
|---|---|---|---|---|---|
| `input.zarr` (v3, sharded) | 168 MB | 37.1 MB | 0.2 s | ✅ | ✅ |
| `input.h5ad` (uncompressed) | 655 MB | 39.9 MB | 0.3 s | ✅ | ✅ |
| `input_gz.h5ad` (gzip) | 216 MB | 40.0 MB | 0.4 s | ✅ | ✅ |

- **An existing h5ad opens as a zarr AnnData without converting it.** X, layers and the categorical codes are
  virtual refs into the HDF5 file. The variable-length strings (obs/var names, categories) live in HDF5's
  global heap, can't be referenced, and are stored natively. That is about 3 MB here, roughly the size of the
  obs names.
- **It fails safely.** References carry the source's modification time. After `touch`ing the source, reads
  fail with `the checksum of the object owning the virtual chunk has changed`. Symlinks would silently read
  the new data.

## Nextflow (`nf/`)

`nf/main.nf`: `MAKE_INPUT` (upstream step, so its output lives in `work/`) → `SUBSET` (list of obs names) →
`ADD_PCA` (sklearn PCA fit on the subset, project all, output = overlay) → `CHECK` (downstream: `read_zarr` +
`read_lazy` on the staged overlay). `nf/experiments.sh` reproduces everything below. Its output is in
`nf/experiments.log`.

| check | result |
|---|---|
| downstream process gets the overlay as `path(...)` | ✅ reads correctly with `read_zarr` and `read_lazy`. Nextflow stages `pca.zarr` as a symlink to ADD_PCA's dir, and the absolute links inside it resolve. |
| `-resume`, nothing changed | ✅ `cached=4` |
| `-resume`, upstream input changed | ✅ all 4 tasks rerun |
| `-resume`, an external input dir modified **in place** (deep chunk rewritten) | ⚠️ **stale cache** (`cached=3`). The default `cache` mode hashes a directory by its own path/size/mtime, so a chunk changed deep inside doesn't invalidate it. `touch` on the top dir does. This isn't specific to overlays; it applies to any zarr input. Use `cache 'deep'` (reads all bytes) or treat inputs as immutable. |
| `publishDir mode: 'copy'` | Follows the symlinks and **materializes a full, self-contained copy** (20 MB published vs 3.6 MB real files in the task dir, 0 links). This is correct, but you pay the full copy at publish time. |
| `publishDir mode: 'link'` | ❌ **Nextflow bug: silently broken.** The hard-link walker recurses into the symlinked dirs (`pca.zarr/obsp/obsp/obsp/…`, 193 levels) until `File name too long`. That gets logged only at DEBUG, the run reports `SUCCESS`, and the published dir holds 0 files. |
| `publishDir mode: 'symlink'` | Publishes a link to the task dir, so it carries the same lifetime problem as below. |
| upstream task dir removed (`nextflow clean`, `cleanup = true`, scratch purge) | ❌ The overlay in `work/` and the `symlink`-published one become unreadable (`Error raised while reading key 'cell_type'…`). The `copy`-published one is fine. `-resume` then reruns MAKE_INPUT into the **same** hash dir and reruns everything downstream (new mtime). Because the hash dir is the same, an older overlay that pointed there silently resolves to the *new* data. |
| Icechunk mode | Same Nextflow behaviour, but `publishDir copy` copies only the 3.6 MB repo, not the data, because the refs are absolute `file://` paths. Plain `ad.read_zarr(path)` fails (`GroupNotFoundError`); every consumer has to open it through Icechunk and authorize the `file://` container (`icechunk_overlay.read`). Removing the upstream dir breaks it, just like symlinks. Icechunk also warns that local-filesystem storage is not safe for concurrent commits. |

Not tested: containers. In Docker or Singularity, the links/refs resolve only if the input's real path is
mounted in the container. Work-dir inputs usually are, but an external `/lustre/...` input must be bind-mounted.

## Recommendation

1. **Within a pipeline on Lustre: the symlink overlay is safe and cheap.** It needs a few KB plus the new array,
   about 0.1 s, gives one normal AnnData path, works with `read_lazy`, and `-resume` is correct. Nextflow's
   rule that a process must not modify its inputs is respected, because nothing is written through a link.
   Rules:
   - Link to **resolved absolute** paths, as `overlay.py` does.
   - Don't run `cleanup = true` or `nextflow clean` on upstream tasks while their overlays are still in use.
   - Never `publishDir mode: 'link'` an overlay (Nextflow bug above).
   - Publish only **final** outputs, with `mode: 'copy'`. That is the single place where you pay for a full,
     self-contained store. Don't publish every intermediate step.
2. **For the nf-core module (scanpy/pca):** keep the module's canonical output as the **small store with only
   `obsm/X_pca`** (fit on a subset, write only the embedding). It is portable (S3, containers, no hidden
   dependency on another task's lifetime), and that matters more for a shared module than a single-path
   output. The overlay is a cheap *local* convenience on top: base + small store → overlay is a
   metadata-only operation (symlink `obsm/X_pca` from the small store instead of writing it). A pipeline or a
   downstream module that needs one AnnData path can build it in milliseconds when it needs it. Shipping
   overlays as nf-core module outputs would make every published result depend on `work/`.
3. **Icechunk virtual refs** only win on **object storage**. There the refs can be `s3://…` and the repo lives on
   S3 too, and you get versioning/transactions. On Lustre they cost the same bytes as symlinks but every
   reader needs Icechunk plus container authorization, so plain `read_zarr(path)` is lost. The exception is
   **existing h5ad files**: virtualizing them gives a lazily readable zarr AnnData with no conversion copy.
   Use VirtualiZarr's parsers with the xarray-free writer here, not `.vz.to_icechunk`.

## Run it

```bash
uv sync
uv run python make_data.py            # data/input.zarr (200k x 2k)
uv run python -c "import numpy as np, anndata as ad; n=ad.read_zarr('data/input.zarr').obs_names; np.savetxt('data/subset.txt', np.random.default_rng(1).choice(n, 20000, replace=False), fmt='%s')"
uv run python bench.py data/input.zarr data/subset.txt
uv run python virtualizarr_try.py
uv run python -c "import anndata as ad; a=ad.read_zarr('data/input.zarr'); a.write_h5ad('data/input.h5ad'); a.write_h5ad('data/input_gz.h5ad', compression='gzip')"
uv run python virtualize_check.py data/input.zarr data/input.h5ad data/input_gz.h5ad
cd nf && ./experiments.sh             # needs ~/.local/bin/nextflow (or NF=...)
```

## Prior work (searched Nov 2026)

- **[mahesh-panchal/nf-icechunk-records](https://github.com/mahesh-panchal/nf-icechunk-records)** is the closest
  prior work. It is a prototype that needs Nextflow ≥ 26.10 records. One Icechunk repo is threaded through
  the stages as `record(id, repo, snapshot)`. Each stage commits only its new data on its own branch, created
  from the parent snapshot. `-resume` keys on the *snapshot id*, and `checkRef` checks that the snapshot still
  exists. It uses **native chunks only (no virtual refs)** and the local FS only, and it assumes a single
  committer: parallel tiles fork sessions and a GATHER step merges them. It does no GC, and keeping the store
  in `work/` means cleanup deletes the data.
- Icechunk's own guide to "virtually ingesting" existing Zarr ([icechunk.io/…/guides/zarr](https://icechunk.io/en/stable/guides/zarr/))
  goes through VirtualiZarr `open_virtual_dataset(..., parser=ZarrParser())` → `.vz.to_icechunk()`. That is the
  xarray path that breaks for AnnData (above). The guide also says the repo depends on the source store
  continuing to exist.
- No nf-core module or discussion does this for AnnData yet. The zarr scanpy/pca work is
  [nf-core/modules#11697](https://github.com/nf-core/modules/pull/11697) under nf-core/modules#11559.

**The feature these suggest** combines the two: virtually ingest the input AnnData once (`icechunk_overlay.py`
already does this for `.zarr` and `.h5ad`, using VirtualiZarr parsers without xarray), then thread `(repo, snapshot)`
through the processes the way nf-icechunk-records does. Each step commits only its new field, and the snapshot
id gives `-resume` a real content version, which fixes the stale-cache-on-in-place-edit problem above. It is
still not a drop-in for nf-core modules: they exchange `path` outputs, every reader needs Icechunk, the local FS
allows one committer at a time, and the virtual refs still pin the original input's lifetime.
