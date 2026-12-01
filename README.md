# anndata-virtual-steps

Declared AnnData fields for pipeline steps (scanpy, squidpy, …), outputs that hold only what a step wrote, and VirtualiZarr references instead of copies.

Each step (nf-core scverse module) states which AnnData fields it **reads** and **writes**:
- An immutable **base** (h5ad or zarr, outside `work/`) is never copied.
- Each step writes an **output**: a zarr AnnData holding the obs/var names (so the shape) plus **only the
  fields that step wrote**. For PCA that's `[obsm, pca]`, `[varm, pca]` and `[uns, pca]`. `ad.read_zarr("scanpy_pca.zarr")` works on its own.
- Later steps read base + outputs lazily.
- **`ANNDATA_VIRTUALCOMPOSE`** turns base + outputs into one AnnData made of VirtualiZarr references (a readable kerchunk JSON, no data copied). Further
  steps can run on top of it as long as their alignment doesn't require obs/var reindexing.

## What can be done

- Run scanpy and squidpy steps that write only their own fields. `uv run pytest` (`dev/test_declarations.py`) checks every declaration, as
  the plugin resolves it, against what the tool really reads and writes.
- Catch a miswired pipeline (e.g. UMAP before neighbors) before any job is submitted, with the missing fields named.
- Subset, reorder or repeat cells/genes with `ANNDATA_SELECT` (a list of obs or var names): base + outputs become a new base, and the
  pipeline continues from it. Filtering is an ordinary step that lists the names to keep (`SCANPY_FILTER_CELLS`), then SELECT.
  Repeated names are an error unless `make_unique: true`.
- Compose base + outputs into one AnnData (`ANNDATA_VIRTUALCOMPOSE`) and keep running steps on top of it: outputs of steps that
  don't reindex, on non-overlapping fields, compose across consecutive steps.
- Concatenate samples along obs without copying (`ANNDATA_VIRTUALCONCAT`).

## What's different than nf-core:

Modules follow nf-core's draft spec for static types and records ([nf-core/website#4527](https://github.com/nf-core/website/pull/4527),
canary [nf-core/modules#13798](https://github.com/nf-core/modules/pull/13798)): `nextflow.enable.types = true`, one record in, one record out,
versions on the `versions` topic, `ext.prefix` defaulting to the `output_prefix` field. A full module: [`modules/local/scanpy/pca/`](modules/local/scanpy/pca/)
(`main.nf`, `meta.yml`, `templates/pca.py`); local until upstreamed.

1. **An `anndata:` section in each scverse module's `meta.yml`**: its params and the fields it reads and writes, templated by
   those params. A field id is anndata.acc's JSON list (`A.to_json`): `[obsm, pca]`, `[obs, batch]`, `[layers, null]` for X, `[uns, key]`;
   no dot strings, so keys with dots are never ambiguous. Syntax: the plugin's README, "Declared fields for pipeline steps"; example:
   [`modules/local/scanpy/pca/meta.yml`](modules/local/scanpy/pca/meta.yml). The params are typed fields of the module's input record
   (`n_comps: Integer?`, `use: List`, `mask: List?`, `out: List`; `?` = may be null, null = none). The template gets the resolved declaration
   as JSON and `anndata_fields.step` runs the tool with field-valued params as anndata.acc refs (`sc.pp.pca(adata, use=A.layers["log1p"], ...)`).
2. **Every naming param is explicit** (`use`, `out`, …), so field names never come from tool defaults. Default names follow
   scanpy's v2 preset: `[obsm, pca]`, `[obsm, umap]`, `[obsp, neighbors]`.
3. **A module's output is an output store**: obs/var names plus only its declared writes (annotations stay in the base), with root attr
   `anndata_output = {fields, base (hash of obs/var names), params}`.
4. **Channels carry `AnnDataView` records**: `id`, `meta`, `base`, `outputs`, and the tracked `fields`, `shapes`, `n_vars` (from the base's
   metadata at pipeline start, then each step's declared writes). The tracking is in top-level fields, not `meta`, which modules must not
   read. The workflow adds a step's params to the record it passes (`s + record(n_comps: 30, …)`); the module's output record drops them.
   One `anndataStep(moduleDir, [id, fields, shapes], params)` call checks a module's reads before submission and gives the fields after it;
   `ANNDATA_VIRTUALCONCAT` also checks `n_vars` and the shapes of what it concatenates (a function in its `main.nf`). Modules never change
   obs/var; only `ANNDATA_SELECT` does, returning a new base with no outputs (`n_vars` unknown after a var selection, since the names are data).
   These checks live in nictru's Nextflow plugin [nf-anndata](https://github.com/nictru/nf-anndata), with the functions from
   [selmanozleyen/nf-anndata#1](https://github.com/selmanozleyen/nf-anndata/pull/1) (`anndataMeta`, `anndataStep`, `declaration`); the demo
   pins `nf-anndata@0.6.0` as if that PR were released.
5. **Shared steps** `ANNDATA_SELECT`, `ANNDATA_VIRTUALCONCAT`, `ANNDATA_VIRTUALCOMPOSE` and `ANNDATA_MATERIALIZE` as modules (`anndata/...`), written with annbatch's sharded layout where they write a base (chunks along obs only, which concat needs). Their references point into the base and `work/`, so they are valid
   only while those files exist; `ANNDATA_MATERIALIZE` writes the one full copy that gets published.

## Needs to be upstreamed

- `VirtualiZarr` on branch **`anndata`**, for fixes not upstream yet ([`upstream/virtualizarr-anndata-branch.md`](upstream/virtualizarr-anndata-branch.md)).
- Uns support in `anndata.acc`.
- Squidpy accessor adoption.
- Anndata fixes for "lazy reader trips on zarr's rectilinear chunk refusal" ([`upstream/anndata-rectilinear-branch.md`](upstream/anndata-rectilinear-branch.md)).
- https://github.com/zarr-developers/VirtualiZarr/issues/1111 copy last chunk concat idea.

## Open questions

- **var_names identity before submission.** Concat checks `n_vars` and shapes from metadata; equal counts with different genes or order are only
  caught when the concat task starts (the names are data). Carrying a hash of `var_names` in `meta`, computed once per base at start, would move
  that earlier at the cost of reading each var index once.

## Run it

```bash
uv sync                                                                 # needs ../VirtualiZarr (branch anndata) and ../anndata-rectilinear
make -C ../nf-anndata install    # nf-anndata 0.6.0 = nictru/nf-anndata + PR #1 (branch anndata-fields), until released (JDK 17+)
nextflow run . --help
nextflow run . --input assets/samplesheet.csv --outdir results             # the good chain
nextflow run . --entry MISWIRED --input assets/samplesheet.csv --outdir results  # UMAP first: fails before submitting anything
nextflow run . --input dev/samplesheet_misaligned.csv --outdir results_bad # 500 vs 400 genes: concat fails before submission
uv run pytest                                                           # declarations vs the tools, outputs, SELECT, compose, concat
dev/demo.sh                                                             # all of the above (+ -resume) -> dev/demo.log
nextflow run . -profile conda ...                                       # each module's environment.yml instead of the uv venv
```

The good chain: per sample `SCANPY_FILTER_CELLS` → `ANNDATA_SELECT` → `ANNDATA_VIRTUALCONCAT` → `SCANPY_PCA` → `SCANPY_NEIGHBORS` → `SQUIDPY_SPATIAL_NEIGHBORS_RADIUS` →
`ANNDATA_VIRTUALCOMPOSE` → `SCANPY_UMAP` → `ANNDATA_MATERIALIZE`. `results/` gets one self-contained AnnData; refs and output stores
stay in `work/`.
