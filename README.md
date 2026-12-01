# anndata-virtual-steps

Declared AnnData fields for pipeline steps (scanpy, squidpy, …), outputs that hold only what a step wrote, and VirtualiZarr references instead of copies.

Each step (nf-core scverse module) states which AnnData fields it **reads** and **writes**:
- An immutable **base** (h5ad or zarr, outside `work/`) is never copied.
- Each step writes an **output**: a self-sufficient zarr AnnData holding the base's annotations (obs/var, so names and shape) plus **only the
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
- Compose base + outputs into one AnnData (`ANNDATA_VIRTUALCOMPOSE`) and keep running steps on top of it.
- Concatenate samples along obs without copying (`ANNDATA_VIRTUALCONCAT`).

## Conventions nf-core would need to adopt

A full module in that shape: [`modules/nf-core/scanpy/pca/`](modules/nf-core/scanpy/pca/) (`main.nf`, `meta.yml`, `templates/pca.py`).

1. **An `anndata:` section in each scverse module's `meta.yml`.** A field id is anndata.acc's JSON list (`A.to_json`): `[obsm, pca]`,
   `[obs, batch]`, `[layers, null]` for X, `[uns, key]`. No dot strings, so keys with dots are never ambiguous. Entries are templated by the
   module's params:
   ```yaml
   anndata:
     params: [n_comps, use, mask, out]     # all passed explicitly; null means "none"
     reads:
       - field: ${use}                      # exactly ${p}: p's value, e.g. [layers, log1p]
       - field: ${mask}                     # dropped when mask is null
     writes:
       - {field: "${out}", shape: [n_obs, "${n_comps}"]}
       - {field: [varm, "${out[1]}"]}       # ${p[i]}: element i of a field-valued param
       - field: [uns, "${out[1]}"]
   ```
   The plugin resolves this; a module passes the result to its template as JSON, and `anndata_fields.step` runs the tool with field-valued
   params as anndata.acc refs (`sc.pp.pca(adata, use=A.layers["log1p"], ...)`) and writes the output store.
2. **Every naming param is explicit** (`use`, `out`, …), so field names never come from tool defaults. Default names follow
   scanpy's v2 preset: `[obsm, pca]`, `[obsm, umap]`, `[obsp, neighbors]`.
3. **A module's output is an output store**: base obs/var plus only its declared writes, with root attr
   `anndata_output = {fields, base (hash of obs/var names), params}`.
4. **Channels carry `[meta, base, outputs]`; `meta` has `fields`, `shapes`, `n_obs`, `n_vars`** (from the base's zarr metadata at pipeline
   start, then each step's declared writes). A module checks its reads against `meta.fields` before submission and emits `meta + writes`;
   `ANNDATA_VIRTUALCONCAT` also checks `n_vars` and the shapes of what it concatenates (a function in its `main.nf`). Modules never change obs/var; only `ANNDATA_SELECT` does, emitting
   `[meta, new_base, []]` with `n_obs` (or `n_vars`) unknown, since the name list is data.
   These checks live in nictru's Nextflow plugin [nf-anndata](https://github.com/nictru/nf-anndata), with the functions from
   [selmanozleyen/nf-anndata#1](https://github.com/selmanozleyen/nf-anndata/pull/1) (`anndataMeta`, `declaration`, `withWrites`); the demo
   pins `nf-anndata@0.6.0` as if that PR were released.
5. **Shared steps** `ANNDATA_SELECT`, `ANNDATA_VIRTUALCONCAT`, `ANNDATA_VIRTUALCOMPOSE` and `ANNDATA_MATERIALIZE` as nf-core modules (`anndata/...`). Their references point into the base and `work/`, so they are valid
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
nextflow run dev/miswired.nf --input assets/samplesheet.csv --outdir results  # UMAP first: fails before submitting anything
nextflow run . --input dev/samplesheet_misaligned.csv --outdir results_bad # 500 vs 400 genes: concat fails before submission
uv run pytest                                                           # declarations vs the tools, outputs, SELECT, compose, concat
dev/demo.sh                                                             # all of the above (+ -resume) -> dev/demo.log
```

The good chain: per sample `SCANPY_FILTER_CELLS` → `ANNDATA_SELECT` → `ANNDATA_VIRTUALCONCAT` → `SCANPY_PCA` → `SCANPY_NEIGHBORS` → `SQUIDPY_SPATIAL_NEIGHBORS_RADIUS` →
`ANNDATA_VIRTUALCOMPOSE` → `SCANPY_UMAP` → `ANNDATA_MATERIALIZE`. `results/` gets one self-contained AnnData; refs and output stores
stay in `work/`.

## Layout (nf-core pipeline shape)

```
main.nf, nextflow.config, nextflow_schema.json   entry, params, CLI/--help (nf-schema)
assets/                                          samplesheet + its schema
conf/modules.config                              publishDir per process
workflows/anndata_steps.nf                       the chain
modules/nf-core/<tool>/<name>/                   main.nf, meta.yml (+ anndata:), environment.yml, templates/<name>.py
modules/nf-core/anndata/{select,virtualconcat,virtualcompose,materialize}/   main.nf, meta.yml, environment.yml
subworkflows/local/utils_nfcore_anndatasteps_pipeline/   PIPELINE_INITIALISATION: --help, validation, samplesheet, base metadata
src/anndata_fields/                              the helper module templates import (field ids, step, open_view, write_output)
bin/                                             anndata_select.py, virtual_compose.py, virtual_concat.py, materialize.py
dev/                                             test_declarations.py (+ declarations.nf), miswired.nf, make_data.py, demo.sh
```
