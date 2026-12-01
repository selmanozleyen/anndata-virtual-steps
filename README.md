# anndata-virtual-steps

Declared AnnData fields for pipeline steps (scanpy, squidpy, …), outputs that hold only what a step wrote, and VirtualiZarr references instead of copies.

Each step (nf-core scverse module) states which AnnData fields it **reads** and **writes**:
- An immutable **base** (h5ad or zarr, outside `work/`) is never copied.
- Each step writes an **output**: a self-sufficient zarr AnnData holding the base's annotations (obs/var, so names and shape) plus **only the
  fields that step wrote**. For PCA that's `obsm.pca`, `varm.pca` and `uns.pca`. `ad.read_zarr("scanpy_pca.zarr")` works on its own.
- Later steps read base + outputs lazily.
- **`ANNDATA_VIRTUALCOMPOSE`** turns base + outputs into one AnnData made of VirtualiZarr references (a readable kerchunk JSON, no data copied). Further
  steps can run on top of it as long as their alignment doesn't require obs/var reindexing.

## What can be done

- Run scanpy and squidpy steps that write only their own fields. `dev/check_declarations.py` checks every declaration against what the tool really
  reads and writes.
- Catch a miswired pipeline (e.g. UMAP before neighbors) before any job is submitted, with the missing fields named.
- Subset, reorder or repeat cells/genes with `ANNDATA_SELECT` (a list of obs or var names): base + outputs become a new base, and the
  pipeline continues from it. Filtering is an ordinary step that lists the names to keep (`SCANPY_FILTER_CELLS`), then SELECT.
  Repeated names are an error unless `make_unique: true`.
- Compose base + outputs into one AnnData (`ANNDATA_VIRTUALCOMPOSE`) and keep running steps on top of it.
- Concatenate samples along obs without copying (`ANNDATA_VIRTUALCONCAT`).

## Conventions nf-core would need to adopt

A full module in that shape: [`modules/nf-core/scanpy/pca/`](modules/nf-core/scanpy/pca/) (`main.nf`, `meta.yml`, `templates/pca.py`).

1. **An `anndata:` section in each scverse module's `meta.yml`.** Fields are anndata accessor strings (`X`, `layers.counts`, `obs.batch`,
   `obsm.pca`, `uns.<key>`), templated by the module's params:
   ```yaml
   anndata:
     params: [n_comps, use, mask, out]     # all passed explicitly; null means "none"
     reads:
       "${use}": {}
       "${mask}": {}                        # dropped when mask is null
     writes:
       "${out}": {shape: [n_obs, "${n_comps}"]}
       "varm.${out#*.}": {}                 # ${p#*.} = the key of a field-valued param
       "uns.${out#*.}": {}
   ```
2. **Every naming param is explicit** (`use`, `out`, …, e.g. via `ext.args`), so field names never come from tool defaults. Default names follow
   scanpy's v2 preset: `obsm.pca`, `obsm.umap`, `obsp.neighbors`.
3. **A module's output is an output store**: base obs/var plus only its declared writes, with root attr
   `anndata_output = {fields, base (hash of obs/var names), params}`.
4. **Channels carry `[meta, base, outputs]`; `meta` has `fields`, `shapes`, `n_obs`, `n_vars`** (from the base's zarr metadata at pipeline
   start, then each step's declared writes). A module checks its reads against `meta.fields` before submission and emits `meta + writes`;
   concat also checks `n_vars` and the shapes of what it concatenates. Modules never change obs/var; only `ANNDATA_SELECT` does, emitting
   `[meta, new_base, []]` with `n_obs` (or `n_vars`) set from its name list.
   These checks are a Nextflow plugin ([`plugins/nf-anndata`](plugins/nf-anndata/src/main/groovy/selmanozleyen/plugin/AnndataExtension.groovy)),
   like nf-schema, so modules only `include { checkFields } from 'plugin/nf-anndata'`.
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
make -C plugins/nf-anndata install                                      # the nf-anndata plugin into ~/.nextflow/plugins (JDK 17+)
nextflow run . --help
nextflow run . --input assets/samplesheet.csv --outdir results             # the good chain
nextflow run . --input assets/samplesheet.csv --outdir results --miswired  # UMAP first: fails before submitting anything
nextflow run . --input dev/samplesheet_misaligned.csv --outdir results_bad # 500 vs 400 genes: concat fails before submission
dev/demo.sh                                                             # all of the above + the declaration check -> dev/demo.log
```

The good chain: per sample `SCANPY_FILTER_CELLS` → `ANNDATA_SELECT` → `ANNDATA_VIRTUALCONCAT` → `SCANPY_PCA` → `SCANPY_NEIGHBORS` → `SQUIDPY_SPATIAL_NEIGHBORS_RADIUS` →
`ANNDATA_VIRTUALCOMPOSE` → `SCANPY_UMAP` → `ANNDATA_MATERIALIZE`. `results/` gets one self-contained AnnData; refs and output stores
stay in `work/`.

## Layout (nf-core pipeline shape)

```
main.nf, nextflow.config, nextflow_schema.json   entry, params, CLI/--help (nf-schema)
plugins/nf-anndata/                              Nextflow plugin: declaration, checkFields, withWrites, selectMeta, zarrMeta, checkConcat, concatMeta
assets/                                          samplesheet + its schema
conf/modules.config                              ext.prefix, publishDir per process
workflows/anndata_steps.nf                       the chain
modules/nf-core/<tool>/<name>/                   main.nf, meta.yml (+ anndata:), environment.yml, templates/<name>.py
modules/nf-core/anndata/{select,virtualconcat,virtualcompose,materialize}/   main.nf, meta.yml, environment.yml
subworkflows/local/utils_nfcore_anndatasteps_pipeline/   PIPELINE_INITIALISATION: --help, validation, samplesheet, base metadata
bin/                                             fields.py (helper the templates import), select.py, virtual_compose.py, virtual_concat.py
dev/                                             make_data.py, check_declarations.py, demo.sh
```
