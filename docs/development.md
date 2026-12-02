# Development

How the pipeline is built, for anyone adding a module or changing one.

## How it works

- **Declared fields.** Every module states which AnnData fields it reads and writes: PCA reads `[layers, log1p]` and writes
  `[obsm, pca]`, `[varm, pca]`, `[uns, pca]`. The pipeline tracks which fields exist after each step, so a step whose inputs don't
  exist fails when its task is created, before it is submitted.
- **Output stores.** A step writes a small zarr AnnData holding only the cell and gene names and the fields it wrote. The file it
  read (the *base*) is never rewritten; later steps read the base and the output stores together.
- **References instead of copies.** Concatenation and composition write [kerchunk](https://fsspec.github.io/kerchunk/) reference
  files: JSON that maps every zarr chunk to a byte range in an existing file. Only `ANNDATA_SELECT` (a new base per filtered file)
  and `ANNDATA_MATERIALIZE` (the result) copy data.
- **Filtering is two steps.** An ordinary step lists the cells to keep (`SCANPY_FILTER_CELLS`); `ANNDATA_SELECT` writes the new base.
  Selecting is the only thing that changes which cells or genes there are, so every other step's output store stays valid.

## Layout

```
main.nf, nextflow.config, nextflow_schema.json   entry point, parameters, --help and validation (nf-schema)
workflows/anndata_steps.nf                       the chain, with every step's settings
subworkflows/local/utils_nfcore_anndatasteps_pipeline/   input CSV -> one AnnDataView record per input file
modules/local/<tool>/<name>/                     main.nf, meta.yml (with an `anndata:` section), environment.yml, templates/
lib/AnnDataFields.groovy                         the field checks, run when a task is created
src/anndata_fields/                              Python helper the module templates import
conf/modules.config                              publishDir
dev/                                             tests, test data, demo
upstream/                                        notes on the library fixes this pipeline needs
```

## Fields

An AnnData field is written as anndata.acc's JSON form (`A.to_json`): `[slot, key]`. `[uns, key]` is our extension (anndata.acc
doesn't cover `uns` yet).

| field | in Python |
|---|---|
| `[layers, null]` | `adata.X` |
| `[layers, log1p]` | `adata.layers["log1p"]` |
| `[obs, batch]` | `adata.obs["batch"]` |
| `[obsm, pca]` | `adata.obsm["pca"]` |
| `[uns, pca]` | `adata.uns["pca"]` (top-level keys only) |

Lists instead of dotted strings, so a key that contains a dot is never ambiguous.

## A module's `anndata:` section

Every module that runs a tool declares, in its `meta.yml`, its parameters and the fields it reads and writes:

```yaml
anndata:
  params: [n_comps, use, mask, out]
  reads:
    - field: ${use}                                               # e.g. [layers, log1p]
    - field: ${mask}                                              # dropped when mask is null
  writes:
    - {field: "${out}", shape: [n_obs, "${n_comps}"]}             # e.g. [obsm, pca]
    - {field: [varm, "${out[1]}"], shape: [n_vars, "${n_comps}"]} # ${p[i]}: element i of a list param
    - field: [uns, "${out[1]}"]
```

- `${p}` alone is replaced by the parameter's value (a field, a number). `${p}` or `${p[i]}` inside a longer string is filled in as
  text (strings and integers only).
- An entry whose field names a `null` parameter is dropped, and so is one with `when: p` while `p` is `null`. A shape dimension that
  names a `null` parameter is left unknown.
- Every parameter in `params` must be passed, `null` included. Naming an undeclared parameter, a missing list element, or something
  that isn't a whole field (`[slot, key]`) is an error.
- `shape` uses `n_obs` and `n_vars` for dimensions aligned with cells and genes.

## Module shape

Modules follow nf-core's draft specification for static types and records
([nf-core/website#4527](https://github.com/nf-core/website/pull/4527)): `nextflow.enable.types = true`, one record in, one
record out, the tool version on the `versions` topic, and `ext.prefix` defaulting to the `output_prefix` field. Full example:
[`modules/local/scanpy/pca/main.nf`](../modules/local/scanpy/pca/main.nf).

```nextflow
input:
record(
    id: String, meta: Record?, base: Path, outputs: Set<Path>,     // the AnnData: a base and its output stores
    fields: List, shapes: Map, n_vars: Integer?,                   // what they hold
    n_comps: Integer?, use: List, mask: List?, out: List,          // this step's params (Type? = may be null)
    output_prefix: String?
)

script:
anndata = AnnDataFields.anndataStep(moduleDir, [id: id, fields: fields, shapes: shapes], [n_comps: n_comps, use: use, mask: mask, out: out])
template('pca.py')
```

`AnnDataFields.anndataStep` resolves the module's `anndata:` section with its parameters, and throws if a read isn't in `fields` or a
write would overwrite one. It runs while the task is created, so the run stops before anything is submitted. Its result has the
`fields` and `shapes` after the step (for the output record) and `decl_json`, which the template passes to the Python helper:

```python
step(json.loads(${anndata.decl_json}), "${base}", sorted(glob.glob("outputs/*")), "outputs/${task.ext.prefix}.zarr", sc.pp.pca)
```

`anndata_fields.step` builds an AnnData holding only the declared reads and calls `tool(adata, **params)`, so the names in
`anndata.params` must be the tool's keyword arguments. A parameter used whole as a field (`field: ${use}`) is passed as an
anndata.acc reference (`use=A.layers["log1p"]`); the others are passed as they are. A tool that takes keys rather than fields
(squidpy's `spatial_key="spatial"`) declares the field around the key (`[obsm, "${spatial_key}"]`); a tool whose API doesn't fit
gets a small wrapper in its template (see `filter_cells.py`). The output store gets exactly the declared writes; writing anything
else, or missing a declared field, is an error.

## Records between steps

Channels carry `AnnDataView` records, a *view* of one AnnData: a base plus its output stores (defined in
[`utils_nfcore_anndatasteps_pipeline`](../subworkflows/local/utils_nfcore_anndatasteps_pipeline/main.nf)):
`id`, `meta`, `base`, `outputs`, `fields`, `shapes`, `n_vars`. The workflow adds a step's parameters to the record it passes, and the
module's output record leaves them out:

```nextflow
neighbors = SCANPY_NEIGHBORS(pca.map { s -> s + record(n_neighbors: 15, use: ['obsm', 'pca'], out: ['obsp', 'neighbors']) })
```

`meta` is carried along but never read by modules, as the specification requires; the field tracking is in its own fields.

## The shared steps

| module | input → output |
|---|---|
| `ANNDATA_SELECT` | view + a list of obs (or var) names → a new base with those cells, in that order (repeats need `make_unique: true`) |
| `ANNDATA_VIRTUALCONCAT` | bases with the same genes → one kerchunk reference file; checks gene counts and shapes before running |
| `ANNDATA_VIRTUALCOMPOSE` | view → one kerchunk reference file over base + output stores |
| `ANNDATA_MATERIALIZE` | view → one self-contained zarr AnnData |

Bases (`ANNDATA_SELECT`, `ANNDATA_MATERIALIZE`, `dev/make_data.py`) are written with annbatch's `write_sharded`: chunks and shards
along cells only, which virtual concatenation needs.

## Adding a module

1. Copy a module, e.g. `modules/local/scanpy/umap/`. Rename the process, `name` in `meta.yml`, and the `ext.prefix` default
   (`${id}_<step>`; two steps with the same prefix on one base collide).
2. Change the tool call in the template, write the `anndata:` section, and add the parameters to the input record, to the
   `anndataStep` call and to `meta.yml`'s `input`.
3. Add the tool to `TOOLS` and a case to `CASES` in `dev/test_declarations.py`. The test runs the tool on only the declared reads
   and fails if the tool needs more, writes something undeclared, or the shapes differ.
4. Include and call it in `workflows/anndata_steps.nf` with its parameters: `MY_STEP(ch.map { s -> s + record(...) })`. Add
   user-facing parameters to `nextflow.config` and `nextflow_schema.json`, and its fields to [output.md](output.md).
5. Run `uv run pytest` and `nextflow lint`.

## Intermediate files

Everything before the last step stays in `work/`:

| file | written by | what it is |
|---|---|---|
| `<id>_filter_cells.zarr`, `<id>_filter_cells.obs_names.txt` | `SCANPY_FILTER_CELLS` | an output store with `obs["n_genes"]`, and the names of the cells to keep |
| `<id>_selected.zarr` | `ANNDATA_SELECT` | the input file with only the kept cells: a new base |
| `concat.json` | `ANNDATA_VIRTUALCONCAT` | the filtered files concatenated, as references into the `_selected.zarr` files |
| `concat_pca.zarr`, `concat_neighbors.zarr`, `concat_spatial_neighbors.zarr` | the steps | output stores |
| `concat_composed.json` | `ANNDATA_VIRTUALCOMPOSE` | the base and all output stores as one AnnData, as references |
| `concat_umap.zarr` | `SCANPY_UMAP` | an output store, written on top of the composed references |

An output store opens on its own (`ad.read_zarr("concat_pca.zarr")`: the cell and gene names and the PCA fields). Its root
attribute `anndata_output` records which fields it holds, the base it was written for (a hash of the cell and gene names) and the
step's parameters. Reference files point into other files in `work/`, so they are valid only while those exist.

## Tests

```bash
uv run pytest                     # declarations vs the real tools, output stores, SELECT, compose, concat, the Groovy checks
nextflow lint main.nf workflows subworkflows modules
dev/demo.sh                       # tests, then the runs shown in the README (plus --help and -resume) -> dev/demo.log
```

pytest calls `nextflow` (on `PATH`, or set `NF=/path/to/nextflow`) to run `lib/AnnDataFields.groovy`.

pytest turns warnings into errors, except four upstream ones listed in `pyproject.toml`.

## Upstream fixes

The pipeline runs on two patched libraries until these are released:

- VirtualiZarr, branch `anndata`: AnnData stores as references (missing keys, nested groups, 0-d arrays, an xarray-free kerchunk
  writer, `ManifestStore.group`). See [`upstream/virtualizarr-anndata-branch.md`](../upstream/virtualizarr-anndata-branch.md).
- anndata, branch `rectilinear-lazy-read`: lazy reading of arrays with rectilinear chunks (what virtual concatenation writes). See
  [`upstream/anndata-rectilinear-branch.md`](../upstream/anndata-rectilinear-branch.md).

Also wanted upstream: `uns` support in `anndata.acc`, the accessor API in squidpy, and the concatenation approach from
[VirtualiZarr#1111](https://github.com/zarr-developers/VirtualiZarr/issues/1111).

## Open questions

- **Gene names before submission.** Concatenation checks gene counts and shapes from metadata. Files with the same number of genes
  but different names or order are only caught when the concatenation runs. A hash of `var_names`, computed once per file at the
  start, would catch it earlier.
