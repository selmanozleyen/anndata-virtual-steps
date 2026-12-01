# Development

How the pipeline is built, for anyone adding a module or changing one.

## Layout

```
main.nf, nextflow.config, nextflow_schema.json   entry point, parameters, --help and validation (nf-schema)
workflows/anndata_steps.nf                       the chain, with every step's settings
subworkflows/local/utils_nfcore_anndatasteps_pipeline/   samplesheet -> one AnnDataView record per sample
modules/local/<tool>/<name>/                     main.nf, meta.yml (with an `anndata:` section), environment.yml, templates/
lib/AnnDataFields.groovy                         the field checks, run when a task is created
src/anndata_fields/                              Python helper the module templates import
conf/modules.config                              publishDir
dev/                                             tests, test data, demo
upstream/                                        notes on the library fixes this pipeline needs
```

## Fields

An AnnData field is written as anndata.acc's JSON form (`A.to_json`): `[slot, key]`.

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

`anndata_fields.step` builds an AnnData holding only the declared reads, runs the tool with field parameters as anndata.acc
references (`use=A.layers["log1p"]`), and writes an output store with exactly the declared writes. Writing anything else, or missing
a declared field, is an error.

## Records between steps

Channels carry `AnnDataView` records (defined in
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

1. Copy a module, e.g. `modules/local/scanpy/umap/`, and change the tool call in the template.
2. Write its `anndata:` section, and add its parameters to the input record and to the `anndataStep` call.
3. Add a case to `CASES` in `dev/test_declarations.py`: the test runs the tool on only the declared reads and fails if the tool needs
   more, writes something undeclared, or the shapes differ.
4. Call it from the workflow with its parameters: `MY_STEP(ch.map { s -> s + record(...) })`.

## Tests

```bash
uv run pytest                     # declarations vs the real tools, output stores, SELECT, compose, concat, the Groovy checks
nextflow lint main.nf workflows subworkflows modules
dev/demo.sh                       # tests, then every pipeline run from the README (including -resume), -> dev/demo.log
```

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

- **Gene names before submission.** Concatenation checks gene counts and shapes from metadata. Samples with the same number of genes
  but different names or order are only caught when the concatenation runs. A hash of `var_names`, computed once per sample at the
  start, would catch it earlier.
