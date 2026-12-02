# Development

How the pipeline is built, for anyone adding a module or changing one.

## How it works

- **Declared fields.** Every module states which AnnData fields it reads and writes: PCA reads `[layers, log1p]` and writes
  `[obsm, pca]`, `[varm, pca]`, `[uns, pca]`. The pipeline tracks which fields exist after each step, so a step whose inputs don't
  exist fails when its task is created, before that step is submitted (steps before it may already have run).
- **Output stores.** A step writes a small zarr AnnData holding only the cell and gene names and the fields it wrote. The file it
  read (the *base*) is never rewritten; later steps read the base and the output stores together.
- **References instead of copies.** Concatenation and composition write [kerchunk](https://fsspec.github.io/kerchunk/) reference
  files: JSON that maps every zarr chunk to a byte range in an existing file. Only `ANNDATA_SELECT` (a new base per filtered file)
  and `ANNDATA_MATERIALIZE` (the result) copy data.
- **Filtering is two steps.** An ordinary step lists the cells to keep (`SCANPY_FILTERCELLS`); `ANNDATA_SELECT` writes the new base.
  Selecting is the only thing that changes which cells or genes there are, so every other step's output store stays valid.

## Layout

Like [nf-core/modules](https://github.com/nf-core/modules): modules and subworkflows under an organisation folder (`.nf-core.yml`
says `repository_type: modules`, `org_path: anndata-virtual-steps`), no pipeline.

```
modules/anndata-virtual-steps/<tool>/<name>/     main.nf, meta.yml (with an `anndata:` section), environment.yml
subworkflows/anndata-virtual-steps/<name>/       main.nf, meta.yml: SCANPY_FILTER, ANNDATA_CONCAT, utils_anndata (AnnDataView)
lib/AnnDataFields.groovy                         the field checks, run when a task is created (pipelines copy it into their lib/)
src/anndata_fields/                              Python package; modules run its `anndata-fields` command
examples/spatial/                                an example pipeline (main.nf, nextflow.config, input CSVs; lib -> ../../lib)
examples/make_data.py, examples/demo.sh          synthetic test data; every example run -> examples/demo.log
tests/                                           pytest, and tests/declarations.nf to run lib/AnnDataFields.groovy from Python
upstream/                                        notes on the library fixes this needs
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

Every module that runs a tool declares, in its `meta.yml`, the fields it reads and writes, in terms of its parameters:

```yaml
anndata:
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
- An entry whose field names a `null` parameter is dropped. A shape dimension that names a `null` parameter is left unknown.
- Every parameter a template names must be passed, `null` included. A parameter that isn't passed, a missing list element, or
  something that isn't a whole field (`[slot, key]`) is an error.
- `shape` uses `n_obs` and `n_vars` for dimensions aligned with cells and genes.

## Module shape

Modules follow nf-core's draft specification for static types and records
([nf-core/website#4527](https://github.com/nf-core/website/pull/4527)): `nextflow.enable.types = true`, one record in, one
record out, the tool version on the `versions` topic, and `ext.prefix` defaulting to the `output_prefix` field (else
`<id>_<step>`). Full example: [`modules/anndata-virtual-steps/scanpy/pca/main.nf`](../modules/anndata-virtual-steps/scanpy/pca/main.nf).

```nextflow
ext [
    prefix: { output_prefix ?: "${id}_pca" },
    decl: { AnnDataFields.anndataStep(moduleDir, [id: id, fields: fields], [n_comps: n_comps, use: use, mask: mask, out: out]) }
]

input:
record(
    id: String, meta: Record?, base: Path, outputs: Set<Path>, fields: List,   // the AnnData and the fields it has
    n_comps: Integer?, use: List, mask: List?, out: List,                       // this step's params (Type? = may be null)
    output_prefix: String?
)

output:
record(id: id, meta: meta, base: base, outputs: (outputs + [file("${task.ext.prefix}.zarr")]).toSet(),
       fields: AnnDataFields.fieldsAfter(fields, task.ext.decl))

script:
"""
cat > decl.json <<'END_DECL'
${task.ext.decl}
END_DECL
anndata-fields step scanpy.pp.pca decl.json ${task.ext.prefix}.zarr ${base} ${outputs.join(' ')}
"""
```

`AnnDataFields.anndataStep` resolves the module's `anndata:` section with its parameters, and throws if a read isn't in `fields` or a
write would overwrite one. It runs while the task is created, so a miswired step is never submitted. It returns the resolved
declaration as JSON. It sits in `ext` because Nextflow puts the `task.ext` values a script uses into the task hash: change a
declaration and `-resume` reruns the step.

`anndata-fields step` builds an AnnData holding only the declared reads and calls `tool(adata, **params)`, so the parameter names
must be the tool's keyword arguments. A parameter used whole as a field (`field: ${use}`) is passed as an anndata.acc reference
(`use=A.layers["log1p"]`); the others are passed as they are. A tool that takes keys rather than fields (squidpy's
`spatial_key="spatial"`) declares the field around the key (`[obsm, "${spatial_key}"]`); a tool whose API doesn't fit gets a small
adapter in [`src/anndata_fields/tools.py`](../src/anndata_fields/tools.py) (e.g. `filter_cells`, which counts on any field via
`use`). The output store gets exactly the declared writes; writing anything else, or missing a declared field, is an error.

## Records between steps

Channels carry `AnnDataView` records, a *view* of one AnnData: a base plus its output stores (defined in
[`utils_anndata`](../subworkflows/anndata-virtual-steps/utils_anndata/main.nf), with `anndataView(id, path)` to make the first one):
`id`, `meta`, `base`, `outputs`, `fields`. The workflow adds a step's parameters to the record it passes, and the
module's output record leaves them out:

```nextflow
neighbors = SCANPY_NEIGHBORS(pca.map { s -> s + record(n_neighbors: 15, use: ['obsm', 'pca'], out: ['obsp', 'neighbors']) })
```

`meta` is carried along but never read by modules, as the specification requires; the field tracking is in its own fields.

## The shared steps

| module | input → output |
|---|---|
| `ANNDATA_SELECT` | view + a list of obs (or var) names → a permuted copy: those cells, in that order, as a new base (subset, reorder or repeat; repeats need `make_unique: true`) |
| `ANNDATA_SORT` | view + `obs` columns → a permuted copy sorted by them (stable; categoricals in category order), as a new base |
| `ANNDATA_VIRTUALCONCAT` | bases (no output stores) with the same genes → one kerchunk reference file, with `obs["input_id"]` |
| `ANNDATA_VIRTUALCOMPOSE` | any view: a base + output stores written for it (same cells and genes, no overlapping fields) → one kerchunk reference file, usable as a new base |
| `ANNDATA_MATERIALIZE` | view → one self-contained zarr AnnData |

Bases (`ANNDATA_SELECT`, `ANNDATA_SORT`, `examples/make_data.py`) are written with annbatch's `write_sharded`: chunks and shards along cells only, which
virtual concatenation needs. The published result is written with plain anndata: annbatch stores sparse indices in their smallest
dtype, which released anndata reads back in a form scipy rejects (fixed on our anndata branch).

Concatenation checks, when it starts, that the inputs have the same genes, distinct cell names, and store each field the same way
(dense or sparse X, categorical or string columns, the obs index name).

## Adding a module

1. Copy a module, e.g. `modules/anndata-virtual-steps/scanpy/umap/`. Rename the process, `name` in `meta.yml`, and the `ext.prefix` default
   (`${id}_<step>`; two steps with the same prefix on one base collide).
2. Change the tool in the `anndata-fields step` call (a dotted path such as `scanpy.tl.leiden`, or an adapter in
   `src/anndata_fields/tools.py`), write the `anndata:` section, and add the parameters to the input record, to the `anndataStep`
   call and to `meta.yml`'s `input`.
3. Add the tool to `TOOLS` and a case to `CASES` in `tests/test_declarations.py`. The test runs the tool on only the declared reads
   and fails if the tool needs more, writes something undeclared, or the shapes differ.
4. To use it in the example, include and call it in `examples/spatial/main.nf` with its parameters:
   `MY_STEP(ch.map { v -> v + record(...) })`.
5. Run `uv run pytest` and `nextflow lint`.

## Intermediate files

Everything before the last step stays in `work/`:

| file | written by | what it is |
|---|---|---|
| `<id>_filter_cells.zarr`, `<id>_filter_cells.obs_names.txt` | `SCANPY_FILTERCELLS` | an output store with `obs["n_genes"]`, and the names of the cells to keep |
| `<id>_selected.zarr` | `ANNDATA_SELECT` | the input file with only the kept cells: a new base |
| `concat.json` | `ANNDATA_VIRTUALCONCAT` | the filtered files concatenated, as references into the `_selected.zarr` files (plus `obs["input_id"]`, inline) |
| `concat_pca.zarr`, `concat_neighbors.zarr`, `concat_spatial_neighbors.zarr` | the steps | output stores |
| `concat_composed.json` | `ANNDATA_VIRTUALCOMPOSE` | the base and all output stores as one AnnData, as references |
| `concat_umap.zarr` | `SCANPY_UMAP` | an output store, written on top of the composed references |

An output store opens on its own (`ad.read_zarr("concat_pca.zarr")`: the cell and gene names and the PCA fields). Its root
attribute `anndata_output` records which fields it holds, the base it was written for (a hash of the cell and gene names) and the
step's parameters. Reference files point into other files in `work/`, so they are valid only while those exist.

## Tests

```bash
uv run pytest                     # declarations vs the real tools, output stores, SELECT, compose, concat, the Groovy checks
nextflow lint modules subworkflows examples/spatial/main.nf examples/spatial/miswired.nf
examples/demo.sh                  # tests, then the example's runs shown in the README (plus -resume) -> examples/demo.log
```

pytest calls `nextflow` (on `PATH`, or set `NF=/path/to/nextflow`) to run `lib/AnnDataFields.groovy`.

pytest turns warnings into errors, except four upstream ones listed in `pyproject.toml`.

## Upstream fixes

The pipeline runs on two patched libraries until these are released:

- VirtualiZarr, branch `anndata`: AnnData stores as references (missing keys, nested groups, 0-d arrays, an xarray-free kerchunk
  writer, `ManifestStore.group`). See [`upstream/virtualizarr-anndata-branch.md`](../upstream/virtualizarr-anndata-branch.md).
- anndata, branch `rectilinear-lazy-read`: lazy reading of arrays with rectilinear chunks (what virtual concatenation writes), and
  sparse matrices whose indices were stored in a smaller dtype than their indptr. See
  [`upstream/anndata-rectilinear-branch.md`](../upstream/anndata-rectilinear-branch.md).

Also wanted upstream: `uns` support in `anndata.acc`, the accessor API in squidpy, and the concatenation approach from
[VirtualiZarr#1111](https://github.com/zarr-developers/VirtualiZarr/issues/1111).

## Open questions

- **Concatenation checks before submission.** Concatenation checks genes, cell names and storage when its task starts. A hash of
  `var_names` and a summary of each field's storage, computed once per input file from metadata, would catch mismatches before
  filtering and selection run.
