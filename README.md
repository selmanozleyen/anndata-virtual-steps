# anndata-virtual-steps

Declared AnnData fields for pipeline steps (scanpy, squidpy, …), outputs that hold only what a step wrote, and VirtualiZarr references instead of copies.

Each step (nf-core scverse module) states which AnnData fields it **reads** and **writes**:
- An immutable **base** (h5ad or zarr, outside `work/`) is never copied.
- Each step writes an **output**: a self-sufficient zarr AnnData holding the base's annotations (obs/var, so names and shape) plus **only the
  fields that step wrote**. For PCA that's `obsm.pca`, `varm.pca` and `uns.pca`. `ad.read_zarr("scanpy_pca.zarr")` works on its own.
- Later steps read base + outputs lazily (`open_view`).
- **`VIRTUAL_COMPOSE`** turns base + outputs into one AnnData made of VirtualiZarr references (a readable kerchunk JSON, no data copied). Further
  steps can run on top of it.

Versions: scanpy 1.13.0 (needs Python ≥ 3.13), anndata 0.13.4, zarr 3.4.2, Nextflow 26.10.2 (strict syntax). squidpy 1.8.4. One local editable
dependency: `../VirtualiZarr` on branch **`anndata`**, for fixes not upstream yet ([`upstream/virtualizarr-anndata-branch.md`](upstream/virtualizarr-anndata-branch.md)).

| file | what |
|---|---|
| `modules/<tool>/<name>/meta.yml` | the `anndata:` declaration per module: `scanpy/{pca,neighbors,umap,highly_variable_genes,filter_cells}`, `squidpy/spatial_neighbors_radius` |
| `fields.py` | `load` (declaration + params), `open_view`, `write_output`, `fields_of`, `select`, `base_hash`, `split` |
| `run_step.py` | `step(module, params, base, outputs, out)` = `open_view(only=reads)` → the tool's function → `write_output`; `reindex(...)` writes a new base instead. Adding a tool = a `meta.yml` + one `FUNCS` entry. |
| `virtual_compose.py` | `VIRTUAL_COMPOSE`: base + outputs → one kerchunk reference file; `open_refs(out)` opens it |
| `check_declarations.py` | fails if a declaration stops matching what scanpy reads/writes, or uses deprecated scanpy API; checks outputs + compose |
| `nf/` | `fields.nf` (Groovy side), `step.nf` (`STEP` for output-writing modules, `REINDEX` for index-changing ones, used as `SCANPY_PCA`, `SCANPY_FILTER_CELLS`, …), `main.nf` (good and miswired chains); `bin/` links the scripts |
| `demo.sh` → `demo.log` | runs all of the above |

```bash
uv sync                                                       # needs ../VirtualiZarr on branch `anndata`
uv run python make_data.py 2000 500 data/small.zarr
uv run python check_declarations.py
cd nf && ~/.local/bin/nextflow run main.nf                    # SCANPY_FILTER_CELLS -> SCANPY_PCA -> SCANPY_NEIGHBORS -> SQUIDPY_SPATIAL_NEIGHBORS_RADIUS -> VIRTUAL_COMPOSE -> SCANPY_UMAP
~/.local/bin/nextflow run main.nf --chain miswired            # SCANPY_UMAP first: fails, nothing submitted
```

## Field paths = anndata accessor strings

Fields use **anndata's accessor grammar** (`anndata.acc`, anndata ≥ 0.13), which is also what scanpy ≥ 1.13 accepts for `use=` / `out=`. A module param
like `out: obsm.pca` is passed to scanpy unchanged *and* is the declared field. `fields.split` parses with anndata itself
(`A.to_json(A.resolve(path))`) and adds only `uns`.

- `X`, `layers.<k>`, `obs.<col>`, `var.<col>`, `obsm.<k>`, `varm.<k>`, `obsp.<k>`, `varp.<k>`.
- obs/var/layers split on the **first dot** (`obs.qc.pct_mt` is column `"qc.pct_mt"`). In obsm/varm a second dot is a column index
  (`obsm.pca.0`), which is a slice and is rejected, so obsm/varm keys can't contain dots.
- **`uns.<key>`**, top-level only. anndata 0.13.4 has no uns accessor; scverse/anndata#2750 (merged, unreleased) reads `"uns.a.b"` as nested
  `A.uns["a"]["b"]`, so we reject `uns.a.b`. Every function checked (scanpy, squidpy) writes one whole top-level uns dict per call.

## Declaration (`meta.yml`, `anndata:` section)

```yaml
anndata:
  params: [n_comps, use, mask, out]   # ALL required, no defaults; null is allowed and means "none"
  reads:
    "${use}": {}                      # e.g. X, layers.log1p
    "${mask}": {}                     # e.g. var.highly_variable; dropped when mask is null
  writes:
    "${out}": {shape: [n_obs, "${n_comps}"]}   # e.g. obsm.pca
    "varm.${out#*.}": {shape: [n_vars, "${n_comps}"]}
    "uns.${out#*.}": {}
  # reindexes: obs                    # changes the obs index (drops or reorders cells): the step writes a new base, see below
```

- **Every param is explicit.** A missing or undeclared param fails in Python (`load`) and Groovy (`declaration`), so field names never come from
  tool defaults or presets.
- **Templates**, same in Python and Groovy: `${p}` is the value (the entry is dropped if p is null); `${p#*.}` is the key of a field-valued p
  (`obsm.pca` → `pca`), needed because scanpy names secondary outputs after the primary one.
- **Write options:** `shape` (ints, `n_obs`, `n_vars`, `"${param}"`) and `when: <param>` (keep the entry only if the param is set). Reads take no options.
- **Tool params as they are:** scanpy ≥ 1.13 takes accessor strings (`out: obsm.pca`), so the template is `"${out}"`; squidpy still takes plain keys
  (`spatial_key: spatial`, `key_added: spatial`), so its declaration builds the field: `"obsm.${spatial_key}"`, `"obsp.${key_added}_connectivities"`.
- **Names follow scanpy's v2 preset:** `obsm.pca` (+ `varm.pca`, `uns.pca`), `obsm.umap` (+ `uns.umap`). The preset has no neighbors entry; we use
  `out="obsp.neighbors"`, which gives `obsp.neighbors`, `obsp.neighbors_distances` and `uns.neighbors`.

## Step outputs

`write_output(out, adata, decl, before, base)`, after the step ran:
- fails on an undeclared new field (e.g. scanpy's silent fallback PCA), a declared field not written, or a shape mismatch
- writes `ad.AnnData(obs=base.obs, var=base.var, + the written fields).write_zarr(out)`
- stamps root attrs (what produced it is in `params` and the Nextflow trace):

```json
{"anndata_output": {"fields": ["obsm.umap", "uns.umap"], "base": "53d01213ae0492e0",
  "params": {"use": "obsp.neighbors", "rep": "obsm.pca", "out": "obsm.umap"}}}
```

`base` = sha256 of obs_names + var_names. `open_view(base, outputs)` refuses an output written for another base and attaches only each output's
`fields` (not its copy of the annotations). In the demo, `scanpy_umap.zarr` is 69 kB: annotations + a 2000 × 2 embedding. Nextflow names each output
after its process alias, so one module can run twice in a chain.

## Steps that change the obs/var index (`reindexes`)

Filtering or reordering cells/genes can't write a small output: every obs/var-aligned field (X, layers, obsm, obsp, …) changes too. Such a module
declares `reindexes: obs` (or `var`) and runs as **`REINDEX`** instead of `STEP`:
- `run_step.reindex` runs the tool on its declared reads, then takes the whole view (base + outputs so far), re-indexes it to the obs/var names
  the tool left (`view[adata.obs_names, adata.var_names]`, lazy), adds the tool's writes, and writes it as a **new base** (`write_base`).
- Nextflow: `REINDEX` emits `[meta + writes, new_base, []]`, so downstream steps start from the new base with no outputs. `checkFields` refuses
  a reindexing module under `STEP` and a non-reindexing one under `REINDEX` before submission.
- The new base has new names, hence a new base hash: outputs written for the old base are refused (`open_view`).

This is the one place data is copied. In the demo `SCANPY_FILTER_CELLS` keeps 1572 of 2000 cells. `write_base` loads the view into memory first;
for big data it would write the lazy view chunk by chunk.

## VIRTUAL_COMPOSE: VirtualiZarr references

`virtual_compose.py` (~70 lines):
- VirtualiZarr's `ZarrParser`/`HDFParser` turn the base (`.zarr` or `.h5ad`) and each output into chunk manifests (file, offset, length).
- Each output's `fields` are grafted into the base's `ManifestGroup` tree (obs/var columns appended to `column-order`; an existing field is an error).
- The tree is written with `manifestgroup_to_kerchunk_refs` as **Zarr-v3 kerchunk refs**: one readable JSON mapping every zarr key to its
  metadata or `[file, offset, length]`.
- `open_refs(out)` opens it (`KerchunkJSONParser` → `ManifestStore`) for `ad.read_zarr` and `read_lazy`. `open_view` and the modules accept a `.json`
  base, so steps can run on top.

In the demo (1572 × 500 after filtering) `VIRTUAL_COMPOSE` combines the new base with the pca, neighbors and spatial-neighbors outputs into
**51 kB of JSON** in ~2.5 s
(mostly imports) and reads back with the same fields, values, uns params and base hash as `open_view(base, outputs)`.

The refs are absolute paths into the base and the upstream `work/` dirs: valid only while those files exist, and kerchunk refs don't detect changed
files. To publish something self-contained, materialize it: `ad.read_zarr(open_refs(out)).write_zarr(...)`.

## What is checked where

| when | where | check |
|---|---|---|
| **before submission** (task creation) | `fields.nf checkFields`, in the process `script:` block | params explicit and declared; `meta.fields` contains every read; no write clashes with an existing field; `reindexes` modules only under `REINDEX`. On failure: `completed=0 failed=0`. |
| pipeline start | `fields.nf zarrFields(base)` | initial `meta.fields` from the base's consolidated `zarr.json`, with no job |
| task start | `run_step.step` / `reindex` → `open_view(base, outputs, only=reads)` | right entry point for `reindexes`; output base hash = base hash; required reads present. The view holds **only** the declared reads. |
| task end | `write_output` | no undeclared new field, no missing write, shape |
| `demo.sh` | `check_declarations.py` | 12 (module, params) cases against the real scanpy and squidpy with `FutureWarning` as error, plus outputs → reindex (new base) → compose → UMAP on top |

Each module emits `[meta + [fields: meta.fields + WRITES], base, outputs so far]`; `VIRTUAL_COMPOSE` emits `[meta, small.json, []]`, so SCANPY_UMAP's
base is the composed refs. The miswired chain in `demo.log`:

```
  SCANPY_UMAP on 'small' reads [obsp.neighbors, obsm.pca], which no upstream step provides.
[FAILED] completed=0 failed=0 cached=0
```

Limits: the check runs when **that** task is created, so a miswired later step fails only after its upstream tasks ran (declarations are static given
params, so a whole-chain pre-check is possible). The Groovy side doesn't parse accessor strings: `out: obsm.pca.0` passes `checkFields` and fails
inside the task.

## What the tools actually do

`check_declarations.py` runs each function on an AnnData holding only the declared reads and diffs the fields; the `meta.yml` files and the first
part of `demo.log` are the result. Facts not visible there:
- scanpy: umap with explicit `use`/`rep` reads no `uns`. dtypes are not declared: they come from the tools (pca's own `dtype` default, the
  input matrix for loadings) and nothing downstream reads them.
- squidpy 1.8.4: `gr.spatial_neighbors` is deprecated (removed in 1.9) for `spatial_neighbors_knn` / `_radius` / `_delaunay` / `_grid`, which the
  `FutureWarning` check caught; we use `spatial_neighbors_radius`. It writes `obsp.<key_added>_connectivities` (float32), `obsp.<key_added>_distances` (float64)
  and `uns.<key_added>_neighbors`, and reads `obs.<library_key>` when set. Importing squidpy itself raises a scanpy `FutureWarning`
  (`from scanpy import read_10x_h5`), so `run_step.function` imports tools with that silenced; only our calls are checked.

## Where the time goes

~26 s for the chain, 5–9 s per task, nearly all **Python start-up**: `import scanpy` takes ~4–5 s, and umap-learn/pynndescent (numba) another ~3 s.
The compute is well under 1 s, and a persistent `NUMBA_CACHE_DIR` doesn't help. If it matters: put the env in a container or on node-local disk, or
run several steps in one task (one task can write several outputs).

## What made this awkward

- **scanpy 1.13 deprecated the old naming params** (each verified to raise `FutureWarning`): `key_added` (pca, neighbors, umap); `layer`,
  `mask_var`, `copy` (pca); `use_rep` (neighbors); `neighbors_key` (umap); `layer`, `batch_key`, `inplace` (hvg); `inplace` (filter_cells).
- **Two key conventions:** scanpy takes accessor strings, squidpy plain key names plus suffixes (`<key>_connectivities`). Declarations absorb it,
  but pipelines pass params in two styles.
- **Deprecation warnings are attributed to the caller** (`stacklevel`), so `filterwarnings(..., module="scanpy")` misses them.
- **anndata:** lazy `layers` lists a `None` key; lazy `obsp` is dask-wrapped sparse (compare after `.compute()`); `ad.AnnData(obs=lazy_obs[cols], …)`
  works, so `select` is cheap.

## Open questions

1. **Explicit params everywhere.** Pipelines must spell out `use`/`out`, e.g. in nf-core `modules.config`. Should v2-preset names be the
   pipeline convention?
2. **Overwrite/delete.** Writing an existing field fails, there is no delete, and an output `X` isn't composable yet.
3. **Outputs carry base annotations only.** obs columns added by earlier steps (e.g. `obs.leiden`) aren't copied into later outputs. Should they be?
4. **h5ad bases:** `VIRTUAL_COMPOSE` parses them (HDFParser + #1142), but `zarrFields` only reads zarr, so `meta.fields` needs a listing job or a
   samplesheet column.

## Caveats for references into Nextflow work dirs

Measured in earlier experiments in this repo (git history); they apply to any output that points into another task's files:
- The composed refs are valid only while the base and the outputs exist. `nextflow clean` or `cleanup = true` breaks them, and kerchunk refs don't
  detect changed files.
- `publishDir mode: 'copy'` copies only the JSON. To publish something self-contained, materialize it.
- `-resume` hashes a directory input by its own path, size and mtime, so a chunk changed in place inside it doesn't invalidate the cache. Treat bases
  as immutable, or use `cache 'deep'`.
- In containers, the referenced paths (e.g. an external `/lustre/...` base) must be bind-mounted.
