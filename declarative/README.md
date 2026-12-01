# Declared AnnData fields for pipeline steps

Each step (nf-core scverse module) states which AnnData fields it **reads** and **writes**:
- An immutable **base** (h5ad or zarr, outside `work/`) is never copied.
- Each step writes an **output**: a self-sufficient zarr AnnData holding the base's annotations (obs/var, so names and shape) plus **only the
  fields that step wrote**. For PCA that's `obsm.pca`, `varm.pca` and `uns.pca`. `ad.read_zarr("pca.zarr")` works on its own.
- Later steps read base + outputs lazily (`open_view`).
- **`VIRTUAL_COMPOSE`** turns base + outputs into one AnnData made of VirtualiZarr references (a readable kerchunk JSON, no data copied). Further
  steps can run on top of it.

Versions: scanpy 1.13.0 (needs Python ≥ 3.13; the repo moved from 3.12), anndata 0.13.4, zarr 3.4.2, Nextflow 26.10.2 (strict syntax). Two local
editable dependencies:
- `../anndata-ooc`, for its field parser `to_path`
- `../VirtualiZarr` on branch **`anndata`**, for fixes not upstream yet (see below)

| file | what |
|---|---|
| `modules/scanpy/<fn>/meta.yml` | the `anndata:` declaration per module (pca, neighbors, umap, highly_variable_genes, filter_cells) |
| `fields.py` | `load` (declaration + params), `open_view`, `write_output`, `fields_of`, `select`, `base_hash`, `split` |
| `run_scanpy.py` | what a module's script does: `open_view(only=reads)` → scanpy → `write_output` |
| `virtual_compose.py` | `VIRTUAL_COMPOSE`: base + outputs → one kerchunk reference file; `read(out)` opens it |
| `check_declarations.py` | fails if a declaration stops matching what scanpy reads/writes, or uses deprecated scanpy API; checks outputs + compose |
| `nf/` | `meta.fields` wiring: `fields.nf` (Groovy side), `scanpy.nf` (process), `main.nf` (good chain, miswired chain) |
| `demo.sh` → `demo.log` | runs all of the above |

```bash
uv run python ../make_data.py 2000 500 ../data/small.zarr
uv run python check_declarations.py
cd nf && ~/.local/bin/nextflow run main.nf                    # PCA -> NEIGHBORS -> VIRTUAL_COMPOSE -> UMAP
~/.local/bin/nextflow run main.nf --chain miswired            # UMAP first: fails, nothing submitted
```

## Field paths = anndata accessor strings

Fields use **anndata's accessor grammar** (`anndata.acc`, anndata ≥ 0.13), which is also what scanpy ≥ 1.13 accepts for `use=` / `out=`. A module param
like `out: obsm.pca` is passed to scanpy unchanged *and* is the declared field. Parsing is anndata-ooc's `to_path` (`A.resolve`; the
`obsm/pca` spelling works too), and `fields.split` adds only `uns`.

- `X`, `layers.<k>`, `obs.<col>`, `var.<col>`, `obsm.<k>`, `varm.<k>`, `obsp.<k>`, `varp.<k>`.
- obs/var/layers split on the **first dot** (`obs.qc.pct_mt` is column `"qc.pct_mt"`). In obsm/varm a second dot is a column index
  (`obsm.pca.0` = `A.obsm['pca'][:, 0]`), which is a slice and is rejected, so obsm/varm keys can't contain dots.
- **`uns.<key>`**, top-level only. anndata 0.13.4 has no uns accessor. scverse/anndata#2750 (merged 2026-11-26, unreleased) reads `"uns.a.b"`
  as nested `A.uns["a"]["b"]`, so we reject `uns.a.b` rather than give it another meaning. Every scanpy function checked writes one whole
  top-level uns dict per call. Once #2750 is released, uns can go through `A.resolve` like the rest.

## Declaration (`meta.yml`, `anndata:` section)

```yaml
anndata:
  params: [n_comps, use, mask, out]   # ALL required, no defaults; null is allowed and means "none"
  reads:
    "${use}": {semantics: log_normalized}           # e.g. X, layers.log1p
    "${mask}": {dtype: bool}                        # e.g. var.highly_variable; dropped when mask is null
  writes:
    "${out}": {dtype: float32, shape: [n_obs, "${n_comps}"], semantics: embedding}   # e.g. obsm.pca
    "varm.${out#*.}": {shape: [n_vars, "${n_comps}"]}
    "uns.${out#*.}": {}
  # rebases: true      # shape-changing step (filter_cells): writes a new base, write_output refuses
```

- **Every param is explicit.** A missing or undeclared param fails in Python (`load`) and Groovy (`declaration`). So field names never come from
  scanpy defaults or presets: `out=False` would mean legacy names, `mask` defaults to `var.highly_variable` if present, and `rep` defaults to
  whatever neighbors recorded.
- **Templates** are the same in Python and Groovy:
  - `${p}` is the value, and the entry is dropped if p is null.
  - `${p#*.}` is the key of a field-valued p (`obsm.pca` → `pca`). scanpy needs it because it names secondary outputs after the primary one.
- **Entry options:** `dtype`, `shape` (ints, `n_obs`, `n_vars`, `"${param}"`), `optional`, `semantics`, `overwrite`, and `when: <param>` (keep the
  entry only if the param is set).
- **Names follow scanpy's v2 preset:** `obsm.pca` (+ `varm.pca`, `uns.pca`) and `obsm.umap` (+ `uns.umap`). The preset has no neighbors entry, so we
  use `out="obsp.neighbors"`, which gives `obsp.neighbors`, `obsp.neighbors_distances` and `uns.neighbors`.

## Step outputs

`write_output(out, adata, decl, before, by, base)`, after the step ran:
- fails on an undeclared new field (e.g. scanpy's silent fallback PCA), a missing non-optional write, a dtype/shape mismatch, or a `rebases` step
- writes `ad.AnnData(obs=base.obs, var=base.var, + the written fields).write_zarr(out)`
- stamps root attrs:

```json
{"anndata_output": {"fields": ["obsm.umap", "uns.umap"], "base": "9c7ddd62c22bf280", "by": "scanpy.umap@1.13.0",
  "semantics": {"obsm.umap": "embedding"}, "params": {"use": "obsp.neighbors", "rep": "obsm.pca", "out": "obsm.umap"}}}
```

`base` = sha256 of shape + obs_names + var_names. `open_view(base, outputs)` refuses an output written for another base, and attaches only each
output's `fields` (not its copy of the annotations). In the demo, `umap.zarr` is 69 kB: annotations + a 2000 × 2 embedding.

## VIRTUAL_COMPOSE: VirtualiZarr references, no Icechunk

`virtual_compose.py` (~70 lines):
- VirtualiZarr's `ZarrParser`/`HDFParser` turn the base (`.zarr` or `.h5ad`) and each output into chunk manifests (file, offset, length).
- Each output's `fields` are grafted into the base's `ManifestGroup` tree (obs/var columns appended to `column-order`; an existing field is an error).
- The tree is written with `manifestgroup_to_kerchunk_refs` as **Zarr-v3 kerchunk refs**: one readable JSON mapping every zarr key to its
  metadata or `[file, offset, length]`.
- `read(out)` opens it (`KerchunkJSONParser` → `ManifestStore`) for `ad.read_zarr` and `read_lazy`. `open_view` and the scanpy modules accept a
  `.json` base, so steps can run on top.

| demo (2000 × 500) | |
|---|---|
| base | 493 kB |
| outputs pca + neighbors | ~700 kB |
| `VIRTUAL_COMPOSE` writes | **37 kB of JSON refs**, 2.5 s as a task (mostly imports) |
| read back | same fields, values, uns params and base hash as `open_view(base, outputs)` |

The refs are absolute paths into the base and the upstream `work/` dirs. They stay valid only while those files exist, and unlike Icechunk, kerchunk
refs don't detect changed files. To publish something self-contained, materialize it: `ad.read_zarr(read(out)).write_zarr(...)`.

### Our VirtualiZarr branch (`~/projects/VirtualiZarr`, branch `anndata`, local only)

Upstream `main` (`903860c`) + #1142 + 4 commits, each with a test. The full suite passes, except 3 HDF5 codec tests (lzf/lz4/bzip2) that fail
identically on `main` in this env.

| commit | what | why AnnData needs it |
|---|---|---|
| merge of #1142 (open upstream) | HDFParser keeps one-element array attributes as lists | h5ad `column-order: ["gene_type"]` became `"gene_type"`, and anndata iterated the characters |
| `dd4af4d` | `ManifestStore.get` returns `None` for metadata of missing nodes | it returned the *parent's* `zarr.json`, so `anndata.read_zarr` recursed forever (probes like `"raw.var" in f`) |
| `e91ecf8` | kerchunk v3 reader recurses into subgroups | only the root's arrays were read, so `obsm`, `obsp`, `uns`… were lost |
| `c37ec20` | kerchunk v3 reader keeps an unwritten 0-d array an array | a scalar equal to its fill value has no chunk on disk; it became a bare numpy value and broke `ManifestGroup` (`uns/pca/params/mask_var`) |
| `848d100` | `manifestgroup_to_kerchunk_refs(group)`, an xarray-free writer | `dataset_to_kerchunk_refs` needs an xarray Dataset with dimension names, which AnnData arrays don't have |

These are candidates for upstream PRs. Nothing has been pushed or forked yet.

## What is checked where

| when | where | check |
|---|---|---|
| **before submission** (task creation) | `fields.nf checkFields`, in the process `script:` block | all params explicit and declared. `meta.fields` contains every non-optional read. No write clashes with an existing field unless the field is `overwrite: true`. On failure: `completed=0 failed=0`. |
| pipeline start | `fields.nf zarrFields(base)` | initial `meta.fields` from the base's consolidated `zarr.json`, with no job |
| task start | `open_view(base, outputs, only=reads)` | output base hash = base hash, required reads present, recorded semantics match. The view holds **only** the declared reads. |
| task end | `write_output` | no undeclared new field, no missing write, dtype/shape, no output from a `rebases` step |
| CI | `check_declarations.py` | 10 (function, params) cases against the real scanpy with `FutureWarning` as error, plus outputs → compose → UMAP on top |

Each module emits `meta + [fields: meta.fields + WRITES]` with `base` and all outputs so far. `VIRTUAL_COMPOSE` emits `[meta, small.json, []]`, so UMAP's base is the composed refs.
Demo output (`demo.log`):

```
### good chain: PCA -> NEIGHBORS -> VIRTUAL_COMPOSE -> UMAP
fields: [X, layers.log1p, obs.batch, obs.cell_type, obs.n_counts, obsm.X_umap_old, obsm.pca, obsm.umap, obsp.neighbors, obsp.neighbors_distances, uns.neighbors, uns.pca, uns.source, uns.umap, var.gene_type, varm.pca]
base: small.json
outputs: umap.zarr
[SUCCESS] completed=4 failed=0 cached=0
### miswired chain: UMAP -> PCA -> NEIGHBORS
  scanpy/umap on 'small' reads [obsp.neighbors, obsm.pca], which no upstream step provides.
[FAILED] completed=0 failed=0 cached=0
```

Limit: the check runs when **that** task is created. A miswired *first* step fails before anything runs. A miswired later step fails after its
upstream tasks ran. Declarations are static given params, so a whole-chain pre-check is possible.

## What scanpy 1.13.0 actually does

Each function ran on an AnnData holding only the declared reads. Fields were diffed before and after, and every read is confirmed necessary: dropping it
raises an error or causes an undeclared write.

| call | reads | writes |
|---|---|---|
| `pp.pca(n_comps=20, use="X", mask=None, out="obsm.pca")` | `X` | `obsm.pca` (float32), `varm.pca` (dtype = input's), `uns.pca` |
| `pp.pca(…, use="layers.counts", mask="var.highly_variable", out="obsm.pca_counts")` | `layers.counts`, `var.highly_variable` | `obsm.pca_counts`, `varm.pca_counts`, `uns.pca_counts` |
| `pp.neighbors(use="obsm.pca", out="obsp.neighbors")` | `obsm.pca` | `obsp.neighbors` (float32), `obsp.neighbors_distances` (float64), `uns.neighbors` |
| `tl.umap(use="obsp.neighbors", rep="obsm.pca", out="obsm.umap")` | `obsp.neighbors`, `obsm.pca` (no `uns`) | `obsm.umap` (float32, n_obs×2), `uns.umap` |
| `pp.highly_variable_genes(n_top_genes=50, use="X", batch=None)` (seurat) | `X` | `var.highly_variable`, `var.means`, `var.dispersions`, `var.dispersions_norm`, `uns.hvg` |
| `… batch="obs.batch"` | `X`, `obs.batch` | above + `var.highly_variable_nbatches`, `var.highly_variable_intersection` |
| `pp.filter_cells(min_genes=45, out="obs.n_genes")` | `X` | `obs.n_genes`; **shape changes → `rebases: true`** |

Defaults with `out=False` (not used here) under the default `scanpy-v1` preset: `obsm.X_pca`/`varm.PCs`/`uns.pca`, `obsp.connectivities`/`obsp.distances`/
`uns.neighbors`, `obsm.X_umap`/`uns.umap`. Under `scanpy-v2-preview` (needs `scanpy[scanpy2]`), pca and umap default to `pca` and `umap`.

## Where the time goes

~26 s for the chain, 5–9 s per task, nearly all **Python start-up**: `import scanpy` takes ~4–5 s, and umap-learn/pynndescent (numba) another ~3 s. The
compute is well under 1 s. A persistent `NUMBA_CACHE_DIR` doesn't help, since numba already caches. This fixed cost per task doesn't grow with data size.
If it matters: put the env in a container or on node-local disk, or run several steps in one task (one task can write several outputs).

## What made this awkward

- **scanpy 1.13 deprecated the old naming params**, and each one was verified to raise `FutureWarning`:
  - `key_added` (pca, neighbors, umap)
  - `layer`, `mask_var`, `copy` (pca)
  - `use_rep` (neighbors), `neighbors_key` (umap)
  - `layer`, `batch_key`, `inplace` (hvg); `inplace` (filter_cells)

  The explicit `use=`/`out=`/`rep=`/`mask=`/`batch=` arguments removed the hidden data-dependent reads that 1.12 had.
- **Secondary names are derived:**
  - `pca(out="obsm.k")` also writes `varm.k` and `uns.k`.
  - `neighbors(out="obsp.k")` also writes `obsp.k_distances` and `uns.k`.
  - uns always follows the primary output's key. There's no uns destination in `out`, because anndata has no uns accessor yet.
- **Deprecation warnings are attributed to the caller** (`stacklevel`), so `filterwarnings(..., module="scanpy")` misses them.
- **Python version:** scanpy 1.13.0 requires Python ≥ 3.13. With `requires-python >= 3.12`, `uv add scanpy` silently picked 1.12.6.
- **VirtualiZarr:** the five fixes above. `ManifestGroup.groups`/`.arrays` return copies, so composing means rebuilding groups.
- **anndata:**
  - lazy `layers` lists a `None` key
  - lazy `obsp` is dask-wrapped sparse (compare after `.compute()`)
  - `ad.AnnData(obs=lazy_obs[cols], …)` works, so `select` is cheap

## Relation to anndata-ooc

Only `to_path` (field spellings) is reused. anndata-ooc is about rows: partitions, `write_ordered` and part-wise `read`. This is about which fields a
step touches. They overlap where both parse fields and read only some of them:
- `Partition.read(keys)` and `select`/`open_view(only=…)`
- `read_matrices_lazy` and `read_lazy` + `to_memory` of the reads
- `write_ordered` and `write_output`, which both write an ordinary zarr AnnData

## Open questions

1. **Explicit params everywhere.** Pipelines must spell out `use`/`out`, e.g. in nf-core `modules.config`. Should v2-preset names be the
   pipeline convention?
2. **Semantics vocabulary.** Used: `raw_counts`, `log_normalized`, `embedding`, compared only when both sides recorded one. CELLxGENE fixes layout,
   not labels (its schema 3.0 deprecated `uns.X_normalization`/`layer_descriptions`; checked only via search). LaminDB validates obs/var features via
   `Schema(otype="AnnData", slots={"obs", "var.T"})`, not matrix semantics. A small vocabulary would be new, and is worth raising with scverse.
3. **Overwrite/delete.** Writing an existing field fails unless `overwrite: true`, there is no delete, and an output `X` isn't composable yet.
4. **Outputs carry base annotations only.** obs columns added by earlier steps (e.g. `obs.leiden`) aren't copied into later outputs. Should they be?
5. **Upstreaming.** The VirtualiZarr branch is 4 small PRs plus #1142. The ManifestStore fix already has a drafted issue
   (`../upstream/virtualizarr-manifeststore-missing-keys.md`).
6. **h5ad bases:** `VIRTUAL_COMPOSE` parses them (HDFParser + #1142), but `zarrFields` only reads zarr, so `meta.fields` needs a listing job or a
   samplesheet column.
