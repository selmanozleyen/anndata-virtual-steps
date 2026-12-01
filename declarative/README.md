# Declared AnnData fields for pipeline steps

Each step (nf-core scverse module) states which AnnData fields it **reads** and **writes**. This sits on top of the
delta convention from the parent README: an immutable **base** (h5ad or zarr, outside `work/`), and per step a small
**delta** zarr store holding only what the step adds. Consumers compose base + deltas lazily.

Versions: scanpy 1.13.0 (needs Python ≥ 3.13; the repo moved from 3.12), anndata 0.13.4, zarr 3.4.2, Nextflow 26.10.2 (strict syntax).

| file | what |
|---|---|
| `modules/scanpy/<fn>/meta.yml` | the `anndata:` declaration per module (pca, neighbors, umap, highly_variable_genes, filter_cells) |
| `fields.py` | helper: `load`, `open_view`, `write_delta`, `fields_of`, `select`, `base_hash`, `split` |
| `run_scanpy.py` | what a module's script does: `open_view(only=reads)` → scanpy → `write_delta` |
| `virtual_compose.py` | `VIRTUAL_COMPOSE` step: base + deltas → one Icechunk AnnData of virtual refs (nothing copied) |
| `check_declarations.py` | fails if a declaration stops matching what scanpy actually reads/writes, or uses deprecated scanpy API |
| `nf/` | `meta.fields` wiring: `fields.nf` (Groovy side of the declaration), `scanpy.nf` (process), `main.nf` (good chain + `VIRTUAL_COMPOSE`, miswired chain) |
| `demo.sh` → `demo.log` | runs all of the above |

```bash
uv run python ../make_data.py 2000 500 ../data/small.zarr
uv run python check_declarations.py
cd nf && ~/.local/bin/nextflow run main.nf                    # PCA -> NEIGHBORS -> UMAP -> VIRTUAL_COMPOSE
~/.local/bin/nextflow run main.nf --chain miswired            # UMAP first: fails, nothing submitted
```

## Field paths = anndata accessor strings

The paths are **anndata's own accessor grammar** (`anndata.acc.A.resolve`, anndata ≥ 0.13), which is also what scanpy ≥ 1.13
accepts for `use=` / `out=`. So a module param such as `out: obsm.X_pca` is passed to scanpy unchanged *and* is the declared field.
`fields.split` parses paths with `A.resolve` instead of a parser of its own.

- `X`, `layers.<k>`, `obs.<col>`, `var.<col>`, `obsm.<k>`, `varm.<k>`, `obsp.<k>`, `varp.<k>`.
- obs/var/layers split on the **first dot**, so `obs.qc.pct_mt` is column `"qc.pct_mt"`. In obsm/varm a second dot is a column
  index (`obsm.X_pca.0` = `A.obsm['X_pca'][:, 0]`). That's a slice, not a field, and is rejected, so **obsm/varm keys can't contain
  dots** in this string form.
- **`uns.<key>`**: anndata 0.13.4 has no uns accessor. scverse/anndata#2750 (closes #2657, merged 2026-11-26, not released yet) adds it with
  `"uns.a.b"` = `A.uns["a"]["b"]`, **nested**. We follow that meaning, but accept only **top-level** `uns.<key>` as a field
  (`split` rejects `uns.a.b`): `uns.X_pca` is the whole `uns["X_pca"]` dict. Every scanpy function checked writes exactly one whole top-level uns
  dict per call, named after its primary output, so top-level is the granularity deltas and `meta.fields` need. A top-level uns key that
  contains a dot is not addressable. Once anndata ships #2750, `split` can hand uns paths to `A.resolve` too and our special case goes.

## Declaration (`meta.yml`, `anndata:` section)

```yaml
anndata:
  params: [n_comps, use, mask, out]   # ALL required, no defaults; null is allowed and means "none"
  reads:
    "${use}": {semantics: log_normalized}           # e.g. X, layers.log1p
    "${mask}": {dtype: bool}                        # e.g. var.highly_variable; dropped when mask is null
  writes:
    "${out}": {dtype: float32, shape: [n_obs, "${n_comps}"], semantics: embedding}   # e.g. obsm.X_pca
    "varm.${out#*.}": {shape: [n_vars, "${n_comps}"]}
    "uns.${out#*.}": {}
  # rebases: true      # shape-changing step (filter_cells): output is a new base, write_delta refuses
```

- **Every param is explicit.** `load()` (Python) and `declaration()` (Groovy) fail on a missing *or* an undeclared param. The pipeline
  always says where each input comes from and each output goes, so scanpy's defaults (`out=False` → legacy names, `mask` → `var.highly_variable` if present,
  `rep` → whatever neighbors recorded) never decide a field name.
- Two template forms, the same in Python (`fields._sub`) and Groovy (`fields.nf resolve`). `${p}` is the value, and the entry is dropped if p is null.
  `${p#*.}` is the value without its slot (POSIX "remove prefix through the first dot"), so `obsm.X_pca` → `X_pca`. scanpy needs that to name
  the outputs that follow the primary one (`varm.<k>`, `uns.<k>`).
- Entry options: `dtype`, `shape` (ints, `n_obs`, `n_vars`, `"${param}"`), `optional`, `semantics`, `overwrite` (allows writing an
  existing field), and `when: <param>` (keep the entry only if the param is not null, e.g. hvg's batch columns).

## Delta store

A delta is a zarr group in AnnData encoding containing only the declared writes. `obs`/`var` deltas are dataframes indexed by
the base's names, the mapping slots are `dict` groups, and `uns/<key>` is stored as-is. Root attrs:

```json
{"anndata_delta": {"provides": ["obsm.X_umap", "uns.X_umap"], "base": "9c7ddd62c22bf280",
  "by": "scanpy.umap@1.13.0", "semantics": {"obsm.X_umap": "embedding"},
  "params": {"use": "obsp.neighbors", "rep": "obsm.X_pca", "out": "obsm.X_umap"}}}
```

`base` = sha256 of `shape` + obs_names + var_names (first 16 hex chars), from the lazy view.

## What is checked where

| when | where | check |
|---|---|---|
| **before submission** (task creation) | `fields.nf checkFields`, called in the process `script:` block | all params explicit and declared. `meta.fields` contains every non-optional resolved read. No write clashes with an existing field unless the field is declared `overwrite: true`. On failure Nextflow aborts with `completed=0 failed=0`. |
| pipeline start | `fields.nf zarrFields(base)` | initial `meta.fields`, read from the base's consolidated `zarr.json`, with no job |
| task start | `fields.open_view(base, deltas, only=reads)` | each delta's `base` hash equals the base's. Required reads are present. Recorded semantics match declared semantics (unknown semantics, e.g. from the base, pass). The view then holds **only** the declared reads, so an undeclared read fails inside scanpy. |
| task end | `fields.write_delta` | no undeclared new field, no missing non-optional write, dtype/shape as declared, and no delta from a `rebases` step |
| CI | `check_declarations.py` | 10 (function, params) cases against the real scanpy, with `FutureWarning` as error |

`meta.fields` flows in the channel: each module emits `meta + [fields: meta.fields + WRITES]` (`withWrites`) together with
`base` and all deltas so far (`includeInputs: true`). Demo output (`demo.log`):

```
### good chain: PCA -> NEIGHBORS -> UMAP
fields: [X, layers.log1p, obs.batch, obs.cell_type, obs.n_counts, obsm.X_pca, obsm.X_umap, obsm.X_umap_old, obsp.neighbors, obsp.neighbors_distances, uns.X_pca, uns.X_umap, uns.neighbors, uns.source, var.gene_type, varm.X_pca]
[SUCCESS] completed=3 failed=0 cached=0
### miswired chain: UMAP -> PCA -> NEIGHBORS
  scanpy/umap on 'small' reads [obsp.neighbors, obsm.X_pca], which no upstream step provides.
    available: [X, layers.log1p, obs.batch, obs.cell_type, obs.n_counts, obsm.X_umap_old, uns.source, var.gene_type]
[FAILED] completed=0 failed=0 cached=0
```

The Groovy `meta.fields` after the chain equals `fields_of(open_view(base, deltas))` in Python.

Limit: the check runs when **that** task is created. A miswired *first* step fails before anything runs. A miswired later step
fails only after its upstream tasks have run, because its `meta` arrives with their outputs. Declarations are static given
params, so a whole-chain pre-check is possible. It would need the chain listed twice (once to fold, once to wire).

## VIRTUAL_COMPOSE: one AnnData whose outputs reference the inputs

The last step turns base + deltas into **one** AnnData store without copying any data (`virtual_compose.py`, ~50 lines). It reuses the
VirtualiZarr setup from the parent repo (`../icechunk_overlay.py`):
- VirtualiZarr's `ZarrParser`/`HDFParser` turn the base (`.zarr` or `.h5ad`) and each delta into chunk references (file, offset, length).
- The xarray-free writer (`write_manifest_group` / `write_manifest_array`) writes the whole base tree into a new Icechunk repo.
- Then it grafts in only the fields listed in each delta's `provides`: `obsm/X_pca`, `obsp/neighbors`, `uns/X_umap`, …. obs/var columns are
  appended to `column-order`. A field that already exists is an error, and a delta `X` is not supported yet.
- Each source directory gets its own authorized `file://` virtual chunk container, and the result is committed.

| | demo (2000 × 500) |
|---|---|
| base | 493 kB |
| 3 deltas | 714 kB |
| `VIRTUAL_COMPOSE` writes | **19 kB** (metadata + refs), 0.6 s in-process, 2.5 s as a task |
| result | `read_lazy(icechunk_overlay.read(out))`: same 16 fields and identical arrays as `open_view(base, deltas)`, same `base` hash |

- **Same base hash**, so the composed store can be the base for further deltas.
- **Readers need Icechunk.** Use `icechunk_overlay.read(out)`, which authorizes the repo's containers. Plain `ad.read_zarr(path)` doesn't work.
- **It lives only as long as its inputs.** The refs are absolute paths into the base and the upstream `work/` dirs. `nextflow clean` or
  `cleanup = true` breaks it. Unlike symlinks it fails loudly: the refs carry the source files' mtimes. `publishDir mode: 'copy'` copies only the
  refs (parent README). To publish something self-contained, either materialize it (`ad.read_zarr(read(out)).write_zarr(...)`), or publish base +
  deltas together with the composed store.
- **Lustre:** symlink overlays (`../overlay.py`) cost about the same here, but give a plain zarr path. Icechunk pays off on object storage, where the
  refs can be `s3://`.
- Icechunk warns that local-filesystem storage is not safe for concurrent commits. Each `VIRTUAL_COMPOSE` writes its own repo, so that's fine.

## Where the time goes

The good chain takes ~26 s of Nextflow wall time: PCA 6 s, NEIGHBORS 8 s, UMAP 7.8 s, VIRTUAL_COMPOSE 2.5 s. That is almost all **Python start-up, not data**:
- `import scanpy` takes ~4–5 s cold.
- neighbors/umap also import umap-learn/pynndescent (numba), ~3 s more.
- The 2000 × 500 compute is well under 1 s.
- A persistent `NUMBA_CACHE_DIR` doesn't help. The second run was the same 8.3 s, because numba already caches by default.

So every scverse module costs ~5–9 s of fixed overhead per task, more on Lustre, where imports touch thousands of small files. It doesn't grow with data size. If
it matters: put the env in a container or on node-local disk, or run several steps in one task. That fusion should be a pipeline choice, not a module one,
and the delta convention allows it, since one task can emit several deltas.

## What scanpy 1.13.0 actually does

Observed by running each function on an AnnData holding only the declared reads, and diffing fields before and after
(`check_declarations.py`, output in `demo.log`). Each read is also confirmed **necessary**: with it dropped, the function raises or
writes something undeclared.

| call | reads | writes |
|---|---|---|
| `pp.pca(n_comps=20, use="X", mask=None, out="obsm.X_pca")` | `X` | `obsm.X_pca` (float32), `varm.X_pca` (dtype = input's), `uns.X_pca` |
| `pp.pca(n_comps=10, use="layers.counts", mask="var.highly_variable", out="obsm.pca")` | `layers.counts`, `var.highly_variable` | `obsm.pca`, `varm.pca`, `uns.pca` |
| `pp.neighbors(use="obsm.X_pca", out="obsp.neighbors")` | `obsm.X_pca` | `obsp.neighbors` (connectivities, float32), `obsp.neighbors_distances` (float64), `uns.neighbors` |
| `tl.umap(use="obsp.neighbors", rep="obsm.X_pca", out="obsm.X_umap")` | `obsp.neighbors`, `obsm.X_pca` (no `uns` needed) | `obsm.X_umap` (float32, n_obs×2), `uns.X_umap` |
| `pp.highly_variable_genes(n_top_genes=50, use="X", batch=None)` (seurat) | `X` | `var.highly_variable` (bool), `var.means`, `var.dispersions` (float64), `var.dispersions_norm` (float32), `uns.hvg` |
| `… batch="obs.batch"` | `X`, `obs.batch` | above + `var.highly_variable_nbatches` (int64), `var.highly_variable_intersection` (bool) |
| `pp.filter_cells(min_genes=45, out="obs.n_genes")` | `X` | `obs.n_genes`, **shape changes → `rebases: true`** (`out` names the count column; it still subsets) |

**Defaults (`out=False`, not used by the modules):** `pca` writes `obsm.X_pca`, `varm.PCs`, `uns.pca`. `neighbors` writes `obsp.connectivities`,
`obsp.distances`, `uns.neighbors`. `umap` writes `obsm.X_umap`, `uns.umap`. **`obsm.pca` / `varm.pca` are the defaults only under
`sc.settings.preset = "scanpy-v2-preview"`**, which needs the `scanpy[scanpy2]` extra. Under the default `scanpy-v1` preset, the names are unchanged.

## What made this awkward

scanpy:
- **1.13 deprecates the old naming params** (each verified to raise `FutureWarning`): `key_added` (pca, neighbors, umap), `layer`, `mask_var`, `copy` (pca),
  `use_rep` (neighbors), `neighbors_key` (umap), `layer`/`batch_key`/`inplace` (hvg), `inplace` (filter_cells).
  They're replaced by `use=` / `out=` / `rep=` / `mask=` / `batch=` taking anndata accessors or their strings. This removed the worst problems of
  1.12, where the declarations needed `${p:-default}` / `${p:+text}` because `key_added` switched between per-slot default names
  and a shared key:
  - the hidden reads (pca's `mask` picks up `var.highly_variable` if present; umap reads `obsm[uns[...]["params"]["use_rep"]]`) can now be made explicit
  - the prefix rule `obsp.<k>_connectivities` is now `obsp.<k>` plus `obsp.<k>_distances`
- **A single-accessor `out` still derives secondary names.** `pca(out="obsm.k")` also writes `varm.k` and `uns.k`. `neighbors(out="obsp.k")` writes
  `obsp.k_distances` and `uns.k`. Hence `${p#*.}`. A mapping `out` (`{"embedding": "obsm.e", "loadings": "varm.l"}`) names the matrices
  explicitly, but **uns is always named after the primary output's key** (`uns.e`), because there is no uns accessor yet. So the legacy name set
  (`obsm.X_pca` + `uns.pca`) can't be reproduced with `out=` at all.
- Some dtypes follow the input. `varm.<k>` (loadings) has the input matrix's dtype, so it declares none.
- `highly_variable_genes`: `out` is only a bool and `flavor` changes the columns written (seurat_v3 writes `variances`, `highly_variable_rank`, …).
  Only seurat is declared.
- `filter_cells(out=...)` names the per-cell count column but still subsets. So `rebases` is per function, not per param.
- Deprecation warnings use `stacklevel` so they're attributed to the *caller*. `filterwarnings("error", FutureWarning, module="scanpy")` does not
  catch them; the check errors on all `FutureWarning`s.
- scanpy 1.13.0 requires Python ≥ 3.13. With `requires-python = ">=3.12"`, `uv add scanpy` silently resolved 1.12.6.

anndata (0.13.4):
- `anndata.acc` gives a ready-made path grammar but has no `uns` (scverse/anndata#2657), and its obsm/varm column syntax forbids dots in those keys.
- Lazy `layers` lists a `None` key. `fields_of` skips it.
- Lazy `obsp` comes back as dask-wrapped scipy sparse, where `!=` and `.max()` fail until `.compute()`.
- `ad.AnnData(obs=lazy_obs[cols], obsm={...lazy...})` works, so restricting a lazy view to the declared reads (`select`) is cheap.

Nextflow: a closure assigned to a variable can't be called as a function in strict syntax (use a `def`). `error()` in a
`script:` block aborts before submission. SnakeYAML and `JsonSlurper` are on the classpath, so `meta.yml` is the
single source for both languages.

## Open questions

1. **Explicit-only params.** The modules here require every naming param (`use`, `out`, `rep`, `mask`, `batch`), so field names never come from
   scanpy defaults or presets. The cost is that pipelines must write them out. nf-core could set them in `modules.config` (`ext.args`) or in a samplesheet.
   Should the default `out` names (`obsm.X_pca`, `obsp.neighbors`, …) be a pipeline convention, or follow the scanpy v2 preset (`obsm.pca`)?
2. **uns naming.** scanpy can't take a uns destination in `out` yet, so uns keys are derived (`uns.${out#*.}`). anndata#2750 (merged, unreleased) adds
   `A.uns[...]`, so scanpy could accept `out={"embedding": "obsm.e", "loadings": "varm.l", "uns": "uns.e"}` and remove the last derived name.
3. **Semantics vocabulary.** Used here: `raw_counts`, `log_normalized`, `embedding`, and they are only compared when both sides recorded one.
   Existing work: the CELLxGENE schema fixes *layout*, not labels (raw counts in `raw.X` when `X` is normalized, otherwise in `X`).
   Schema 3.0 lists the `uns.X_normalization` / `uns.layer_descriptions` keys as deprecated reserved names (only checked via search, not against the 5.x/7.x text).
   LaminDB validates AnnData through a composite `Schema(otype="AnnData", slots={"obs": …, "var.T": …})`. Its slot names are also dot-style, but it
   validates obs/var *features*, not matrix semantics. Neither has a "what kind of numbers is this matrix" vocabulary, so a small one would be new and
   should be raised with scverse. Also undecided: how a base declares semantics.
4. **Overwrite/delete policy.** Now a write to an existing field fails unless `overwrite: true`, and later deltas win in `open_view`.
   There is no delete. In-place `X` transforms (`normalize_total`, `log1p`) would either write `layers.*` (`out="layers.log1p"`) or rebase.
5. **Where the helper lives.** `fields.py` depends only on anndata/zarr/pyyaml. Options: inside the nf-core module containers (copied per module, drifts),
   a tiny package used by all scverse modules, or upstream. `read_lazy` + delta composition fits `anndata.experimental`. Since scanpy now exposes `out`
   kinds per function (`PCA_KINDS`, `NeighborsOut`), the declarations could be generated from scanpy itself.
6. **Whole-chain static check** (see limit above), and **h5ad bases**: `zarrFields` reads zarr metadata only. An h5ad base needs one listing job or
   a samplesheet `fields` column. `VIRTUAL_COMPOSE` already handles h5ad bases through `HDFParser`, but that isn't wired into the demo.
7. **VIRTUAL_COMPOSE as an nf-core module or a pipeline step?** It's generic (any base + any deltas with `anndata_delta` attrs), so one shared module.
   Open: a delta `X` (needs deleting the base's X nodes first), `overwrite: true` fields, and whether `-resume` should key on the Icechunk snapshot id.
