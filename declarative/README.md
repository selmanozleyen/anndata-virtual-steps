# Declared AnnData fields for pipeline steps

Each step (nf-core scverse module) states which AnnData fields it **reads** and **writes**. This sits on top of the
delta convention from the parent README: an immutable **base** (h5ad or zarr, outside `work/`), and per step a small
**delta** zarr store holding only what the step adds. Consumers compose base + deltas lazily.

Versions: scanpy 1.12.6, anndata 0.13.4, zarr 3.4.2, Nextflow 26.10.2 (strict syntax).

| file | what |
|---|---|
| `modules/scanpy/<fn>/meta.yml` | the `anndata:` declaration per module (pca, neighbors, umap, highly_variable_genes, filter_cells) |
| `fields.py` | helper: `load`, `open_view`, `write_delta`, `fields_of`, `select`, `base_hash` (~170 lines) |
| `run_scanpy.py` | what a module's script does: `open_view(only=reads)` → scanpy → `write_delta` |
| `check_declarations.py` | fails if a declaration stops matching what scanpy actually reads/writes |
| `nf/` | `meta.fields` wiring: `fields.nf` (Groovy side of the declaration), `scanpy.nf` (process), `main.nf` (good + miswired chain) |
| `demo.sh` → `demo.log` | runs all of the above |

```bash
uv run python ../make_data.py 2000 500 ../data/small.zarr
uv run python check_declarations.py
cd nf && ~/.local/bin/nextflow run main.nf                    # PCA -> NEIGHBORS -> UMAP
~/.local/bin/nextflow run main.nf --chain miswired            # UMAP first: fails, nothing submitted
```

## Field paths

- `X`, or `<slot>.<key>` with slot one of `obs var obsm varm obsp varp layers uns`.
- **Split on the first dot only.** The key is opaque and may contain dots: `obs.qc.pct_mt` is obs column `"qc.pct_mt"`.
  One rule for every slot, so no escaping or quoting is needed.
- **`uns` is addressed by top-level key only.** `uns.pca` is the whole `uns["pca"]` dict, and `uns.pca.variance_ratio` means
  a top-level key named `"pca.variance_ratio"`, not a nested lookup. Every scanpy function checked writes exactly one
  top-level uns key per call (`pca`, `neighbors`, `umap`, `hvg`, or `key_added`), and always writes the whole dict. So top-level
  granularity is what deltas need, and nested paths would just add a second splitting rule.
- `raw`, `obs_names`/`var_names` and `varp` writes are not exercised. Names belong to the base (see `base` hash).

## Declaration (`meta.yml`, `anndata:` section)

```yaml
anndata:
  params:              # kwargs that change WHICH fields are touched, with the defaults the module passes
    n_comps: 50
    layer: null
    mask_var: null
    key_added: null
  reads:
    "${layer:+layers.}${layer:-X}": {semantics: log_normalized}
    "var.${mask_var}": {dtype: bool}
  writes:
    "obsm.${key_added:-X_pca}": {dtype: float32, shape: [n_obs, "${n_comps}"], semantics: embedding}
    "varm.${key_added:-PCs}": {shape: [n_vars, "${n_comps}"]}
    "uns.${key_added:-pca}": {}
  # rebases: true      # shape-changing step (filter_cells): output is a new base, write_delta refuses
```

- Entry options: `dtype` (numpy/pandas dtype string), `shape` (ints, `n_obs`, `n_vars`, `${param}`), `optional`,
  `semantics`, and `overwrite` (allows writing a field that already exists).
- Templates use POSIX parameter-expansion syntax and are resolved the same way in Python (`fields._sub`) and Groovy (`fields.nf resolve`):
  `${p}` is the value, and **the entry is dropped if p is unset**. `${p:-word}` is `word` if p is unset. `${p:+word}` is `word` if p is set,
  else empty. A key that resolves to `""` is dropped too, which is how `${batch_key:+var.highly_variable_nbatches}` becomes conditional.
- Passing a param that is not under `anndata.params` is an error. For example, `use_highly_variable`, the pre-`mask_var` name, is rejected.

## Delta store

A delta is a zarr group in AnnData encoding containing only the declared writes. `obs`/`var` deltas are dataframes indexed by
the base's names, the mapping slots are `dict` groups, and `uns/<key>` is stored as-is. Root attrs:

```json
{"anndata_delta": {"provides": ["obsm.X_umap", "uns.umap"], "base": "9c7ddd62c22bf280",
  "by": "scanpy.umap@1.12.6", "semantics": {"obsm.X_umap": "embedding"},
  "params": {"neighbors_key": null, "key_added": null, "use_rep": "X_pca"}}}
```

`base` = sha256 of `shape` + obs_names + var_names (first 16 hex chars), from the lazy view.

## What is checked where

| when | where | check |
|---|---|---|
| **before submission** (task creation) | `fields.nf checkFields`, called in the process `script:` block | `meta.fields` contains every non-optional resolved read. No write clashes with an existing field unless the field is declared `overwrite: true`. Unknown params are rejected. On failure Nextflow aborts with `completed=0 failed=0`. |
| pipeline start | `fields.nf zarrFields(base)` | initial `meta.fields`, read from the base's consolidated `zarr.json`, with no job |
| task start | `fields.open_view(base, deltas, only=reads)` | each delta's `base` hash equals the base's. Required reads are present. Recorded semantics match declared semantics (unknown semantics, e.g. from the base, pass). The view then holds **only** the declared reads, so an undeclared read fails inside scanpy. |
| task end | `fields.write_delta` | no undeclared new field (this catches scanpy's silent fallback PCA in umap/neighbors), no missing non-optional write, dtype/shape as declared, and no delta from a `rebases` step |
| CI | `check_declarations.py` | 10 (function, params) cases against the real scanpy |

`meta.fields` flows in the channel: each module emits `meta + [fields: meta.fields + WRITES]` (`withWrites`) together with
`base` and all deltas so far (`includeInputs: true`). Demo output (`demo.log`):

```
### good chain: PCA -> NEIGHBORS -> UMAP
fields: [X, layers.log1p, obs.batch, obs.cell_type, obs.n_counts, obsm.X_pca, obsm.X_umap, obsm.X_umap_old, obsp.connectivities, obsp.distances, uns.neighbors, uns.pca, uns.source, uns.umap, var.gene_type, varm.PCs]
[SUCCESS] completed=3 failed=0 cached=0
### miswired chain: UMAP -> PCA -> NEIGHBORS
  scanpy/umap on 'small' reads [uns.neighbors, obsp.connectivities, obsm.X_pca], which no upstream step provides.
    available: [X, layers.log1p, obs.batch, obs.cell_type, obs.n_counts, obsm.X_umap_old, uns.source, var.gene_type]
[FAILED] completed=0 failed=0 cached=0
```

The Groovy `meta.fields` after the chain equals `fields_of(open_view(base, deltas))` in Python, with the same 16 fields.

Limit: the check runs when **that** task is created. A miswired *first* step fails before anything runs. A miswired later step
fails only after its upstream tasks have run, because its `meta` arrives with their outputs. Declarations are static given
params, so a whole-chain pre-check is possible. It would need the chain listed twice (once to fold, once to wire).

## What scanpy 1.12.6 actually does

Observed by running each function on an AnnData holding only the declared reads, and diffing fields before and after
(`check_declarations.py`, output in `demo.log`). Each read is also confirmed **necessary**: with it dropped, the
function raises or writes something undeclared.

| function | params | reads | writes |
|---|---|---|---|
| `pp.pca` | defaults (module passes `mask_var=None`) | `X` | `obsm.X_pca` (float32, n_obs×50), `varm.PCs` (n_vars×50, dtype = X's), `uns.pca` |
| `pp.pca` | `layer=counts, mask_var=highly_variable, key_added=pc2, n_comps=10` | `layers.counts`, `var.highly_variable` | `obsm.pc2`, **`varm.pc2`**, `uns.pc2` |
| `pp.neighbors` | `use_rep=X_pca` | `obsm.X_pca` | `obsp.connectivities` (float32), `obsp.distances` (float64), `uns.neighbors` |
| `pp.neighbors` | `key_added=nn` | `obsm.X_pca` | **`obsp.nn_connectivities`, `obsp.nn_distances`**, `uns.nn` |
| `tl.umap` | defaults | `uns.neighbors`, `obsp.connectivities`, `obsm.X_pca` | `obsm.X_umap` (float32, n_obs×2), `uns.umap` |
| `tl.umap` | `neighbors_key=nn, key_added=um` | `uns.nn`, `obsp.nn_connectivities`, `obsm.X_pca` | `obsm.um`, `uns.um` |
| `pp.highly_variable_genes` | `n_top_genes=50` (flavor seurat) | `X` | `var.highly_variable` (bool), `var.means`, `var.dispersions` (float64), `var.dispersions_norm` (float32), `uns.hvg` |
| `pp.highly_variable_genes` | `+ batch_key=batch` | `X`, `obs.batch` | above + `var.highly_variable_nbatches`, `var.highly_variable_intersection` |
| `pp.filter_cells` | `min_genes=45` / `min_counts=150` | `X` | `obs.n_genes` / `obs.n_counts`, **shape changes → `rebases: true`** |

## What made this awkward

scanpy:
- **`key_added` is a mode switch, not a name.** If unset, every slot gets its own fixed name (`X_pca` / `PCs` / `pca`). If set,
  pca uses the same key in all three slots (`varm.pc2`, not `varm.PCs`), and neighbors uses it as a *prefix* in obsp
  (`nn_connectivities`) but a plain key in uns. Covering this is why the templates need `:-` and `:+`.
- **Hidden, data-dependent reads.** `pca`'s default `mask_var` uses `var.highly_variable` *if present*. `neighbors(use_rep=None)`
  picks `obsm.X_pca`, `obsm.pca`, or `X` depending on what exists and on `n_vars`. `umap` has no `use_rep`: it reads
  `obsm[uns[neighbors_key]["params"]["use_rep"]]`, and the obsp key from `uns[neighbors_key]["connectivities_key"]`. The modules
  therefore pass `mask_var=None` and `use_rep=X_pca` explicitly, and umap carries a declaration-only `use_rep` param
  (`run_scanpy.call` filters kwargs by signature). The check fixture reproduces the hidden default: its `X_pca` silently used HVGs.
- **Silent side-effect writes.** If `obsm.X_pca` is missing and `n_vars > 50`, `neighbors` and `umap` *run PCA themselves*
  (UserWarning only) and write `obsm.X_pca`, `varm.PCs`, `uns.pca`. `write_delta` turns that into an error.
- Asymmetric defaults: `umap(neighbors_key="neighbors")` vs `neighbors(key_added=None)`. Explicitly calling
  `neighbors(key_added="neighbors")` writes `obsp.neighbors_connectivities`, while the umap template assumes `obsp.connectivities`. In
  that one case the declaration is wrong, and the pre-submission check rejects a chain scanpy would accept.
- Some dtypes follow the input: `varm.PCs` has X's dtype (float32 or float64), so it declares no dtype. `write_delta` caught this on the
  first Nextflow run, because the check fixture had used float64 X. hvg's `means`/`dispersions` (float64) and `dispersions_norm` (float32) are fixed.
- `highly_variable_genes` `flavor` changes the written columns (seurat_v3 writes `variances`, `highly_variable_rank`, …). Only seurat is declared,
  so passing `flavor` is rejected as an undeclared param.

anndata (0.13.4):
- Lazy `layers` lists a `None` key. `fields_of` skips it.
- Lazy `obsp` comes back as dask-wrapped scipy sparse, where `!=` and `.max()` fail until `.compute()`.
- `ad.AnnData(obs=lazy_obs[cols], obsm={...lazy...})` works, so restricting a lazy view to the declared reads (`select`) is
  cheap. Selecting `Dataset2D` columns with a list works.
- `write_elem` of `uns` with `None` values (pca's `params.mask_var`) round-trips.

Nextflow: a closure assigned to a variable can't be called as a function in strict syntax (use a `def`). `error()` in a
`script:` block aborts before submission. SnakeYAML and `JsonSlurper` are on the classpath, so `meta.yml` is the
single source for both languages.

## Open questions

1. **Param-templated names.** POSIX `${p:-x}` / `${p:+x}` covers scanpy's naming. Alternatives: modules always pass an explicit
   `key_added`, so no defaults and plain `${key_added}`. That's simpler but differs from scanpy's default names, which users and
   downstream tools expect (`X_pca`, `X_umap`). Should scanpy expose its naming (e.g. a `pca.output_keys(key_added)`) instead?
2. **Semantics vocabulary.** Used here: `raw_counts`, `log_normalized`, `embedding`, and they are only compared when both sides recorded one.
   Existing work: the CELLxGENE schema fixes *layout*, not labels (raw counts in `raw.X` when `X` is normalized, otherwise in `X`).
   Schema 3.0 lists the `uns.X_normalization` / `uns.layer_descriptions` keys as deprecated reserved names, so there is no per-layer
   label to borrow (only checked via search, not against the 5.x/7.x text). LaminDB validates AnnData through a composite
   `Schema(otype="AnnData", slots={"obs": …, "var.T": …})`. Its slot names are also dot-style, but it validates obs/var
   *features* (columns, ontologies), not matrix semantics. Neither has a "what kind of numbers is this matrix" vocabulary, so a small
   one (counts / normalized / log1p / scaled / embedding / graph) would be new and should be raised with scverse. Also undecided:
   how a base declares semantics (samplesheet column? `uns` key?).
3. **Overwrite/delete policy.** Now a write to an existing field fails unless `overwrite: true`, and later deltas win in `open_view`.
   There is no delete. In-place `X` transforms (`normalize_total`, `log1p`) would either write `layers.*` or rebase. Deltas
   may contain `X` (supported by `open_view`), but that hides the base's X and needs a decision.
4. **Where the helper lives.** `fields.py` is ~170 lines with no deps beyond anndata/zarr/pyyaml. Options: inside the nf-core module
   containers (copied per module, drifts), a tiny package used by all scverse modules, or upstream. `read_lazy` + delta
   composition fits `anndata.experimental`, and the declarations could sit next to the functions in scanpy.
5. **Whole-chain static check** (see limit above), and **h5ad bases**: `zarrFields` reads zarr metadata only. An h5ad base needs
   one listing job or a samplesheet `fields` column.
6. Granularity: obs/var deltas are per column, so two steps can both add obs columns. Is `uns` top-level-only enough for squidpy and others
   (e.g. `uns["spatial"][library_id]`)?
