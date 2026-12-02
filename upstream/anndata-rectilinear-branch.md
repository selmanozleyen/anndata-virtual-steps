# anndata branch `rectilinear-lazy-read` (local only: `~/projects/anndata-rectilinear`, a worktree of `~/projects/anndata`)

Base: tag `0.13.4`. Needed to read VIRTUALCONCAT results lazily: their arrays use Zarr's rectilinear chunk grid, where zarr raises
`NotImplementedError` for `.chunks`, and both dask's `from_array` and anndata's lazy wrapper read it through `getattr(x, "chunks", None)`
(which only swallows `AttributeError`).

| change | where |
|---|---|
| `read_zarr_array`: rectilinear arrays become `da.map_blocks(make_dask_chunk, chunks=elem.read_chunk_sizes)` | `src/anndata/_io/specs/lazy_methods.py` |
| `ZarrOrHDF5Wrapper`: `chunks = None` when zarr refuses it (same fallback as h5py `AstypeView`) | `src/anndata/experimental/backed/_lazy_arrays.py` |
| tests: rectilinear array and rectilinear categorical codes read lazily | `tests/lazy/test_read.py` |
| sparse `to_memory`: indices and indptr get one int32/int64 dtype (indices written in their smallest dtype, as annbatch does, broke `nonzero()`, `tocoo()`) | `src/anndata/_core/sparse_dataset.py`, `tests/test_io_elementwise.py` |

Nothing pushed. Upstream question: should zarr raise `AttributeError` (so `getattr` defaults work) instead of `NotImplementedError`?
