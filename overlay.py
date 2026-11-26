"""Symlink overlay: out/ = input's elements as symlinks + new obsm/<key> written for real.

Only metadata (root + obsm zarr.json) and the new array are real files in `out`.
Nothing is ever written through a symlink, so the input is never modified.
"""
import os, shutil
from pathlib import Path
import anndata as ad, zarr


def overlay(src, out, key, value):
    src, out = Path(src).resolve(), Path(out)
    out.mkdir(parents=True)
    for child in src.iterdir():
        if child.name in ("zarr.json", "obsm"):
            continue
        (out / child.name).symlink_to(child)
    (out / "obsm").mkdir()
    shutil.copy(src / "zarr.json", out / "zarr.json")          # real copy: gets re-consolidated
    shutil.copy(src / "obsm" / "zarr.json", out / "obsm" / "zarr.json")
    for child in (src / "obsm").iterdir():
        if child.name != "zarr.json":
            (out / "obsm" / child.name).symlink_to(child)
    assert key not in os.listdir(out / "obsm"), f"obsm/{key} exists in input"
    g = zarr.open_group(out, mode="r+", use_consolidated=False)
    ad.io.write_elem(g["obsm"], key, value)
    zarr.consolidate_metadata(out)


def real_bytes(path):
    """Bytes of regular files under path, not following symlinks (what the overlay actually wrote)."""
    return sum(os.lstat(os.path.join(d, f)).st_size
               for d, _, fs in os.walk(path) for f in fs
               if not os.path.islink(os.path.join(d, f)))

