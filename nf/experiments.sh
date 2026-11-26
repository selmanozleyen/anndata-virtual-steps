#!/usr/bin/env bash
# Reproduces every Nextflow finding in the README. Run from nf/: ./experiments.sh 2>&1 | tee experiments.log
set -u
NF=${NF:-~/.local/bin/nextflow}
cd "$(dirname "$0")" && rm -rf run && mkdir run && cd run
PY=../../.venv/bin/python
run() { echo "\$ nextflow run main.nf $*"; $NF -q run ../main.nf -ansi-log false "$@" 2>&1 | grep -vE "is available|^\[(PIPELINE|WORKDIR)\]|^$"; }
dir() { $NF log last -f process,workdir | awk -v p="$1" '$1==p {print $2}'; }   # task dir of process $1 in last run
hdr() { echo; echo "### $*"; }
readable() { printf "  %-28s" "$1:"; $PY -W ignore -c "
import sys; sys.path.insert(0, '../..'); import anndata as ad, icechunk_overlay as io
p = sys.argv[1]; a = ad.read_zarr(io.read(p) if sys.argv[2] == 'ic' else p); print('OK', a.shape, sorted(a.obsm))
" "$1" "${2:-}" 2>&1 | tail -1 | cut -c1-150; }

hdr "1. fresh run (mode=symlink, publishDir copy)"
run
UP=$(dir MAKE_INPUT); OV=$(dir ADD_PCA)/pca.zarr
echo "  real bytes in task's overlay: $(du -sh "$OV" | cut -f1) | published (copy) results/pca.zarr: $(du -sh results/pca.zarr | cut -f1), symlinks in it: $(find results/pca.zarr -type l | wc -l | tr -d ' ')"
echo "  overlay X -> $(readlink "$OV/X")"

hdr "2. -resume, nothing changed"
run -resume

hdr "3. -resume, upstream input changed (n_obs 20000 -> 20001)"
run -resume --n_obs 20001 --outdir res_20001

hdr "4. publishDir mode 'link' and 'symlink' on the overlay (-resume, tasks cached, publish re-done)"
run -resume --publish_mode link --outdir res_link
echo "  res_link: regular files=$(find res_link -type f | wc -l | tr -d ' '), max path depth=$(find res_link | awk -F/ '{print NF}' | sort -n | tail -1)"
grep -h "Failed to publish" .nextflow.log | sed -E 's/(obsp\/){3,}/obsp\/obsp\/...\//' | sed -E 's/.*(DEBUG.*FilePublisher - Failed to publish).*\[link\]/  log: \1 ... [link]/' | cut -c1-260
run -resume --publish_mode symlink --outdir res_symlink
echo "  res_symlink/pca.zarr -> $(readlink res_symlink/pca.zarr)"

hdr "5. upstream task dir removed (as by 'nextflow clean' / cleanup=true / scratch purge)"
rm -rf "$UP"; echo "  rm -rf $UP"
readable "$OV"
readable res_symlink/pca.zarr
readable results/pca.zarr
run -resume

hdr "6. external input dir modified IN PLACE (deep chunk), then -resume (new session)"
$PY ../../make_data.py 20000 2000 ext.zarr >/dev/null 2>&1
run --input ext.zarr --outdir res_ext | tail -1
$PY -W ignore -c "import zarr; zarr.open_group('ext.zarr/obsm')['X_umap_old'][:] = 0" 2>/dev/null
echo "  (overwrote ext.zarr/obsm/X_umap_old chunks in place)"
run -resume --input ext.zarr --outdir res_ext | tail -1
touch ext.zarr; echo "  (touch ext.zarr)"
run -resume --input ext.zarr --outdir res_ext | tail -1

hdr "7. Icechunk mode (virtual refs), publishDir copy (new session)"
run --mode icechunk --outdir res_ic
IC=$(dir ADD_PCA)/pca.zarr
echo "  task repo: $(du -sh "$IC" | cut -f1), published: $(du -sh res_ic/pca.zarr | cut -f1)"
readable res_ic/pca.zarr
readable res_ic/pca.zarr ic
rm -rf "$(dir MAKE_INPUT)"; echo "  rm -rf upstream MAKE_INPUT task dir"
readable res_ic/pca.zarr ic
