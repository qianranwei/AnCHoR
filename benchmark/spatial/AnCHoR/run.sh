#!/usr/bin/env bash
set -euo pipefail

root=/home/data/weiqianran/projects/anchor
run_dir=$(pwd -P)
[[ "$run_dir" == "$root"/dlpfc-neighbor-fusion-* && "$(dirname "$run_dir")" == "$root" ]]
umask 077
mkdir library tmp smoke full
for folder in library tmp smoke full; do
    [[ "$(realpath "$folder")" == "$run_dir/$folder" ]]
done
export TMPDIR="$run_dir/tmp" R_LIBS="$run_dir/library"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1 NUMEXPR_NUM_THREADS=1

if ! command -v micromamba >/dev/null; then
    export PATH="$(dirname "${MAMBA_EXE:?Micromamba executable is required}"):$PATH"
fi
micromamba run -n renv R CMD INSTALL --library="$R_LIBS" AnCHoR-main
(cd smoke && micromamba run -n renv Rscript --vanilla ../run_neighbor_fusion.R smoke "$@")
(cd full && micromamba run -n renv Rscript --vanilla ../run_neighbor_fusion.R "$@")
