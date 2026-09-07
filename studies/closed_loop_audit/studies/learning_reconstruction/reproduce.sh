#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
julia --startup-file=no -e 'VERSION==v"1.12.7" || error("Use frozen Julia 1.12.7")'
julia --startup-file=no src/test.jl
pids=()
for shard in 1 2 3 4; do
 julia --startup-file=no src/run.jl formal "$shard" 4 > "logs/reproduction_${shard}.txt" 2>&1 &
 pids+=("$!")
done
failed=0
for pid in "${pids[@]}"; do wait "$pid" || failed=1; done
[[ "$failed" == 0 ]] || exit 1
julia --startup-file=no src/summarize.jl
Rscript src/validate.R
Rscript src/report.R
