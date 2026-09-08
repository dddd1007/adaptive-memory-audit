#!/usr/bin/env bash
# Checks run in an isolated copy. Published scientific outputs are never overwritten.
set -euo pipefail
study_root="$(cd "$(dirname "$0")/.." && pwd)"
dest="${1:?Usage: run_audit_revision_check.sh NEW_OUTPUT_DIRECTORY}"
[[ ! -e "$dest" ]] || { echo 'Output directory already exists.' >&2; exit 2; }
mkdir -p "$dest"
dest="$(cd "$dest" && pwd)"
mkdir -p "$dest/studies" "$dest/logs"
for name in observation_audit legacy_certification marginalization_check; do cp -R "$study_root/studies/$name" "$dest/studies/$name"; done
export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
julia_bin="${JULIA_BIN:-julia}";rscript_bin="${RSCRIPT_BIN:-Rscript}"
[[ "$("$julia_bin" --startup-file=no -e 'print(VERSION)')" == '1.12.7' ]] || { echo 'Julia 1.12.7 is required.' >&2; exit 2; }
p="$dest/studies/observation_audit"
"$julia_bin" --startup-file=no "$p/src/test.jl"
"$julia_bin" --startup-file=no "$p/src/summarize.jl" formal
"$rscript_bin" "$p/src/validate_summary.R" "$p/outputs/formal"
"$rscript_bin" "$p/analysis/validate_complete.R" "$p/outputs/formal"
"$rscript_bin" "$p/analysis/check_fixed.R" "$p"
l="$dest/studies/legacy_certification"
python3 "$l/src/freeze_check.py" check
"$julia_bin" --startup-file=no "$l/analysis/summarize.jl"
"$rscript_bin" "$l/analysis/validate_outputs.R" "$l" "$study_root/outputs_julia"
"$rscript_bin" "$l/src/validate_dynamic.R" "$l"
"$rscript_bin" "$dest/studies/marginalization_check/src/validate.R" "$dest/studies/marginalization_check"
echo 'All audit-revision portable checks passed.'
