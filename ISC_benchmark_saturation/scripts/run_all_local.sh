#!/bin/bash
set -euo pipefail

# Run the whole saturation analysis sequentially on the current machine.
# Requires Rscript on PATH (load the R module first on the cluster).

cd "$(dirname "$0")/.."

echo "[LOCAL] Scoring ISC_benchmark results"
Rscript --vanilla scripts/prepare_input.R

N_GROUPS=$(awk '/^[[:space:]]*group_sizes:/ { gsub(/.*\[|\].*/, ""); print split($0, a, ",") }' config/saturation_parameters.yaml)

for idx in $(seq 1 "$N_GROUPS"); do
  echo "[LOCAL] Running group size index $idx/$N_GROUPS"
  SLURM_ARRAY_TASK_ID="$idx" Rscript --vanilla scripts/run_group_size.R
done

echo "[LOCAL] Aggregating cached results"
Rscript --vanilla scripts/aggregate_cached_results.R

echo "[LOCAL] Done"
