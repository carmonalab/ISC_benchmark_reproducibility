#!/bin/bash
set -euo pipefail

# ISC Benchmark saturation analysis on HPC (SLURM)
#
# Usage:
#   bash scripts/submit_saturation_hpc.sh
#
# Submits three chained jobs (same cluster settings/modules as ISC_benchmark):
#   1. prepare    : score ISC_benchmark/results_dev metrics into the saturation input
#   2. group array: one task per analysis.group_sizes entry (afterok:prepare)
#   3. aggregate  : combine cached group results (afterok:array)
#
# Resources can be overridden, e.g.:
#   SLURM_GROUP_MEM=200G SLURM_GROUP_TIME=24:00:00 bash scripts/submit_saturation_hpc.sh

SCRIPT_DIR="$( cd "$( dirname "${BASH_SOURCE[0]}" )" && pwd )"
PROJECT_DIR="$( cd "$SCRIPT_DIR/.." && pwd )"
LOG_DIR="$PROJECT_DIR/logs"

SLURM_PARTITION="${SLURM_PARTITION:-public-cpu}"
SLURM_NODES="${SLURM_NODES:-1}"

SLURM_PREPARE_CPUS="${SLURM_PREPARE_CPUS:-8}"
SLURM_PREPARE_MEM="${SLURM_PREPARE_MEM:-64G}"
SLURM_PREPARE_TIME="${SLURM_PREPARE_TIME:-04:00:00}"

SLURM_GROUP_CPUS="${SLURM_GROUP_CPUS:-8}"
SLURM_GROUP_MEM="${SLURM_GROUP_MEM:-200G}"
SLURM_GROUP_TIME="${SLURM_GROUP_TIME:-24:00:00}"

SLURM_AGG_CPUS="${SLURM_AGG_CPUS:-4}"
SLURM_AGG_MEM="${SLURM_AGG_MEM:-32G}"
SLURM_AGG_TIME="${SLURM_AGG_TIME:-01:00:00}"

mkdir -p "$LOG_DIR"

log_message() {
  local level="$1"
  shift
  printf '[%s] [%s] %s\n' "$(date +'%Y-%m-%d %H:%M:%S')" "$level" "$*" >&2
}

# Group sizes are read from the config without needing R on the login node
N_GROUPS="$(
  awk '
    /^[[:space:]]*group_sizes:/ {
      gsub(/.*\[|\].*/, "")
      n = split($0, a, ",")
      print n
    }
  ' "$PROJECT_DIR/config/saturation_parameters.yaml"
)"
if [[ -z "$N_GROUPS" || "$N_GROUPS" -lt 1 ]]; then
  log_message "ERROR" "Could not read analysis.group_sizes from config/saturation_parameters.yaml"
  exit 1
fi

# submit_job <label> <r_script> <cpus> <mem> <time> [extra sbatch args...]
submit_job() {
  local label="$1" r_script="$2" cpus="$3" mem="$4" time_limit="$5"
  shift 5
  local log_id="%j"
  [[ "$label" == "group" ]] && log_id="%A_%a"

  PROJECT_DIR="$PROJECT_DIR" R_SCRIPT="$r_script" sbatch --parsable \
    --export=ALL \
    --job-name="isc-saturation-${label}" \
    --partition="$SLURM_PARTITION" \
    --nodes="$SLURM_NODES" \
    --cpus-per-task="$cpus" \
    --mem="$mem" \
    --time="$time_limit" \
    --output="$LOG_DIR/slurm-saturation-${label}-${log_id}.out" \
    --error="$LOG_DIR/slurm-saturation-${label}-${log_id}.err" \
    "$@" <<'SLURM_SCRIPT'
#!/bin/bash
set -euo pipefail

if command -v module >/dev/null 2>&1; then
  module purge 2>/dev/null || true
  module load GCC/14.3.0 2>/dev/null || true
  module load R/4.5.2 2>/dev/null || true
  module load GLPK/5.0 2>/dev/null || true
  module load cairo/1.17.8 2>/dev/null || true
  module load freetype/2.13.0 2>/dev/null || true
  module load libwebp/1.3.1 2>/dev/null || true
fi

cd "$PROJECT_DIR"

echo "========== Job Started =========="
echo "Time: $(date)"
echo "Hostname: $(hostname)"
echo "Working directory: $(pwd)"
echo "Script: ${R_SCRIPT}"
echo "Array task: ${SLURM_ARRAY_TASK_ID:-none}"
echo "================================="

Rscript --vanilla "$R_SCRIPT"

echo "========== Job Finished =========="
echo "Time: $(date)"
echo "================================="
SLURM_SCRIPT
}

if ! command -v sbatch >/dev/null 2>&1; then
  log_message "ERROR" "sbatch not found. Run scripts/run_all_local.sh instead."
  exit 1
fi

log_message "INFO" "Submitting saturation pipeline (${N_GROUPS} group sizes) from $PROJECT_DIR"

PREP_JOB_ID="$(submit_job prepare scripts/prepare_input.R \
  "$SLURM_PREPARE_CPUS" "$SLURM_PREPARE_MEM" "$SLURM_PREPARE_TIME")"
log_message "INFO" "Submitted prepare job: $PREP_JOB_ID"

ARRAY_JOB_ID="$(submit_job group scripts/run_group_size.R \
  "$SLURM_GROUP_CPUS" "$SLURM_GROUP_MEM" "$SLURM_GROUP_TIME" \
  --array=1-"$N_GROUPS" --dependency=afterok:"$PREP_JOB_ID")"
log_message "INFO" "Submitted group-size array job: $ARRAY_JOB_ID"

AGG_JOB_ID="$(submit_job aggregate scripts/aggregate_cached_results.R \
  "$SLURM_AGG_CPUS" "$SLURM_AGG_MEM" "$SLURM_AGG_TIME" \
  --dependency=afterok:"$ARRAY_JOB_ID")"
log_message "INFO" "Submitted aggregation job: $AGG_JOB_ID"
