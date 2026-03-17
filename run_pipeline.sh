#!/bin/bash
#BSUB -J cci_pipeline
#BSUB -P acc_roussp01a
#BSUB -q private
#BSUB -n 8
#BSUB -R span[hosts=1]
#BSUB -R rusage[mem=64G]
#BSUB -W 143:59
#BSUB -o logs/pipeline_out.%J
#BSUB -e logs/pipeline_err.%J

set -euo pipefail

MAIL_TO="christian.porras@icahn.mssm.edu"

notify_status() {
  STATUS=$?
  HOSTNAME=$(hostname)
  TIMESTAMP=$(date)

  local run_log_dir="${RUN_DIR:-$(pwd)}/logs"
  local jobid="${LSB_JOBID:-NO_LSB_JOBID}"

  local subject_success="✅ Snakemake job completed on $HOSTNAME"
  local subject_fail="❌ Snakemake job FAILED on $HOSTNAME"

  if [ "${DRY_RUN:-0}" -eq 1 ]; then
    echo "Dry run detected. Skipping email notification."
    return 0
  fi

  if [ "$STATUS" -eq 0 ]; then
    local body="Snakemake pipeline completed successfully on $HOSTNAME at $TIMESTAMP for job ID $jobid.
Run directory: ${RUN_DIR:-unknown}"
    echo "$body" | mail -s "$subject_success" "$MAIL_TO"
  else
    local body="Snakemake pipeline FAILED on $HOSTNAME at $TIMESTAMP for job ID $jobid.

Run directory: ${RUN_DIR:-unknown}
Check error log: ${run_log_dir}/pipeline_err.${jobid}"
    echo "$body" | mail -s "$subject_fail" "$MAIL_TO"
  fi
}
trap notify_status EXIT

# -----------------------------
# Resolve pipeline and config
# -----------------------------
PIPELINE_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

CONFIG="${CONFIG:-${1:-}}"
if [ -z "$CONFIG" ]; then
  echo "Usage: ./run_pipeline.sh <path/to/config.yaml> [snakemake args]"
  exit 1
fi
shift || true

CONFIG_ABS="$(readlink -f "$CONFIG")"
if [ ! -f "$CONFIG_ABS" ]; then
  echo "Config not found: $CONFIG"
  exit 1
fi

RUN_DIR="$(dirname "$CONFIG_ABS")"

SNAKEFILE="$PIPELINE_ROOT/Snakefile"
VALIDATOR="$PIPELINE_ROOT/workflow/scripts/validate_config.py"

if [ ! -f "$SNAKEFILE" ]; then
  echo "Snakefile not found: $SNAKEFILE"
  exit 1
fi

if [ ! -f "$VALIDATOR" ]; then
  echo "Validator not found: $VALIDATOR"
  exit 1
fi

# -----------------------------
# Environment setup
# -----------------------------
ml purge
unset PYTHONPATH
ml gcc/14.2.0
ml anaconda3/latest
source /hpc/packages/minerva-centos7/anaconda3/2021.5/etc/profile.d/conda.sh
conda deactivate || true
conda deactivate || true
source activate liana_2025

# -----------------------------
# Run directory scope
# -----------------------------
mkdir -p "$RUN_DIR/logs"
mkdir -p "$RUN_DIR/results"

cd "$RUN_DIR"

echo "Pipeline root : $PIPELINE_ROOT"
echo "Run directory : $RUN_DIR"
echo "Config file   : $CONFIG_ABS"
echo "Snakefile     : $SNAKEFILE"
echo "Working dir   : $(pwd)"
echo "Python        : $(which python)"
python --version

# -----------------------------
# Validate config
# -----------------------------
python "$VALIDATOR" "$CONFIG_ABS"

# -----------------------------
# Threads
# -----------------------------
export OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1

CORES="${LSB_DJOB_NUMPROC:-32}"

DRY_RUN=0
for arg in "$@"; do
  if [ "$arg" = "--dry-run" ] || [ "$arg" = "-n" ]; then
    DRY_RUN=1
    break
  fi
done

# -----------------------------
# Launch snakemake
# -----------------------------
snakemake \
  --snakefile "$SNAKEFILE" \
  --configfile "$CONFIG_ABS" \
  --directory "$RUN_DIR" \
  --config \
    pipeline_root="$PIPELINE_ROOT" \
    run_dir="$RUN_DIR" \
    lsb_jobid="${LSB_JOBID:-}" \
    lsb_jobindex="${LSB_JOBINDEX:-0}" \
    lsb_queue="${LSB_QUEUE:-}" \
    n_cores="$CORES" \
  --cores "$CORES" \
  --resources mem_mb=512000 \
  --use-conda \
  --keep-going \
  --latency-wait 60 \
  "$@"