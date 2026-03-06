#!/bin/bash
#BSUB -J cci_pipeline
#BSUB -P acc_roussp01a
#BSUB -q private
#BSUB -n 8
#BSUB -R span[hosts=1]
#BSUB -R rusage[mem=64G]
#BSUB -W 143:59
#BSUB -o /sc/arion/projects/psychAD/cci/250711_rerun_cci/logs/pipeline_out.%J
#BSUB -e /sc/arion/projects/psychAD/cci/250711_rerun_cci/logs/pipeline_err.%J

# === EMAIL SETUP ===
MAIL_TO="christian.porras@icahn.mssm.edu"

# Trap errors and always notify
notify_status() {
  STATUS=$?
  HOSTNAME=$(hostname)
  TIMESTAMP=$(date)
  LOG_PATH="logs"
  SUBJECT_SUCCESS="✅ Snakemake job completed on $HOSTNAME"
  SUBJECT_FAIL="❌ Snakemake job FAILED on $HOSTNAME"
  if [ $STATUS -eq 0 ]; then
    BODY="Snakemake pipeline completed successfully on $HOSTNAME at $TIMESTAMP for job ID $LSB_JOBID."
    echo "$BODY" | mail -s "$SUBJECT_SUCCESS" "$MAIL_TO"
  else
    BODY="Snakemake pipeline FAILED on $HOSTNAME at $TIMESTAMP for job ID $LSB_JOBID.\n\nCheck error log: ${LOG_PATH}/pipeline_err.${LSB_JOBID}"
    echo -e "$BODY" | mail -s "$SUBJECT_FAIL" "$MAIL_TO"
  fi
}
trap notify_status EXIT


# === ENVIRONMENT SETUP ===
ml purge
unset PYTHONPATH
ml gcc/14.2.0
ml anaconda3/latest
source /hpc/packages/minerva-centos7/anaconda3/2021.5/etc/profile.d/conda.sh
conda deactivate || true
conda deactivate || true
source activate liana_2025
mkdir -p logs
# mkdir -p results

cd /sc/arion/projects/psychAD/cci/250711_rerun_cci

# === ENSURE RESULTS DIR EXISTS ===
# Extract `results_dir` from config.yaml and mkdir
RES_DIR=$(python3 - <<'PYCODE'
import yaml
cfg = yaml.safe_load(open("config.yaml"))
# adjust the key if your yaml uses a different name
print(cfg.get("results_dir", "results"))
PYCODE
)
echo "Creating results directory: $RES_DIR"
mkdir -p "$RES_DIR"


# === PATHS AND CONFIG ===
set -e
CONFIG="config.yaml"
VALIDATOR="scripts/validate_config.py"
SNAKEFILE="Snakefile"

echo "Allocated cores: $LSB_DJOB_NUMPROC"

CORES=${LSB_DJOB_NUMPROC:-32}  # fallback if not set

echo "Using Python from: $(which python)"
python --version

# === OPTIONAL: touch existing files to mark as fresh ===
# find /sc/arion/projects/psychAD/cci/250711_rerun_cci/results/SubID/subclass/ -name "*.parquet" -exec touch {} +

# === CONFIG VALIDATION ===
if [ ! -f "$VALIDATOR" ]; then
  echo "❌ Validator script not found at: $VALIDATOR"
  exit 1
fi

echo "🔎 Validating config.yaml..."
python "$VALIDATOR" "$CONFIG"
if [ $? -ne 0 ]; then
  echo "❌ Config validation failed. Check required paths and keys."
  exit 1
fi

echo "✅ Config validated successfully."

# === SET ENVIRONMENT VARIABLES FOR SNKMAKE ===
export OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1

# === RUN SNAKEMAKE ===
echo "🚀 Running Snakemake..."
snakemake \
  --snakefile "$SNAKEFILE" \
  --configfile "$CONFIG" \
  --config lsb_jobid=$LSB_JOBID lsb_jobindex=${LSB_JOBINDEX:-0} lsb_queue=$LSB_QUEUE n_cores=$CORES \
  --cores "$CORES" \
  --resources mem_mb=512000 \
  --use-conda \
  --keep-going \
  --latency-wait 60 \
  "$@"

# --rerun-incomplete \
# --unlock \

# === CHECK IF DRY RUN ===
if [[ "$*" == *"--dry-run"* || "$*" == *"-n"* ]]; then
  echo "🧪 Dry run detected. Skipping email notification."
  exit 0
fi