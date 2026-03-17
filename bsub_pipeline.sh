#!/bin/bash
set -euo pipefail

CONFIG="${1:?Usage: ./submit_pipeline.sh runs/NAME/config.yaml}"
RUN_DIR="$(dirname "$CONFIG")"
RUN_NAME="$(basename "$RUN_DIR")"

mkdir -p "$RUN_DIR/logs"

bsub <<EOF
#!/bin/bash
#BSUB -J cci_${RUN_NAME}
#BSUB -P acc_roussp01a
#BSUB -q private
#BSUB -n 8
#BSUB -R span[hosts=1]
#BSUB -R rusage[mem=64G]
#BSUB -W 143:59
#BSUB -o ${RUN_DIR}/logs/pipeline_out.%J
#BSUB -e ${RUN_DIR}/logs/pipeline_err.%J

export CONFIG="${CONFIG}"
bash run_pipeline.sh
EOF