#!/bin/bash
#BSUB -J split_rosmap[1-50]
#BSUB -P acc_roussp01a
#BSUB -q private
#BSUB -n 4
#BSUB -R "span[hosts=1]"
#BSUB -R "rusage[mem=64G]"
#BSUB -W 72:00
#BSUB -o logs/split_h5ad_out.%J.%I
#BSUB -e logs/split_h5ad_err.%J.%I

set -euo pipefail

ml purge
unset PYTHONPATH
ml gcc/14.2.0
ml anaconda3/latest
source /hpc/packages/minerva-centos7/anaconda3/2021.5/etc/profile.d/conda.sh
conda deactivate || true
conda deactivate || true
source activate liana_2025

# assume job submitted from runs/ROSMAP
RUN_DIR=$(pwd)

INPUT_H5AD="data/h5ad/240322_Mathys2023Cell_427snRNA_FINAL.h5ad"
OUTDIR="data/h5ad/donors"
BATCH_FILE="data/metadata/donor_batches.txt"
DONOR_LABEL="individualID"

SCRIPT="../../workflow/scripts/split_h5ad.py"

mkdir -p logs
mkdir -p "$OUTDIR"

LINE_NUM=${LSB_JOBINDEX}
BATCH_VALUES=$(sed -n "${LINE_NUM}p" "$BATCH_FILE")

echo "Run dir: $RUN_DIR"
echo "Batch $LINE_NUM donors: $BATCH_VALUES"

python -u "$SCRIPT" \
    --input "$INPUT_H5AD" \
    --output_dir "$OUTDIR" \
    --split_label "$DONOR_LABEL" \
    --values "$BATCH_VALUES" \
    --min_cells 5