#!/bin/bash
#SBATCH --job-name=esm2_ref
#SBATCH --account=ACF-UTK0011
#SBATCH --partition=campus-gpu
#SBATCH --qos=campus-gpu
#SBATCH --gres=gpu:1
#SBATCH --cpus-per-task=4
#SBATCH --mem=24G
#SBATCH --time=01:00:00
#SBATCH --array=7-12%3
#SBATCH --output=logs/esm2_ref_%A_%a.out
#SBATCH --error=logs/esm2_ref_%A_%a.err

export OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK}

cd /nfs/home/mabdelmo/puf_pipeline

source /lustre/isaac24/scratch/mabdelmo/miniconda3/etc/profile.d/conda.sh
conda activate puf_plm

export HF_HOME=/lustre/isaac24/scratch/mabdelmo/puf_pipeline/models/huggingface

CHUNK=$(printf "%03d" "${SLURM_ARRAY_TASK_ID}")

INPUT="/lustre/isaac24/scratch/mabdelmo/puf_pipeline/databases/plm_reference/chunks/chunk_${CHUNK}.fasta"

OUTPUT="/lustre/isaac24/scratch/mabdelmo/puf_pipeline/embeddings/plm_reference_chunks/chunk_${CHUNK}_embeddings.npz"

echo "=================================================="
echo "ESM-2 REFERENCE EMBEDDING"
echo "Array job: ${SLURM_ARRAY_JOB_ID}"
echo "Array task: ${SLURM_ARRAY_TASK_ID}"
echo "Chunk: ${CHUNK}"
echo "Node: $(hostname)"
echo "Start: $(date)"
echo "Input: ${INPUT}"
echo "Output: ${OUTPUT}"
echo "=================================================="

nvidia-smi --query-gpu=name,memory.total,driver_version \
    --format=csv,noheader

echo
echo "Proteins in input:"
grep -c '^>' "$INPUT"

# Checkpoint protection:
# If this output already exists, do not recompute it.
if [[ -s "$OUTPUT" ]]; then
    echo
    echo "Output already exists and is non-empty."
    echo "Skipping chunk ${CHUNK}."
    exit 0
fi

START=$(date +%s)

python src/run_plm.py \
    --fasta "$INPUT" \
    --output "$OUTPUT" \
    --batch-size 8

STATUS=$?

END=$(date +%s)
ELAPSED=$((END - START))

echo
echo "=================================================="
echo "CHUNK SUMMARY"
echo "Chunk: ${CHUNK}"
echo "Exit status: ${STATUS}"
echo "Elapsed seconds: ${ELAPSED}"
echo "Elapsed minutes: $((ELAPSED / 60))"

if [[ -f "$OUTPUT" ]]; then
    echo "Output:"
    ls -lh "$OUTPUT"
else
    echo "Output file was NOT created."
fi

echo "End: $(date)"
echo "=================================================="

exit "$STATUS"
