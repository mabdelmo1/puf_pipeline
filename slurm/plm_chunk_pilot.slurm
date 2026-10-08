#!/bin/bash
#SBATCH --job-name=esm2_chunk0
#SBATCH --account=ACF-UTK0011
#SBATCH --partition=campus-gpu
#SBATCH --qos=campus-gpu
#SBATCH --gres=gpu:1
#SBATCH --cpus-per-task=4
#SBATCH --mem=24G
#SBATCH --time=01:00:00
#SBATCH --output=logs/plm_chunk0_%j.out
#SBATCH --error=logs/plm_chunk0_%j.err

export OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK}

cd /nfs/home/mabdelmo/puf_pipeline

source /lustre/isaac24/scratch/mabdelmo/miniconda3/etc/profile.d/conda.sh
conda activate puf_plm

export HF_HOME=/lustre/isaac24/scratch/mabdelmo/puf_pipeline/models/huggingface

INPUT=/lustre/isaac24/scratch/mabdelmo/puf_pipeline/databases/plm_reference/chunks/chunk_000.fasta

OUTPUT=/lustre/isaac24/scratch/mabdelmo/puf_pipeline/embeddings/plm_reference_chunks/chunk_000_embeddings.npz

echo "=================================================="
echo "ESM-2 PRODUCTION CHUNK PILOT"
echo "Job ID: ${SLURM_JOB_ID}"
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
echo "PILOT SUMMARY"
echo "Exit status: ${STATUS}"
echo "Elapsed seconds: ${ELAPSED}"
echo "Elapsed minutes: $((ELAPSED / 60))"
echo "Output:"
ls -lh "$OUTPUT"
echo "End: $(date)"
echo "=================================================="

exit "$STATUS"
