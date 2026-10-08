#!/bin/bash
#SBATCH --job-name=esm2_len8
#SBATCH --account=ACF-UTK0011
#SBATCH --partition=campus-gpu
#SBATCH --qos=campus-gpu
#SBATCH --gres=gpu:1
#SBATCH --cpus-per-task=4
#SBATCH --mem=24G
#SBATCH --time=00:30:00
#SBATCH --output=logs/plm_lengthaware8_%j.out
#SBATCH --error=logs/plm_lengthaware8_%j.err

export OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK}

cd /nfs/home/mabdelmo/puf_pipeline

source /lustre/isaac24/scratch/mabdelmo/miniconda3/etc/profile.d/conda.sh
conda activate puf_plm

export HF_HOME=/lustre/isaac24/scratch/mabdelmo/puf_pipeline/models/huggingface

FASTA=/lustre/isaac24/scratch/mabdelmo/puf_pipeline/databases/plm_reference/mmseqs90/benchmark_1000.fasta
OUTPUT=/lustre/isaac24/scratch/mabdelmo/puf_pipeline/embeddings/benchmark_1000_embeddings_lengthaware8.npz

echo "=========================================="
echo "ESM-2 length-aware benchmark"
echo "Job ID: ${SLURM_JOB_ID}"
echo "Node: $(hostname)"
echo "Start: $(date)"
echo "Batch size: 8"
echo "=========================================="

START=$(date +%s)

python src/run_plm.py \
    --fasta "$FASTA" \
    --output "$OUTPUT" \
    --batch-size 8

STATUS=$?

END=$(date +%s)
ELAPSED=$((END - START))

echo
echo "=========================================="
echo "Benchmark finished"
echo "Exit status: $STATUS"
echo "Elapsed seconds: $ELAPSED"
echo "Elapsed minutes: $((ELAPSED / 60))"
echo "End: $(date)"
echo "Output: $OUTPUT"
echo "=========================================="

exit $STATUS
