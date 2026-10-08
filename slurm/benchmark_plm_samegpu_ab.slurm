#!/bin/bash
#SBATCH --job-name=esm2_ab
#SBATCH --account=ACF-UTK0011
#SBATCH --partition=campus-gpu
#SBATCH --qos=campus-gpu
#SBATCH --gres=gpu:1
#SBATCH --cpus-per-task=4
#SBATCH --mem=24G
#SBATCH --time=00:30:00
#SBATCH --output=logs/plm_samegpu_ab_%j.out
#SBATCH --error=logs/plm_samegpu_ab_%j.err

export OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK}

cd /nfs/home/mabdelmo/puf_pipeline

source /lustre/isaac24/scratch/mabdelmo/miniconda3/etc/profile.d/conda.sh
conda activate puf_plm

export HF_HOME=/lustre/isaac24/scratch/mabdelmo/puf_pipeline/models/huggingface

FASTA=/lustre/isaac24/scratch/mabdelmo/puf_pipeline/databases/plm_reference/mmseqs90/benchmark_1000.fasta

ORIGINAL_OUTPUT=/lustre/isaac24/scratch/mabdelmo/puf_pipeline/embeddings/benchmark_samegpu_original8.npz

LENGTH_OUTPUT=/lustre/isaac24/scratch/mabdelmo/puf_pipeline/embeddings/benchmark_samegpu_lengthaware8.npz


echo "=================================================="
echo "ESM-2 SAME-GPU A/B BENCHMARK"
echo "Job ID: ${SLURM_JOB_ID}"
echo "Node: $(hostname)"
echo "Start: $(date)"
echo "CUDA_VISIBLE_DEVICES: ${CUDA_VISIBLE_DEVICES}"
echo "=================================================="

nvidia-smi --query-gpu=name,memory.total,driver_version \
    --format=csv,noheader

echo
echo "=================================================="
echo "A: ORIGINAL-ORDER BATCHING"
echo "Batch size: 8"
echo "=================================================="

START_A=$(date +%s)

python src/run_plm_original_batch8.py \
    --fasta "$FASTA" \
    --output "$ORIGINAL_OUTPUT" \
    --batch-size 8

STATUS_A=$?

END_A=$(date +%s)
ELAPSED_A=$((END_A - START_A))

echo
echo "Original-order exit status: $STATUS_A"
echo "Original-order elapsed seconds: $ELAPSED_A"


echo
echo "=================================================="
echo "B: LENGTH-AWARE BATCHING"
echo "Batch size: 8"
echo "=================================================="

START_B=$(date +%s)

python src/run_plm.py \
    --fasta "$FASTA" \
    --output "$LENGTH_OUTPUT" \
    --batch-size 8

STATUS_B=$?

END_B=$(date +%s)
ELAPSED_B=$((END_B - START_B))

echo
echo "Length-aware exit status: $STATUS_B"
echo "Length-aware elapsed seconds: $ELAPSED_B"


echo
echo "=================================================="
echo "A/B SUMMARY"
echo "Node: $(hostname)"
echo "Original-order seconds: $ELAPSED_A"
echo "Length-aware seconds: $ELAPSED_B"
echo "Original-order status: $STATUS_A"
echo "Length-aware status: $STATUS_B"
echo "End: $(date)"
echo "=================================================="

if [ "$STATUS_A" -ne 0 ] || [ "$STATUS_B" -ne 0 ]; then
    exit 1
fi

exit 0
