#!/bin/bash
#SBATCH --job-name=esm2_bench1000
#SBATCH --account=ACF-UTK0011
#SBATCH --partition=campus-gpu
#SBATCH --qos=campus-gpu
#SBATCH --gres=gpu:1
#SBATCH --cpus-per-task=4
#SBATCH --mem=24G
#SBATCH --time=02:00:00
#SBATCH --output=logs/esm2_bench1000_%j.out
#SBATCH --error=logs/esm2_bench1000_%j.err

export OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK}

cd /nfs/home/mabdelmo/puf_pipeline

source /lustre/isaac24/scratch/mabdelmo/miniconda3/etc/profile.d/conda.sh
conda activate puf_plm

export HF_HOME=/lustre/isaac24/scratch/mabdelmo/puf_pipeline/models/huggingface

INPUT=/lustre/isaac24/scratch/mabdelmo/puf_pipeline/databases/plm_reference/mmseqs90/benchmark_1000.fasta
OUTPUT=/lustre/isaac24/scratch/mabdelmo/puf_pipeline/embeddings/benchmark_1000_embeddings_batch8.npz

echo "=========================================="
echo "ESM-2 benchmark: 1000 proteins"
echo "=========================================="
echo "Start: $(date)"
echo "Node: $(hostname)"
echo "GPU:"
nvidia-smi --query-gpu=name,memory.total --format=csv,noheader
echo

START=$(date +%s)

python src/run_plm.py \
    --fasta "${INPUT}" \
    --output "${OUTPUT}" \
    --batch-size 8

STATUS=$?

END=$(date +%s)
ELAPSED=$((END - START))

echo
echo "=========================================="
echo "Benchmark finished"
echo "Exit status: ${STATUS}"
echo "End: $(date)"
echo "Elapsed seconds: ${ELAPSED}"
echo "Elapsed minutes: $((ELAPSED / 60))"
echo "Output:"
ls -lh "${OUTPUT}"
echo "=========================================="

exit ${STATUS}
