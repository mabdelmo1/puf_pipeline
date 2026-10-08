#!/bin/bash
#SBATCH --job-name=plm_posctrl
#SBATCH --account=ACF-UTK0011
#SBATCH --partition=campus-gpu
#SBATCH --qos=campus-gpu
#SBATCH --gres=gpu:1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=00:20:00
#SBATCH --output=logs/plm_posctrl_%j.out
#SBATCH --error=logs/plm_posctrl_%j.err

set -euo pipefail

cd /nfs/home/mabdelmo/puf_pipeline

source /lustre/isaac24/scratch/mabdelmo/miniconda3/etc/profile.d/conda.sh
conda activate puf_plm

export HF_HOME=/lustre/isaac24/scratch/mabdelmo/puf_pipeline/models/huggingface
export OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK}

INPUT="input/positive_control_05_06619.fasta"

OUTPUT="/lustre/isaac24/scratch/mabdelmo/puf_pipeline/embeddings/queries/05_06619_embeddings.npz"

echo "Input: $INPUT"
echo "Output: $OUTPUT"
echo "Node: $(hostname)"
echo "Start: $(date)"

python src/run_plm.py \
    --fasta "$INPUT" \
    --output "$OUTPUT" \
    --batch-size 8

echo "Finish: $(date)"
