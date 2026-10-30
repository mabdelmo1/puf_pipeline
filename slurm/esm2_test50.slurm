#!/bin/bash
#SBATCH --job-name=esm2_test50
#SBATCH --account=ACF-UTK0011
#SBATCH --partition=campus-gpu
#SBATCH --qos=campus-gpu
#SBATCH --gres=gpu:1
#SBATCH --cpus-per-task=8
#SBATCH --mem=30G
#SBATCH --time=00:30:00
#SBATCH --output=logs/esm2_test50_%j.out
#SBATCH --error=logs/esm2_test50_%j.err

set -euo pipefail

export OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK}

cd /nfs/home/mabdelmo/puf_pipeline

source /lustre/isaac24/scratch/mabdelmo/miniconda3/etc/profile.d/conda.sh
conda activate /lustre/isaac24/scratch/mabdelmo/miniconda3/envs/puf_plm

python src/run_plm_embeddings.py \
    --fasta results/campi_esm2_test50.fasta \
    --output /lustre/isaac24/scratch/mabdelmo/puf_pipeline/embeddings/campi_esm2_test50.npz \
    --batch-size 2
