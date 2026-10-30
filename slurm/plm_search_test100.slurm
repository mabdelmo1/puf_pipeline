#!/bin/bash
#SBATCH --job-name=plm_search100
#SBATCH --account=ACF-UTK0011
#SBATCH --partition=campus
#SBATCH --qos=campus
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=01:00:00
#SBATCH --output=logs/plm_search100_%j.out
#SBATCH --error=logs/plm_search100_%j.err

set -euo pipefail

export OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK}
export OPENBLAS_NUM_THREADS=${SLURM_CPUS_PER_TASK}
export MKL_NUM_THREADS=${SLURM_CPUS_PER_TASK}

cd /nfs/home/mabdelmo/puf_pipeline

source /lustre/isaac24/scratch/mabdelmo/miniconda3/etc/profile.d/conda.sh
conda activate /lustre/isaac24/scratch/mabdelmo/miniconda3/envs/puf_plm

python src/run_plm_search.py \
    --query /lustre/isaac24/scratch/mabdelmo/puf_pipeline/embeddings/campi_esm2_search_test100.npz \
    --reference-dir /lustre/isaac24/scratch/mabdelmo/puf_pipeline/embeddings/plm_reference_chunks \
    --output results/campi_plm_neighbors_test100.tsv \
    --top-k 20
