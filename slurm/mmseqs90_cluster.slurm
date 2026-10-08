#!/bin/bash
#SBATCH --job-name=mmseqs90
#SBATCH --account=ACF-UTK0011
#SBATCH --partition=campus
#SBATCH --qos=campus
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=02:00:00
#SBATCH --output=logs/mmseqs90_%j.out
#SBATCH --error=logs/mmseqs90_%j.err

export OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK}

# Activate MMseqs2 environment
source /lustre/isaac24/scratch/mabdelmo/miniconda3/etc/profile.d/conda.sh
conda activate /lustre/isaac24/scratch/mabdelmo/miniconda3/envs/puf_seq

# Project paths
PROJECT_SCRATCH=/lustre/isaac24/scratch/mabdelmo/puf_pipeline
REFERENCE_DIR=${PROJECT_SCRATCH}/databases/plm_reference
TMP_DIR=${PROJECT_SCRATCH}/tmp/mmseqs90

cd "${REFERENCE_DIR}"

echo "Starting MMseqs2 clustering"
echo "Date: $(date)"
echo "Node: $(hostname)"
echo "MMseqs2 version: $(mmseqs version)"
echo "CPUs: ${SLURM_CPUS_PER_TASK}"

mmseqs easy-linclust \
    microbial_swissprot_le1024.fasta \
    mmseqs90/microbial_swissprot_90 \
    "${TMP_DIR}" \
    --min-seq-id 0.90 \
    -c 0.80 \
    --cov-mode 0 \
    --threads "${SLURM_CPUS_PER_TASK}"

echo "MMseqs2 clustering finished"
echo "Date: $(date)"
