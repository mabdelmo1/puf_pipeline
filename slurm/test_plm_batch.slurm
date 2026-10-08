#!/bin/bash
#SBATCH --job-name=plm_batch_test
#SBATCH --account=ACF-UTK0011
#SBATCH --partition=campus-gpu
#SBATCH --qos=campus-gpu
#SBATCH --gres=gpu:1
#SBATCH --cpus-per-task=4
#SBATCH --mem=24G
#SBATCH --time=00:20:00
#SBATCH --output=logs/plm_batch_test_%j.out
#SBATCH --error=logs/plm_batch_test_%j.err

export OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK}

cd /nfs/home/mabdelmo/puf_pipeline

source /lustre/isaac24/scratch/mabdelmo/miniconda3/etc/profile.d/conda.sh
conda activate puf_plm

export HF_HOME=/lustre/isaac24/scratch/mabdelmo/puf_pipeline/models/huggingface

python src/run_plm.py \
    --fasta input/multi_protein_test.fasta \
    --output /lustre/isaac24/scratch/mabdelmo/puf_pipeline/embeddings/multi_protein_embeddings_lengthaware.npz \
    --batch-size 4
