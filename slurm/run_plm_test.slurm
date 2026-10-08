#!/bin/bash
#SBATCH --job-name=plm_test
#SBATCH --account=ACF-UTK0011
#SBATCH --partition=campus-gpu
#SBATCH --qos=campus-gpu
#SBATCH --gres=gpu:1
#SBATCH --cpus-per-task=2
#SBATCH --mem=12G
#SBATCH --time=00:20:00
#SBATCH --output=logs/plm_test_%j.out
#SBATCH --error=logs/plm_test_%j.err

export OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK}

# Activate PLM environment
source /lustre/isaac24/scratch/mabdelmo/miniconda3/etc/profile.d/conda.sh
conda activate puf_plm

# Project paths
cd /nfs/home/mabdelmo/puf_pipeline
source config/paths.env

# Hugging Face cache in scratch
export HF_HOME=$MODEL_DIR/huggingface

echo "======================================"
echo "PUF Pipeline - ESM-2 Embedding Test"
echo "======================================"
echo "Node: $(hostname)"
echo "GPU: $CUDA_VISIBLE_DEVICES"
echo "Input: input/multi_protein_test.fasta"
echo "Output: $EMBEDDING_DIR/multi_protein_embeddings.npz"
echo

python src/run_plm.py \
    --fasta input/multi_protein_test.fasta \
    --output "$EMBEDDING_DIR/multi_protein_embeddings.npz"

echo
echo "======================================"
echo "PLM embedding test complete"
echo "======================================"
