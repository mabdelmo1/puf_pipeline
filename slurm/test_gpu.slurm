#!/bin/bash
#SBATCH --job-name=puf_gpu_test
#SBATCH --account=ACF-UTK0011
#SBATCH --partition=campus-gpu
#SBATCH --qos=campus-gpu
#SBATCH --gres=gpu:1
#SBATCH --cpus-per-task=2
#SBATCH --mem=4G
#SBATCH --time=00:05:00
#SBATCH --output=logs/gpu_test_%j.out
#SBATCH --error=logs/gpu_test_%j.err
export OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK}
echo "======================================"
echo "PUF Pipeline - GPU Test"
echo "======================================"
echo "Node: $(hostname)"
echo "Date: $(date)"
echo "CUDA_VISIBLE_DEVICES: $CUDA_VISIBLE_DEVICES"
echo

nvidia-smi

echo
echo "======================================"
echo "GPU test complete"
echo "======================================"
