#!/bin/bash
#SBATCH --job-name=pytorch_gpu_test
#SBATCH --account=ACF-UTK0011
#SBATCH --partition=campus-gpu
#SBATCH --qos=campus-gpu
#SBATCH --gres=gpu:1
#SBATCH --cpus-per-task=2
#SBATCH --mem=4G
#SBATCH --time=00:05:00
#SBATCH --output=logs/pytorch_gpu_%j.out
#SBATCH --error=logs/pytorch_gpu_%j.err

export OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK}

source /lustre/isaac24/scratch/mabdelmo/miniconda3/etc/profile.d/conda.sh
conda activate puf_plm

echo "======================================"
echo "PyTorch GPU Test"
echo "Node: $(hostname)"
echo "======================================"

which python

python <<'PY'
import torch

print("PyTorch version:", torch.__version__)
print("PyTorch CUDA version:", torch.version.cuda)
print("CUDA available:", torch.cuda.is_available())

if torch.cuda.is_available():
    print("GPU count:", torch.cuda.device_count())
    print("GPU name:", torch.cuda.get_device_name(0))

    device = torch.device("cuda")

    a = torch.tensor([1.0, 2.0, 3.0], device=device)
    b = torch.tensor([4.0, 5.0, 6.0], device=device)
    c = a + b

    print("Tensor device:", c.device)
    print("GPU calculation:", c)

print("======================================")
PY
