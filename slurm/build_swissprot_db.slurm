#!/bin/bash
#SBATCH --job-name=diamond_makedb
#SBATCH --account=ACF-UTK0011
#SBATCH --partition=campus
#SBATCH --qos=campus
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --time=01:00:00
#SBATCH --output=logs/diamond_makedb_%j.out
#SBATCH --error=logs/diamond_makedb_%j.err

export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK
# Load the software environment
module load anaconda3/2023.09
eval "$(conda shell.bash hook)"
conda activate puf_pipeline

# Load pipeline paths
source config/paths.env

echo "======================================"
echo "Building Swiss-Prot DIAMOND database"
echo "Job ID: $SLURM_JOB_ID"
echo "Node: $(hostname)"
echo "Start: $(date)"
echo "DIAMOND: $(diamond version)"
echo "Input: $DATABASE_DIR/uniprot_sprot.fasta.gz"
echo "======================================"

diamond makedb \
    --in "$DATABASE_DIR/uniprot_sprot.fasta.gz" \
    --db "$DATABASE_DIR/uniprot_sprot"

echo "======================================"
echo "Finished: $(date)"
echo "======================================"