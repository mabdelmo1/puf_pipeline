#!/bin/bash
#SBATCH --job-name=diamond_test
#SBATCH --account=ACF-UTK0011
#SBATCH --partition=campus
#SBATCH --qos=campus
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --time=00:30:00
#SBATCH --output=logs/diamond_test_%j.out
#SBATCH --error=logs/diamond_test_%j.err

# Load software environment
module load anaconda3/2023.09
eval "$(conda shell.bash hook)"
conda activate puf_pipeline

# Load pipeline paths
source config/paths.env

# Make software respect the CPUs allocated by Slurm
export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK

echo "======================================"
echo "DIAMOND positive-control search"
echo "Job ID: $SLURM_JOB_ID"
echo "Node: $(hostname)"
echo "Start: $(date)"
echo "DIAMOND: $(diamond version)"
echo "Threads: $SLURM_CPUS_PER_TASK"
echo "======================================"

diamond blastp \
    --query input/multi_protein_test.fasta \
    --db "$DATABASE_DIR/uniprot_sprot" \
    --out results/multi_protein_diamond.tsv \
    --outfmt 6 qseqid sseqid pident qcovhsp evalue bitscore stitle \
    --max-target-seqs 10 \
    --very-sensitive \
    --threads "$SLURM_CPUS_PER_TASK"

echo "======================================"
echo "Finished: $(date)"
echo "======================================"