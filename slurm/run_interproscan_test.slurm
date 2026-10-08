#!/bin/bash
#SBATCH --job-name=interpro_test
#SBATCH --account=ACF-UTK0011
#SBATCH --partition=campus
#SBATCH --qos=campus
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=20G
#SBATCH --time=02:00:00
#SBATCH --output=logs/interpro_test_%j.out
#SBATCH --error=logs/interpro_test_%j.err

module load openjdk/17.0.0_35

export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK

INTERPROSCAN=/lustre/isaac24/scratch/mabdelmo/puf_pipeline/software/interproscan-5.78-109.0/interproscan.sh

echo "======================================"
echo "InterProScan test"
echo "Job ID: $SLURM_JOB_ID"
echo "Node: $(hostname)"
echo "Start: $(date)"
echo "Java:"
java -version
echo "Threads: $SLURM_CPUS_PER_TASK"
echo "======================================"

"$INTERPROSCAN" \
    -i input/multi_protein_test.fasta \
    -f TSV \
    -o results/interproscan_test.tsv \
    -goterms \
    -pa \
    -cpu "$SLURM_CPUS_PER_TASK"

echo "======================================"
echo "Finished: $(date)"
echo "======================================"
