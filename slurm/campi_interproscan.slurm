#!/bin/bash
#SBATCH --job-name=campi_interpro
#SBATCH --account=ACF-UTK0011
#SBATCH --partition=campus
#SBATCH --qos=campus
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=12:00:00
#SBATCH --output=logs/campi_interpro_%j.out
#SBATCH --error=logs/campi_interpro_%j.err

set -euo pipefail

cd /nfs/home/mabdelmo/puf_pipeline

module load openjdk/17.0.0_35

export OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK}

INTERPROSCAN=/lustre/isaac24/scratch/mabdelmo/puf_pipeline/software/interproscan-5.78-109.0/interproscan.sh

INPUT=results/campi_detected_unambiguous.fasta
OUTPUT=results/campi_interproscan.tsv
TEMP=/lustre/isaac24/scratch/mabdelmo/puf_pipeline/tmp/campi_interpro_${SLURM_JOB_ID}

mkdir -p "$TEMP"

echo "======================================"
echo "CAMPI InterProScan"
echo "Job ID: $SLURM_JOB_ID"
echo "Node: $(hostname)"
echo "Start: $(date)"
echo "Input: $INPUT"
echo "Output: $OUTPUT"
echo "Threads: $SLURM_CPUS_PER_TASK"
echo "Temporary directory: $TEMP"
echo
echo "Java:"
java -version
echo "======================================"

"$INTERPROSCAN" \
    -i "$INPUT" \
    -f TSV \
    -o "$OUTPUT" \
    -goterms \
    -pa \
    -cpu "$SLURM_CPUS_PER_TASK" \
    -T "$TEMP"

echo
echo "======================================"
echo "InterProScan complete"
echo "Finished: $(date)"
echo "Output: $OUTPUT"
echo "======================================"
