#!/bin/bash
#SBATCH --job-name=plm_search
#SBATCH --account=ACF-UTK0011
#SBATCH --partition=campus
#SBATCH --qos=campus
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --time=00:30:00
#SBATCH --output=logs/plm_search_%j.out
#SBATCH --error=logs/plm_search_%j.err

set -euo pipefail

cd /nfs/home/mabdelmo/puf_pipeline

source /lustre/isaac24/scratch/mabdelmo/miniconda3/etc/profile.d/conda.sh
conda activate puf_plm

export OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK}

QUERY="/lustre/isaac24/scratch/mabdelmo/puf_pipeline/embeddings/queries/05_06619_embeddings.npz"

REFERENCE="/lustre/isaac24/scratch/mabdelmo/puf_pipeline/embeddings/plm_reference_chunks"

OUTPUT="results/05_06619_plm_neighbors.tsv"

echo "PLM nearest-neighbor search"
echo "Query: $QUERY"
echo "Reference: $REFERENCE"
echo "Output: $OUTPUT"
echo "Node: $(hostname)"
echo "Start: $(date)"
echo

python src/run_plm_search.py \
    --query "$QUERY" \
    --reference-dir "$REFERENCE" \
    --output "$OUTPUT" \
    --top-k 20

echo
echo "Finish: $(date)"
