#!/bin/bash
#SBATCH --job-name=campi_diamond
#SBATCH --account=ACF-UTK0011
#SBATCH --partition=campus
#SBATCH --qos=campus
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=02:00:00
#SBATCH --output=logs/campi_diamond_%j.out
#SBATCH --error=logs/campi_diamond_%j.err

set -euo pipefail

cd /nfs/home/mabdelmo/puf_pipeline

source config/paths.env

DIAMOND=/nfs/home/mabdelmo/.conda/envs/puf_pipeline/bin/diamond

QUERY=results/campi_detected_unambiguous.fasta
DB=/lustre/isaac24/scratch/mabdelmo/puf_pipeline/databases/uniprot_sprot.dmnd
OUT=results/campi_diamond_hits.tsv

export OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK}

echo "Starting CAMPI DIAMOND search"
echo "Query: $QUERY"
echo "Database: $DB"
echo "CPUs: ${SLURM_CPUS_PER_TASK}"
echo

$DIAMOND blastp \
    --query "$QUERY" \
    --db "$DB" \
    --out "$OUT" \
    --threads "${SLURM_CPUS_PER_TASK}" \
    --max-target-seqs 20 \
    --evalue 1e-3 \
    --outfmt 6 \
        qseqid \
        sseqid \
        pident \
        length \
        qlen \
        slen \
        qstart \
        qend \
        sstart \
        send \
        evalue \
        bitscore \
        stitle

echo
echo "DIAMOND search complete."
echo "Output: $OUT"
