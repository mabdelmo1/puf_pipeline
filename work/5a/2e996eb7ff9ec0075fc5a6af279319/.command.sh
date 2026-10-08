#!/bin/bash -ue
module load anaconda3/2023.09
eval "$(conda shell.bash hook)"
conda activate puf_pipeline

export OMP_NUM_THREADS=4

echo "======================================"
echo "PUF Pipeline - DIAMOND Search"
echo "Node: $(hostname)"
echo "DIAMOND version:"
diamond version
echo "Threads: 4"
echo "Input: multi_protein_test.fasta"
echo "======================================"

diamond blastp         --query multi_protein_test.fasta         --db /lustre/isaac24/scratch/mabdelmo/puf_pipeline/databases/uniprot_sprot         --out diamond_results.tsv         --outfmt 6 qseqid sseqid pident qcovhsp evalue bitscore stitle         --max-target-seqs 10         --very-sensitive         --threads 4

echo "======================================"
echo "DIAMOND search complete"
echo "======================================"
