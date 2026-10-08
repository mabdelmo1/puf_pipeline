#!/bin/bash -ue
module load anaconda3/2023.09

echo "======================================"
echo "PUF Pipeline - Homology Summary"
echo "Node: $(hostname)"
echo "Input FASTA: multi_protein_test.fasta"
echo "DIAMOND results: diamond_results.tsv"
echo "======================================"

~/.conda/envs/puf_pipeline/bin/python         /nfs/home/mabdelmo/puf_pipeline/src/run_homology.py         --fasta multi_protein_test.fasta         --diamond diamond_results.tsv         --output homology_summary.tsv

echo "======================================"
echo "Homology summary complete"
echo "======================================"
