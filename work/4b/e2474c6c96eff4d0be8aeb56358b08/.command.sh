#!/bin/bash -ue
module load anaconda3/2023.09

echo "======================================"
echo "PUF Pipeline - Domain Summary"
echo "Node: $(hostname)"
echo "Input FASTA: multi_protein_test.fasta"
echo "InterProScan results: interproscan_results.tsv"
echo "======================================"

~/.conda/envs/puf_pipeline/bin/python         /nfs/home/mabdelmo/puf_pipeline/src/run_domains.py         --fasta multi_protein_test.fasta         --interpro interproscan_results.tsv         --output domain_summary.tsv

echo "======================================"
echo "Domain summary complete"
echo "======================================"
