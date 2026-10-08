#!/bin/bash -ue
module load openjdk/17.0.0_35

export OMP_NUM_THREADS=8

INTERPROSCAN=/lustre/isaac24/scratch/mabdelmo/puf_pipeline/software/interproscan-5.78-109.0/interproscan.sh

mkdir -p interpro_temp

echo "======================================"
echo "PUF Pipeline - InterProScan"
echo "Node: $(hostname)"
echo "InterProScan version: 5.78-109.0"
echo "Threads: 8"
echo "Input: multi_protein_test.fasta"
echo "======================================"

$INTERPROSCAN         -i multi_protein_test.fasta         -f TSV         -o interproscan_results.tsv         -goterms         -pa         -cpu 8         -T interpro_temp

echo "======================================"
echo "InterProScan complete"
echo "======================================"
