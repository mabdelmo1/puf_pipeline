#!/bin/bash
#SBATCH --job-name=esm2_remaining
#SBATCH --account=ACF-UTK0011
#SBATCH --partition=campus-gpu
#SBATCH --qos=campus-gpu
#SBATCH --gres=gpu:1
#SBATCH --cpus-per-task=4
#SBATCH --mem=24G
#SBATCH --time=08:00:00
#SBATCH --output=logs/esm2_remaining_%j.out
#SBATCH --error=logs/esm2_remaining_%j.err

export OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK}

cd /nfs/home/mabdelmo/puf_pipeline || exit 1

source /lustre/isaac24/scratch/mabdelmo/miniconda3/etc/profile.d/conda.sh
conda activate puf_plm

export HF_HOME=/lustre/isaac24/scratch/mabdelmo/puf_pipeline/models/huggingface

CHUNK_DIR="/lustre/isaac24/scratch/mabdelmo/puf_pipeline/databases/plm_reference/chunks"
OUTPUT_DIR="/lustre/isaac24/scratch/mabdelmo/puf_pipeline/embeddings/plm_reference_chunks"

echo "========================================"
echo "PLM reference embedding run"
echo "Job ID: ${SLURM_JOB_ID}"
echo "Node: $(hostname)"
echo "Started: $(date)"
echo "========================================"

nvidia-smi --query-gpu=name,memory.total --format=csv,noheader

for i in $(seq 13 39)
do
    CHUNK=$(printf "%03d" "$i")

    INPUT="${CHUNK_DIR}/chunk_${CHUNK}.fasta"
    OUTPUT="${OUTPUT_DIR}/chunk_${CHUNK}_embeddings.npz"

    echo
    echo "========================================"
    echo "Processing chunk ${CHUNK}"
    echo "Started: $(date)"
    echo "========================================"

    if [[ ! -s "$INPUT" ]]; then
        echo "ERROR: Input file missing: $INPUT"
        exit 1
    fi

    if [[ -s "$OUTPUT" ]]; then
        echo "Output already exists:"
        echo "$OUTPUT"
        echo "Skipping chunk ${CHUNK}."
        continue
    fi

    START_TIME=$(date +%s)

    python src/run_plm.py \
        --fasta "$INPUT" \
        --output "$OUTPUT" \
        --batch-size 8

    STATUS=$?

    END_TIME=$(date +%s)
    ELAPSED=$((END_TIME - START_TIME))

    echo "Chunk ${CHUNK} exit status: ${STATUS}"
    echo "Chunk ${CHUNK} elapsed seconds: ${ELAPSED}"

    if [[ $STATUS -ne 0 ]]; then
        echo "ERROR: Chunk ${CHUNK} failed."
        exit $STATUS
    fi

    if [[ ! -s "$OUTPUT" ]]; then
        echo "ERROR: Expected output was not created."
        exit 1
    fi

    echo "Chunk ${CHUNK} completed successfully."
done

echo
echo "========================================"
echo "ALL REQUESTED CHUNKS COMPLETED"
echo "Finished: $(date)"
echo "========================================"
