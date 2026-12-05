#!/bin/bash
#SBATCH --job-name=af_pred_08_01201
#SBATCH --account=ACF-UTK0011
#SBATCH --partition=campus-gpu
#SBATCH --qos=campus-gpu
#SBATCH --gpus=1
#SBATCH --cpus-per-gpu=8
#SBATCH --mem=32G
#SBATCH --time=0-04:00:00
#SBATCH --output=/lustre/isaac24/scratch/mabdelmo/puf_pipeline/af_predict_08_01201_%j.out
#SBATCH --error=/lustre/isaac24/scratch/mabdelmo/puf_pipeline/af_predict_08_01201_%j.err

module load alphafold/2.0.0

export OMP_NUM_THREADS=${SLURM_CPUS_PER_GPU:-8}
export AF_STAGE=predict

DATADIR="/lustre/isaac24/examples/data"
ALPHAFOLD_DIR="${DATADIR}/alphafold"

FASTA="/nfs/home/mabdelmo/puf_pipeline/input/08_01201.fasta"

OUTPUT_DIR="/lustre/isaac24/scratch/mabdelmo/puf_pipeline/alphafold_split"

singularity exec \
    --pwd /app/alphafold \
    --nv \
    -B "$DATADIR":/alphafold-data \
    -B "$OUTPUT_DIR":/my-outputs \
    -B "$ALPHAFOLD_DIR":/alphafold-downloads \
    "$ALPHAFOLD_IMAGE" \
    env \
        AF_STAGE=predict \
        PYTHONPATH=/app/alphafold \
    python /nfs/home/mabdelmo/puf_pipeline/src/run_alphafold_split.py \
    --fasta_paths="$FASTA" \
    --data_dir=/alphafold-downloads \
    --output_dir=/my-outputs \
    --model_names=model_1 \
    --uniref90_database_path=/alphafold-data/alphafold/uniref90/uniref90.fasta \
    --mgnify_database_path=/alphafold-data/alphafold/mgnify/mgy_clusters_2022_05.fa \
    --uniclust30_database_path=/alphafold-data/alphafold/uniref30/UniRef30_2021_03 \
    --bfd_database_path=/alphafold-data/alphafold/bfd/bfd_metaclust_clu_complete_id30_c90_final_seq.sorted_opt \
    --pdb70_database_path=/alphafold-data/alphafold/pdb70/pdb70 \
    --template_mmcif_dir=/alphafold-data/alphafold/pdb_mmcif/mmcif_files \
    --max_template_date=2020-05-14 \
    --obsolete_pdbs_path=/alphafold-data/alphafold/pdb_mmcif/obsolete.dat
