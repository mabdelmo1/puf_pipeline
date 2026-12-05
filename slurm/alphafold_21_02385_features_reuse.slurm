#!/bin/bash
#SBATCH --job-name=af_feat_21_02385
#SBATCH --account=ACF-UTK0011
#SBATCH --partition=campus
#SBATCH --qos=campus
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --time=0-24:00:00
#SBATCH --output=/lustre/isaac24/scratch/mabdelmo/puf_pipeline/af_features_21_02385_%j.out
#SBATCH --error=/lustre/isaac24/scratch/mabdelmo/puf_pipeline/af_features_21_02385_%j.err

module load alphafold/2.0.0

export AF_STAGE=features
export AF_REUSE_MSAS=1
export AF_MMCIF_FALLBACK_DIR="/nfs/home/mabdelmo/puf_pipeline/input/missing_templates"


DATADIR="/lustre/isaac24/examples/data"
ALPHAFOLD_DIR="${DATADIR}/alphafold"

FASTA="/nfs/home/mabdelmo/puf_pipeline/input/21_02385.fasta"

OUTPUT_BASE="/lustre/isaac24/scratch/mabdelmo/puf_pipeline/alphafold_split"

mkdir -p "$OUTPUT_BASE"

singularity exec \
    -B "$DATADIR":/alphafold-data \
    -B "$OUTPUT_BASE":/my-outputs \
    -B "$ALPHAFOLD_DIR":/alphafold-downloads \
    "$ALPHAFOLD_IMAGE" \
    env PYTHONPATH=/app/alphafold \
    python /nfs/home/mabdelmo/puf_pipeline/src/run_alphafold_split.py \
    --fasta_paths="$FASTA" \
    --data_dir=/alphafold-downloads \
    --output_dir=/my-outputs \
    --model_names=model_1 \
    --preset=full_dbs \
    --uniref90_database_path=/alphafold-data/alphafold/uniref90/uniref90.fasta \
    --mgnify_database_path=/alphafold-data/alphafold/mgnify/mgy_clusters_2022_05.fa \
    --uniclust30_database_path=/alphafold-data/alphafold/uniref30/UniRef30_2021_03 \
    --bfd_database_path=/alphafold-data/alphafold/bfd/bfd_metaclust_clu_complete_id30_c90_final_seq.sorted_opt \
    --pdb70_database_path=/alphafold-data/alphafold/pdb70/pdb70 \
    --template_mmcif_dir=/alphafold-data/alphafold/pdb_mmcif/mmcif_files \
    --max_template_date=2020-05-14 \
    --obsolete_pdbs_path=/alphafold-data/alphafold/pdb_mmcif/obsolete.dat
