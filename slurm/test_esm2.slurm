#!/bin/bash
#SBATCH --job-name=esm2_test
#SBATCH --account=ACF-UTK0011
#SBATCH --partition=campus-gpu
#SBATCH --qos=campus-gpu
#SBATCH --gres=gpu:1
#SBATCH --cpus-per-task=2
#SBATCH --mem=12G
#SBATCH --time=00:20:00
#SBATCH --output=logs/esm2_test_%j.out
#SBATCH --error=logs/esm2_test_%j.err

export OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK}

# Activate our PLM environment
source /lustre/isaac24/scratch/mabdelmo/miniconda3/etc/profile.d/conda.sh
conda activate puf_plm

# Store Hugging Face models in project scratch
export HF_HOME=/lustre/isaac24/scratch/mabdelmo/puf_pipeline/models/huggingface

echo "======================================"
echo "ESM-2 GPU Test"
echo "Node: $(hostname)"
echo "======================================"

python <<'PY'
import torch
from transformers import AutoTokenizer, EsmModel

model_name = "facebook/esm2_t33_650M_UR50D"

sequence = (
    "ADSQLGLFATPEAIAAAKQNSVSKGVLAGEEMGRVFAWMRPNDLVWNYWNNYLLGKAPPAF"
    "DILYWNNDATRLPARMHGQLLDIFTGNLFSKPRALTVLGTPIDLSVDVKCDTYVWAGMTDHI"
    "TPWKGVYNTARIFGGETRFVLSSAGHIQSLINPPGNPKAKFFLNPTLPADADAWLANAQAEK"
    "DSWWGNWSKWLAERSGERRTAPASVGSVGHPAGVKAPGTYVLEA"
)

print("Protein: 05_06619")
print("Sequence length:", len(sequence))
print("Model:", model_name)

print("\nLoading tokenizer...")
tokenizer = AutoTokenizer.from_pretrained(model_name)

print("Loading model...")
model = EsmModel.from_pretrained(model_name)

device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
model = model.to(device)
model.eval()

print("Device:", device)

inputs = tokenizer(
    sequence,
    return_tensors="pt",
    add_special_tokens=True
)

inputs = {k: v.to(device) for k, v in inputs.items()}

print("Tokenized shape:", inputs["input_ids"].shape)

with torch.no_grad():
    outputs = model(**inputs)

embeddings = outputs.last_hidden_state

print("Raw embedding shape:", embeddings.shape)

# Remove the special beginning/end tokens.
residue_embeddings = embeddings[:, 1:-1, :]

print("Residue embedding shape:", residue_embeddings.shape)

# Mean-pool across residues to create one representation for the protein.
protein_embedding = residue_embeddings.mean(dim=1)

print("Protein embedding shape:", protein_embedding.shape)
print("Embedding dimension:", protein_embedding.shape[-1])

print("\nGPU:", torch.cuda.get_device_name(0))
print("Test completed successfully.")
PY
