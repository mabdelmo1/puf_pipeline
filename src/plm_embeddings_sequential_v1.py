from pathlib import Path
from typing import List, Tuple

import numpy as np
import torch
from transformers import AutoTokenizer, EsmModel


MODEL_NAME = "facebook/esm2_t33_650M_UR50D"


def read_fasta(fasta_path: str) -> List[Tuple[str, str]]:
    """
    Read a protein FASTA file.

    Returns:
        List of (protein_id, sequence) tuples.
    """
    proteins = []

    protein_id = None
    sequence_parts = []

    with open(fasta_path, "r") as handle:
        for line in handle:
            line = line.strip()

            if not line:
                continue

            if line.startswith(">"):
                if protein_id is not None:
                    proteins.append(
                        (protein_id, "".join(sequence_parts))
                    )

                protein_id = line[1:].split()[0]
                sequence_parts = []

            else:
                sequence_parts.append(line)

    if protein_id is not None:
        proteins.append(
            (protein_id, "".join(sequence_parts))
        )

    return proteins


def load_esm2(device: torch.device):
    """
    Load the ESM-2 tokenizer and model.
    """
    print(f"Loading model: {MODEL_NAME}")

    tokenizer = AutoTokenizer.from_pretrained(MODEL_NAME)

    model = EsmModel.from_pretrained(MODEL_NAME)

    model = model.to(device)
    model.eval()

    return tokenizer, model


def embed_protein(
    sequence: str,
    tokenizer,
    model,
    device: torch.device,
) -> np.ndarray:
    """
    Generate a mean-pooled ESM-2 embedding for one protein.

    Returns:
        NumPy array with shape (1280,)
    """

    inputs = tokenizer(
        sequence,
        return_tensors="pt",
        add_special_tokens=True,
    )

    inputs = {
        key: value.to(device)
        for key, value in inputs.items()
    }

    with torch.no_grad():
        outputs = model(**inputs)

    # Shape:
    # [batch_size, tokens, embedding_dimension]
    token_embeddings = outputs.last_hidden_state

    # Remove beginning and ending special tokens.
    residue_embeddings = token_embeddings[:, 1:-1, :]

    # Mean across residues.
    protein_embedding = residue_embeddings.mean(dim=1)

    # Move back to CPU and convert to NumPy.
    return protein_embedding.squeeze(0).cpu().numpy()


def generate_embeddings(
    fasta_path: str,
    output_path: str,
):
    """
    Generate ESM-2 embeddings for every protein in a FASTA file
    and save them as a compressed NumPy archive.
    """

    proteins = read_fasta(fasta_path)

    print(f"Proteins found: {len(proteins)}")

    if not proteins:
        raise ValueError("No proteins were found in the FASTA file.")

    device = torch.device(
        "cuda" if torch.cuda.is_available() else "cpu"
    )

    print(f"Device: {device}")

    tokenizer, model = load_esm2(device)

    protein_ids = []
    embeddings = []

    for protein_id, sequence in proteins:

        print(
            f"Embedding {protein_id} "
            f"(length={len(sequence)})"
        )

        embedding = embed_protein(
            sequence,
            tokenizer,
            model,
            device,
        )

        protein_ids.append(protein_id)
        embeddings.append(embedding)

    embedding_matrix = np.stack(embeddings)

    output_path = Path(output_path)
    output_path.parent.mkdir(
        parents=True,
        exist_ok=True,
    )

    np.savez_compressed(
        output_path,
        protein_ids=np.array(protein_ids),
        embeddings=embedding_matrix,
        model_name=MODEL_NAME,
    )

    print()
    print("Embedding generation complete.")
    print(f"Output: {output_path}")
    print(
        f"Embedding matrix shape: "
        f"{embedding_matrix.shape}"
    )
