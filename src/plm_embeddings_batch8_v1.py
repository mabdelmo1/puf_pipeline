from pathlib import Path
from typing import List, Tuple

import numpy as np
import torch
from transformers import AutoTokenizer, EsmModel


MODEL_NAME = "facebook/esm2_t33_650M_UR50D"


def read_fasta(fasta_path: str) -> List[Tuple[str, str]]:
    """
    Read a FASTA file and return a list of:
        (protein_id, sequence)
    """
    records = []

    protein_id = None
    sequence_parts = []

    with open(fasta_path, "r") as handle:
        for line in handle:
            line = line.strip()

            if not line:
                continue

            if line.startswith(">"):
                if protein_id is not None:
                    records.append(
                        (protein_id, "".join(sequence_parts))
                    )

                protein_id = line[1:].split()[0]
                sequence_parts = []

            else:
                sequence_parts.append(line)

    if protein_id is not None:
        records.append(
            (protein_id, "".join(sequence_parts))
        )

    return records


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


def embed_batch(
    sequences: List[str],
    tokenizer,
    model,
    device: torch.device,
) -> np.ndarray:
    """
    Generate one mean-pooled ESM-2 embedding for each protein
    in a batch.

    Padding tokens and special tokens are excluded from pooling.

    Returns
    -------
    np.ndarray
        Shape: (batch_size, embedding_dimension)
    """

    encoded = tokenizer(
        sequences,
        return_tensors="pt",
        padding=True,
        truncation=False,
    )

    input_ids = encoded["input_ids"].to(device)
    attention_mask = encoded["attention_mask"].to(device)

    with torch.inference_mode():
        outputs = model(
            input_ids=input_ids,
            attention_mask=attention_mask,
        )

    hidden_states = outputs.last_hidden_state

    batch_embeddings = []

    for i in range(len(sequences)):
        # Number of real tokens including ESM special tokens.
        token_count = int(attention_mask[i].sum().item())

        # ESM adds one special token at the beginning and one
        # at the end. Keep only amino-acid residue embeddings.
        residue_embeddings = hidden_states[
            i,
            1 : token_count - 1,
            :
        ]

        protein_embedding = residue_embeddings.mean(dim=0)

        batch_embeddings.append(
            protein_embedding.detach().cpu().numpy()
        )

    return np.stack(batch_embeddings).astype(np.float32)


def generate_embeddings(
    fasta_path: str,
    output_path: str,
    batch_size: int = 4,
):
    """
    Generate mean-pooled ESM-2 embeddings for all proteins
    in a FASTA file using batched GPU inference.
    """

    proteins = read_fasta(fasta_path)

    if not proteins:
        raise ValueError(f"No proteins found in FASTA: {fasta_path}")

    print(f"Proteins found: {len(proteins)}")
    print(f"Batch size: {batch_size}")

    device = torch.device(
        "cuda" if torch.cuda.is_available() else "cpu"
    )

    print(f"Device: {device}")

    tokenizer, model = load_esm2(device)

    protein_ids = []
    all_embeddings = []

    total_proteins = len(proteins)

    for start in range(0, total_proteins, batch_size):
        batch = proteins[start : start + batch_size]

        batch_ids = [protein_id for protein_id, _ in batch]
        batch_sequences = [sequence for _, sequence in batch]

        batch_number = start // batch_size + 1
        total_batches = (
            total_proteins + batch_size - 1
        ) // batch_size

        lengths = [len(sequence) for sequence in batch_sequences]

        print(
            f"Batch {batch_number}/{total_batches}: "
            f"{len(batch)} proteins "
            f"(length range={min(lengths)}-{max(lengths)})"
        )

        embeddings = embed_batch(
            sequences=batch_sequences,
            tokenizer=tokenizer,
            model=model,
            device=device,
        )

        protein_ids.extend(batch_ids)
        all_embeddings.append(embeddings)

    embedding_matrix = np.vstack(all_embeddings).astype(
        np.float32
    )

    output_path = Path(output_path)
    output_path.parent.mkdir(
        parents=True,
        exist_ok=True,
    )

    np.savez_compressed(
        output_path,
        protein_ids=np.array(protein_ids),
        embeddings=embedding_matrix,
        model_name=np.array(MODEL_NAME),
        batch_size=np.array(batch_size),
    )

    print()
    print("Embedding generation complete.")
    print(f"Output: {output_path}")
    print(
        f"Embedding matrix shape: "
        f"{embedding_matrix.shape}"
    )
