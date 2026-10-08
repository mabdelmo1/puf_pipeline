from pathlib import Path
from typing import List, Tuple

import numpy as np
import torch
from transformers import AutoTokenizer, EsmModel


MODEL_NAME = "facebook/esm2_t33_650M_UR50D"


def read_fasta(fasta_path: str) -> List[Tuple[str, str]]:
    """
    Read a protein FASTA file.

    Returns
    -------
    List[Tuple[str, str]]
        A list of (protein_id, sequence) tuples in the original
        FASTA order.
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
    sequences,
    tokenizer,
    model,
    device,
):
    """
    Generate one mean-pooled ESM-2 embedding per protein.

    Padding tokens and the beginning/end special tokens are excluded
    from the mean pooling.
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

        # Number of real tokens for this sequence.
        # This includes the beginning and end special tokens,
        # but excludes padding.
        token_count = int(
            attention_mask[i].sum().item()
        )

        # Remove the beginning and end special tokens.
        # Padding is already excluded because token_count marks
        # the end of the real sequence.
        residue_embeddings = hidden_states[
            i,
            1 : token_count - 1,
            :
        ]

        # Mean pooling across amino-acid residues.
        protein_embedding = residue_embeddings.mean(dim=0)

        batch_embeddings.append(
            protein_embedding.detach().cpu().numpy()
        )

    return np.stack(batch_embeddings).astype(np.float32)


def generate_embeddings(
    fasta_path: str,
    output_path: str,
    batch_size: int = 8,
):
    """
    Generate ESM-2 protein embeddings using length-aware batching.

    Proteins are temporarily sorted by sequence length so that proteins
    of similar lengths are processed together. This reduces unnecessary
    padding during GPU inference.

    After inference, embeddings are restored to the original FASTA
    order before being saved.
    """

    proteins = read_fasta(fasta_path)

    if not proteins:
        raise ValueError(
            f"No proteins found in FASTA: {fasta_path}"
        )

    print(f"Proteins found: {len(proteins)}")
    print(f"Batch size: {batch_size}")
    print("Batching strategy: length-aware")

    device = torch.device(
        "cuda" if torch.cuda.is_available() else "cpu"
    )

    print(f"Device: {device}")

    tokenizer, model = load_esm2(device)

    # ---------------------------------------------------------
    # Attach the original FASTA position to every protein.
    #
    # Example:
    # (original_index, protein_id, sequence)
    # ---------------------------------------------------------

    indexed_proteins = [
        (index, protein_id, sequence)
        for index, (protein_id, sequence)
        in enumerate(proteins)
    ]

    # ---------------------------------------------------------
    # Sort proteins by sequence length for efficient batching.
    #
    # This is ONLY the processing order.
    # It will not become the final output order.
    # ---------------------------------------------------------

    sorted_proteins = sorted(
        indexed_proteins,
        key=lambda record: len(record[2]),
    )

    total_proteins = len(sorted_proteins)

    total_batches = (
        total_proteins + batch_size - 1
    ) // batch_size

    # ---------------------------------------------------------
    # Preallocate the final embedding matrix.
    #
    # Each embedding will be inserted into its original FASTA
    # position using original_index.
    # ---------------------------------------------------------

    final_embeddings = np.empty(
        (total_proteins, 1280),
        dtype=np.float32,
    )

    # Preserve protein IDs in original FASTA order.
    protein_ids = [
        protein_id
        for protein_id, _ in proteins
    ]

    # ---------------------------------------------------------
    # Process similar-length proteins together.
    # ---------------------------------------------------------

    for start in range(
        0,
        total_proteins,
        batch_size,
    ):

        batch = sorted_proteins[
            start : start + batch_size
        ]

        original_indices = [
            record[0]
            for record in batch
        ]

        batch_ids = [
            record[1]
            for record in batch
        ]

        batch_sequences = [
            record[2]
            for record in batch
        ]

        lengths = [
            len(sequence)
            for sequence in batch_sequences
        ]

        batch_number = (
            start // batch_size
        ) + 1

        print(
            f"Batch {batch_number}/{total_batches}: "
            f"{len(batch)} proteins "
            f"(length range={min(lengths)}-{max(lengths)})"
        )

        batch_embeddings = embed_batch(
            sequences=batch_sequences,
            tokenizer=tokenizer,
            model=model,
            device=device,
        )

        # -----------------------------------------------------
        # Restore each embedding to its original FASTA position.
        # -----------------------------------------------------

        for local_index, original_index in enumerate(
            original_indices
        ):
            final_embeddings[original_index] = (
                batch_embeddings[local_index]
            )

    # ---------------------------------------------------------
    # Save results.
    # ---------------------------------------------------------

    output_path = Path(output_path)

    output_path.parent.mkdir(
        parents=True,
        exist_ok=True,
    )

    np.savez_compressed(
        output_path,
        protein_ids=np.array(protein_ids),
        embeddings=final_embeddings,
        model_name=np.array(MODEL_NAME),
        batch_size=np.array(batch_size),
        batching_strategy=np.array("length-aware"),
    )

    print()
    print("Embedding generation complete.")
    print(f"Output: {output_path}")
    print(
        f"Embedding matrix shape: "
        f"{final_embeddings.shape}"
    )
    print("Output order: original FASTA order")
