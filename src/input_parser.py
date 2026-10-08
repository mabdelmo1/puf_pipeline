from dataclasses import dataclass
from pathlib import Path


@dataclass
class ProteinRecord:
    """A standardized representation of one protein sequence."""

    protein_id: str
    description: str
    sequence: str
    length: int


def parse_fasta(fasta_path: str) -> list[ProteinRecord]:
    """
    Read a protein FASTA file and return standardized protein records.
    """

    fasta_path = Path(fasta_path)

    if not fasta_path.exists():
        raise FileNotFoundError(f"FASTA file not found: {fasta_path}")

    proteins = []

    current_id = None
    current_description = ""
    current_sequence = []

    with fasta_path.open("r") as fasta_file:

        for line in fasta_file:
            line = line.strip()

            if not line:
                continue

            if line.startswith(">"):

                if current_id is not None:
                    sequence = "".join(current_sequence).upper()

                    proteins.append(
                        ProteinRecord(
                            protein_id=current_id,
                            description=current_description,
                            sequence=sequence,
                            length=len(sequence),
                        )
                    )

                header = line[1:].strip()

                parts = header.split(maxsplit=1)

                current_id = parts[0]

                if len(parts) > 1:
                    current_description = parts[1]
                else:
                    current_description = ""

                current_sequence = []

            else:
                current_sequence.append(line)

    if current_id is not None:
        sequence = "".join(current_sequence).upper()

        proteins.append(
            ProteinRecord(
                protein_id=current_id,
                description=current_description,
                sequence=sequence,
                length=len(sequence),
            )
        )

    return proteins

STANDARD_AA = set("ACDEFGHIKLMNPQRSTVWY")
AMBIGUOUS_AA = set("BXZJUO")

ALLOWED_AA = STANDARD_AA | AMBIGUOUS_AA

def validate_proteins(proteins: list[ProteinRecord]) -> list[str]:
    """
    Validate parsed protein records and collect all detected problems.

    Returns:
        A list of validation error messages.
        An empty list means validation passed.
    """

    errors = []
    seen_ids = set()

    for protein in proteins:

        # Check for duplicate protein identifiers
        if protein.protein_id in seen_ids:
            errors.append(
                f"Duplicate protein ID: {protein.protein_id}"
            )
        else:
            seen_ids.add(protein.protein_id)

        # Check for empty sequences
        if protein.length == 0:
            errors.append(
                f"Empty sequence: {protein.protein_id}"
            )

        # Check for invalid amino-acid symbols
        invalid_symbols = set(protein.sequence) - ALLOWED_AA

        if invalid_symbols:
            errors.append(
                f"Invalid amino-acid symbols in "
                f"{protein.protein_id}: {sorted(invalid_symbols)}"
            )

    return errors
