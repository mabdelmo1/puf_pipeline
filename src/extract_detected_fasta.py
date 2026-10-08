import argparse
import csv


def proteomics_id_to_fasta_id(protein_id):
    """
    Convert a CAMPI proteomics accession like:

        05_06619

    to the corresponding FASTA header ID:

        Organism_05_Protein_06619
    """

    parts = protein_id.split("_")

    if len(parts) != 2:
        return None

    organism_id = parts[0]
    protein_number = parts[1]

    return (
        f"Organism_{organism_id}_"
        f"Protein_{protein_number}"
    )


def read_fasta(fasta_file):
    """
    Read a FASTA file into a dictionary:

        header_id -> sequence

    Only the first whitespace-separated token in the
    header is used as the FASTA identifier.
    """

    sequences = {}

    current_id = None
    current_sequence = []

    with open(fasta_file) as handle:

        for line in handle:

            line = line.strip()

            if not line:
                continue

            if line.startswith(">"):

                if current_id is not None:
                    sequences[current_id] = "".join(
                        current_sequence
                    )

                current_id = (
                    line[1:]
                    .split()[0]
                )

                current_sequence = []

            else:
                current_sequence.append(
                    line
                )

        if current_id is not None:
            sequences[current_id] = "".join(
                current_sequence
            )

    return sequences


def load_detected_proteins(table_file):
    """
    Load detected CAMPI proteins from the merged
    proteomics table.

    Returns a list of dictionaries containing:
        protein_id
        has_unambiguous_detection
    """

    proteins = []

    with open(
        table_file,
        newline="",
    ) as handle:

        reader = csv.DictReader(
            handle,
            delimiter="\t",
        )

        required = [
            "protein_id",
            "has_unambiguous_detection",
        ]

        missing = [
            field
            for field in required
            if field not in reader.fieldnames
        ]

        if missing:
            raise ValueError(
                f"Missing required columns: {missing}"
            )

        for row in reader:

            proteins.append(
                {
                    "protein_id":
                        row["protein_id"].strip(),

                    "has_unambiguous_detection":
                        row[
                            "has_unambiguous_detection"
                        ].strip() == "True",
                }
            )

    return proteins


def write_fasta(records, output_file):
    """
    Write FASTA records.

    records should contain tuples:
        (protein_id, fasta_id, sequence)
    """

    with open(output_file, "w") as handle:

        for protein_id, fasta_id, sequence in records:

            handle.write(
                f">{protein_id} "
                f"source={fasta_id}\n"
            )

            for i in range(
                0,
                len(sequence),
                80,
            ):
                handle.write(
                    sequence[i:i + 80]
                    + "\n"
                )


def main():

    parser = argparse.ArgumentParser(
        description=(
            "Extract detected CAMPI protein sequences "
            "from the full CAMPI FASTA."
        )
    )

    parser.add_argument(
        "--detected-table",
        required=True,
        help=(
            "Merged CAMPI detected-protein TSV"
        ),
    )

    parser.add_argument(
        "--reference-fasta",
        required=True,
        help=(
            "CAMPI reference protein FASTA"
        ),
    )

    parser.add_argument(
        "--output-all",
        required=True,
        help=(
            "Output FASTA containing all detected proteins"
        ),
    )

    parser.add_argument(
        "--output-unambiguous",
        required=True,
        help=(
            "Output FASTA containing proteins with "
            "at least one unambiguous detection"
        ),
    )

    parser.add_argument(
        "--missing-output",
        required=True,
        help=(
            "TSV listing protein IDs that could not "
            "be mapped to the FASTA"
        ),
    )

    args = parser.parse_args()

    print("Loading CAMPI reference FASTA...")

    fasta_sequences = read_fasta(
        args.reference_fasta
    )

    print(
        f"Reference FASTA proteins: "
        f"{len(fasta_sequences)}"
    )

    print()

    detected = load_detected_proteins(
        args.detected_table
    )

    print(
        f"Detected protein IDs: "
        f"{len(detected)}"
    )

    all_records = []
    unambiguous_records = []
    missing = []

    mapped_fasta_ids = set()
    duplicate_mapping_count = 0

    for record in detected:

        protein_id = record[
            "protein_id"
        ]

        fasta_id = (
            proteomics_id_to_fasta_id(
                protein_id
            )
        )

        if fasta_id is None:
            missing.append(
                (
                    protein_id,
                    "",
                    "invalid_proteomics_id_format",
                )
            )
            continue

        sequence = fasta_sequences.get(
            fasta_id
        )

        if sequence is None:
            missing.append(
                (
                    protein_id,
                    fasta_id,
                    "fasta_id_not_found",
                )
            )
            continue

        if fasta_id in mapped_fasta_ids:
            duplicate_mapping_count += 1

        mapped_fasta_ids.add(
            fasta_id
        )

        all_records.append(
            (
                protein_id,
                fasta_id,
                sequence,
            )
        )

        if record[
            "has_unambiguous_detection"
        ]:
            unambiguous_records.append(
                (
                    protein_id,
                    fasta_id,
                    sequence,
                )
            )

    write_fasta(
        all_records,
        args.output_all,
    )

    write_fasta(
        unambiguous_records,
        args.output_unambiguous,
    )

    with open(
        args.missing_output,
        "w",
        newline="",
    ) as handle:

        writer = csv.writer(
            handle,
            delimiter="\t",
        )

        writer.writerow(
            [
                "protein_id",
                "expected_fasta_id",
                "reason",
            ]
        )

        for row in missing:
            writer.writerow(
                row
            )

    print()
    print("Extraction complete.")
    print(
        f"Mapped proteins:          "
        f"{len(all_records)}"
    )
    print(
        f"Unambiguous proteins:     "
        f"{len(unambiguous_records)}"
    )
    print(
        f"Missing proteins:         "
        f"{len(missing)}"
    )
    print(
        f"Duplicate FASTA mappings: "
        f"{duplicate_mapping_count}"
    )

    print()
    print(
        f"All detected FASTA:       "
        f"{args.output_all}"
    )
    print(
        f"Unambiguous FASTA:        "
        f"{args.output_unambiguous}"
    )
    print(
        f"Missing-ID table:         "
        f"{args.missing_output}"
    )


if __name__ == "__main__":
    main()
