import argparse
import csv
from collections import defaultdict


def split_accessions(accession_string):
    """
    Split a Proteome Discoverer accession field into
    individual protein IDs.

    Example:
        "11_03142;12_03143"
    becomes:
        ["11_03142", "12_03143"]
    """

    if accession_string is None:
        return []

    accession_string = accession_string.strip()

    if not accession_string:
        return []

    proteins = []

    for item in accession_string.split(";"):
        item = item.strip()

        if item:
            proteins.append(item)

    return proteins


def safe_float(value):
    """
    Convert a value to float when possible.
    Missing/invalid values return None.
    """

    if value is None:
        return None

    value = value.strip()

    if value == "":
        return None

    try:
        return float(value)
    except ValueError:
        return None


def safe_int(value):
    """
    Convert a numeric table value to integer when possible.
    """

    number = safe_float(value)

    if number is None:
        return None

    return int(number)


def get_abundance_column(fieldnames):
    """
    Find the abundance column automatically because
    each mix uses a different sample label, e.g.

        Abundance: F1: Sample
        Abundance: F2: Sample
        Abundance: F3: Sample
        Abundance: F4: Sample
    """

    for column in fieldnames:
        if column.startswith("Abundance:"):
            return column

    return None


def update_max(record, field, value):
    """
    Update a maximum-value field while safely handling
    missing values.
    """

    if value is None:
        return

    current = record.get(field)

    if current is None or value > current:
        record[field] = value


def process_mix(filename, mix_name, proteins):
    """
    Read one CAMPI Proteins table and add its evidence
    to the combined protein dictionary.

    Evidence from multi-accession rows is retained but
    explicitly marked as ambiguous.
    """

    row_count = 0
    individual_ids_seen = set()

    with open(
        filename,
        newline="",
        encoding="utf-8-sig",
    ) as handle:

        reader = csv.DictReader(
            handle,
            delimiter="\t",
        )

        if reader.fieldnames is None:
            raise ValueError(
                f"No header found in {filename}"
            )

        required = [
            "Accession",
            "Coverage [%]",
            "# Peptides",
            "# PSMs",
            "# Unique Peptides",
            "# AAs",
            "Score Sequest HT: Sequest HT",
        ]

        missing = [
            field
            for field in required
            if field not in reader.fieldnames
        ]

        if missing:
            raise ValueError(
                f"{filename} is missing columns: {missing}"
            )

        abundance_column = get_abundance_column(
            reader.fieldnames
        )

        for row in reader:

            row_count += 1

            accession_group = row[
                "Accession"
            ].strip()

            protein_ids = split_accessions(
                accession_group
            )

            if not protein_ids:
                continue

            group_size = len(protein_ids)

            ambiguous = (
                group_size > 1
            )

            coverage = safe_float(
                row.get("Coverage [%]")
            )

            peptides = safe_int(
                row.get("# Peptides")
            )

            psms = safe_int(
                row.get("# PSMs")
            )

            unique_peptides = safe_int(
                row.get("# Unique Peptides")
            )

            aa_length = safe_int(
                row.get("# AAs")
            )

            score = safe_float(
                row.get(
                    "Score Sequest HT: Sequest HT"
                )
            )

            abundance = None

            if abundance_column is not None:
                abundance = safe_float(
                    row.get(abundance_column)
                )

            for protein_id in protein_ids:

                individual_ids_seen.add(
                    protein_id
                )

                if protein_id not in proteins:

                    proteins[protein_id] = {
                        "protein_id": protein_id,

                        "detected_A": False,
                        "detected_B": False,
                        "detected_C": False,
                        "detected_D": False,

                        "unambiguous_A": False,
                        "unambiguous_B": False,
                        "unambiguous_C": False,
                        "unambiguous_D": False,

                        "ambiguous_A": False,
                        "ambiguous_B": False,
                        "ambiguous_C": False,
                        "ambiguous_D": False,

                        "aa_length": None,

                        "max_coverage_any": None,
                        "max_peptides_any": None,
                        "max_psms_any": None,
                        "max_unique_peptides_any": None,
                        "max_score_any": None,
                        "max_abundance_any": None,

                        "max_coverage_unambiguous": None,
                        "max_peptides_unambiguous": None,
                        "max_psms_unambiguous": None,
                        "max_unique_peptides_unambiguous": None,
                        "max_score_unambiguous": None,
                        "max_abundance_unambiguous": None,

                        "accession_groups": set(),
                    }

                record = proteins[
                    protein_id
                ]

                record[
                    f"detected_{mix_name}"
                ] = True

                if ambiguous:
                    record[
                        f"ambiguous_{mix_name}"
                    ] = True
                else:
                    record[
                        f"unambiguous_{mix_name}"
                    ] = True

                if (
                    aa_length is not None
                    and record["aa_length"] is None
                ):
                    record[
                        "aa_length"
                    ] = aa_length

                record[
                    "accession_groups"
                ].add(
                    accession_group
                )

                # -------------------------
                # Evidence from ANY row
                # -------------------------

                update_max(
                    record,
                    "max_coverage_any",
                    coverage,
                )

                update_max(
                    record,
                    "max_peptides_any",
                    peptides,
                )

                update_max(
                    record,
                    "max_psms_any",
                    psms,
                )

                update_max(
                    record,
                    "max_unique_peptides_any",
                    unique_peptides,
                )

                update_max(
                    record,
                    "max_score_any",
                    score,
                )

                update_max(
                    record,
                    "max_abundance_any",
                    abundance,
                )

                # -------------------------
                # Unambiguous-only evidence
                # -------------------------

                if not ambiguous:

                    update_max(
                        record,
                        "max_coverage_unambiguous",
                        coverage,
                    )

                    update_max(
                        record,
                        "max_peptides_unambiguous",
                        peptides,
                    )

                    update_max(
                        record,
                        "max_psms_unambiguous",
                        psms,
                    )

                    update_max(
                        record,
                        "max_unique_peptides_unambiguous",
                        unique_peptides,
                    )

                    update_max(
                        record,
                        "max_score_unambiguous",
                        score,
                    )

                    update_max(
                        record,
                        "max_abundance_unambiguous",
                        abundance,
                    )

    print(
        f"{mix_name}: "
        f"{row_count} protein-table rows, "
        f"{len(individual_ids_seen)} individual protein IDs"
    )


def finalize_record(record):
    """
    Add summary fields after all four mixtures
    have been processed.
    """

    detected_flags = [
        record["detected_A"],
        record["detected_B"],
        record["detected_C"],
        record["detected_D"],
    ]

    unambiguous_flags = [
        record["unambiguous_A"],
        record["unambiguous_B"],
        record["unambiguous_C"],
        record["unambiguous_D"],
    ]

    ambiguous_flags = [
        record["ambiguous_A"],
        record["ambiguous_B"],
        record["ambiguous_C"],
        record["ambiguous_D"],
    ]

    record["number_of_mixes_detected"] = sum(
        detected_flags
    )

    record[
        "has_unambiguous_detection"
    ] = any(
        unambiguous_flags
    )

    record[
        "has_ambiguous_detection"
    ] = any(
        ambiguous_flags
    )

    record[
        "only_ambiguous_detection"
    ] = (
        record["has_ambiguous_detection"]
        and not record[
            "has_unambiguous_detection"
        ]
    )

    record["accession_groups"] = ";".join(
        sorted(
            record["accession_groups"]
        )
    )

    return record


def write_output(proteins, output_file):
    """
    Write one row per individual CAMPI protein ID.
    """

    fields = [
        "protein_id",

        "detected_A",
        "detected_B",
        "detected_C",
        "detected_D",
        "number_of_mixes_detected",

        "unambiguous_A",
        "unambiguous_B",
        "unambiguous_C",
        "unambiguous_D",

        "ambiguous_A",
        "ambiguous_B",
        "ambiguous_C",
        "ambiguous_D",

        "has_unambiguous_detection",
        "has_ambiguous_detection",
        "only_ambiguous_detection",

        "aa_length",

        "max_coverage_any",
        "max_peptides_any",
        "max_psms_any",
        "max_unique_peptides_any",
        "max_score_any",
        "max_abundance_any",

        "max_coverage_unambiguous",
        "max_peptides_unambiguous",
        "max_psms_unambiguous",
        "max_unique_peptides_unambiguous",
        "max_score_unambiguous",
        "max_abundance_unambiguous",

        "accession_groups",
    ]

    with open(
        output_file,
        "w",
        newline="",
    ) as handle:

        writer = csv.DictWriter(
            handle,
            fieldnames=fields,
            delimiter="\t",
        )

        writer.writeheader()

        for protein_id in sorted(proteins):

            record = finalize_record(
                proteins[protein_id]
            )

            writer.writerow(
                record
            )


def main():

    parser = argparse.ArgumentParser(
        description=(
            "Combine CAMPI Proteins tables from mixtures "
            "A-D into one nonredundant detected-protein table."
        )
    )

    parser.add_argument(
        "--mix-a",
        required=True,
    )

    parser.add_argument(
        "--mix-b",
        required=True,
    )

    parser.add_argument(
        "--mix-c",
        required=True,
    )

    parser.add_argument(
        "--mix-d",
        required=True,
    )

    parser.add_argument(
        "--output",
        required=True,
    )

    args = parser.parse_args()

    proteins = {}

    process_mix(
        args.mix_a,
        "A",
        proteins,
    )

    process_mix(
        args.mix_b,
        "B",
        proteins,
    )

    process_mix(
        args.mix_c,
        "C",
        proteins,
    )

    process_mix(
        args.mix_d,
        "D",
        proteins,
    )

    write_output(
        proteins,
        args.output,
    )

    print()
    print(
        "Detected-protein table complete."
    )
    print(
        f"Unique individual proteins: "
        f"{len(proteins)}"
    )
    print(
        f"Output: {args.output}"
    )


if __name__ == "__main__":
    main()
