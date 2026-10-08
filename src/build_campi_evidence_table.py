import argparse
import csv


def read_tsv_by_key(filename, key):
    """
    Read a TSV file into a dictionary keyed by one column.
    """

    records = {}

    with open(
        filename,
        newline="",
    ) as handle:

        reader = csv.DictReader(
            handle,
            delimiter="\t",
        )

        if key not in reader.fieldnames:
            raise ValueError(
                f"{filename} does not contain required key: {key}"
            )

        for row in reader:
            record_id = row[key].strip()

            if record_id in records:
                raise ValueError(
                    f"Duplicate key {record_id} in {filename}"
                )

            records[record_id] = row

    return records


def write_merged_table(
    proteomics_file,
    homology_file,
    output_file,
):
    """
    Merge CAMPI proteomics evidence with DIAMOND homology
    evidence using protein_id.

    One row is written per protein from the proteomics table.
    """

    proteomics = read_tsv_by_key(
        proteomics_file,
        "protein_id",
    )

    homology = read_tsv_by_key(
        homology_file,
        "protein_id",
    )

    proteomics_fields = [
        "protein_id",

        "detected_A",
        "detected_B",
        "detected_C",
        "detected_D",
        "number_of_mixes_detected",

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
    ]

    homology_fields = [
        "has_homology",
        "number_of_hits",
        "best_subject_id",
        "best_percent_identity",
        "best_query_coverage",
        "best_evalue",
        "best_bit_score",
        "best_subject_title",
    ]

    output_fields = (
        proteomics_fields
        + homology_fields
    )

    missing_homology = 0
    written = 0

    with open(
        output_file,
        "w",
        newline="",
    ) as handle:

        writer = csv.DictWriter(
            handle,
            fieldnames=output_fields,
            delimiter="\t",
        )

        writer.writeheader()

        for protein_id in sorted(proteomics):

            prot = proteomics[protein_id]

            # We currently want only proteins with at least
            # one unambiguous proteomics detection.
            if (
                prot["has_unambiguous_detection"]
                != "True"
            ):
                continue

            row = {}

            for field in proteomics_fields:
                row[field] = prot.get(
                    field,
                    "",
                )

            hom = homology.get(
                protein_id
            )

            if hom is None:
                missing_homology += 1

                for field in homology_fields:
                    row[field] = ""

            else:
                for field in homology_fields:
                    row[field] = hom.get(
                        field,
                        "",
                    )

            writer.writerow(
                row
            )

            written += 1

    print(
        f"Unambiguous proteins written: {written}"
    )

    print(
        f"Missing homology rows:        {missing_homology}"
    )

    print(
        f"Output:                       {output_file}"
    )


def main():

    parser = argparse.ArgumentParser(
        description=(
            "Merge CAMPI proteomics evidence with "
            "DIAMOND homology evidence."
        )
    )

    parser.add_argument(
        "--proteomics",
        required=True,
    )

    parser.add_argument(
        "--homology",
        required=True,
    )

    parser.add_argument(
        "--output",
        required=True,
    )

    args = parser.parse_args()

    write_merged_table(
        args.proteomics,
        args.homology,
        args.output,
    )


if __name__ == "__main__":
    main()

