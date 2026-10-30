import argparse
import csv
from pathlib import Path


def load_table(path, key):
    """
    Load a TSV file into a dictionary indexed by key.
    """
    rows = {}

    with open(path, newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")

        for row in reader:
            row_id = row[key]

            if row_id in rows:
                raise ValueError(
                    f"Duplicate ID {row_id} found in {path}"
                )

            rows[row_id] = row

    return rows


def integrate_evidence(
    homology_file,
    domain_file,
    plm_file,
    output_file,
):
    """
    Combine DIAMOND, InterPro, and PLM summary tables.

    The DIAMOND table is used as the backbone so proteins
    without PLM evidence are retained.
    """

    homology = load_table(
        homology_file,
        "protein_id",
    )

    domains = load_table(
        domain_file,
        "protein_id",
    )

    plm = load_table(
        plm_file,
        "query_id",
    )

    print("Loaded:")
    print(f"  DIAMOND proteins:  {len(homology)}")
    print(f"  InterPro proteins: {len(domains)}")
    print(f"  PLM proteins:      {len(plm)}")
    print()

    # -----------------------------
    # Validate protein sets
    # -----------------------------

    homology_ids = set(homology)
    domain_ids = set(domains)
    plm_ids = set(plm)

    print("Protein-set comparisons:")
    print(
        "  DIAMOND but not InterPro:",
        len(homology_ids - domain_ids),
    )
    print(
        "  InterPro but not DIAMOND:",
        len(domain_ids - homology_ids),
    )
    print(
        "  DIAMOND proteins with PLM:",
        len(homology_ids & plm_ids),
    )
    print(
        "  DIAMOND proteins without PLM:",
        len(homology_ids - plm_ids),
    )
    print()

    # -----------------------------
    # Determine output fields
    # -----------------------------

    homology_fields = [
        field
        for field in next(iter(homology.values())).keys()
        if field != "protein_id"
    ]

    domain_fields = [
        field
        for field in next(iter(domains.values())).keys()
        if field != "protein_id"
    ]

    plm_fields = [
        field
        for field in next(iter(plm.values())).keys()
        if field != "query_id"
    ]

    output_fields = (
        ["protein_id"]
        + homology_fields
        + domain_fields
        + ["has_plm_evidence"]
        + plm_fields
    )

    output_path = Path(output_file)
    output_path.parent.mkdir(
        parents=True,
        exist_ok=True,
    )

    # -----------------------------
    # Write integrated table
    # -----------------------------

    with open(
        output_path,
        "w",
        newline="",
    ) as handle:

        writer = csv.DictWriter(
            handle,
            fieldnames=output_fields,
            delimiter="\t",
        )

        writer.writeheader()

        for protein_id, hrow in homology.items():

            row = {
                "protein_id": protein_id,
            }

            # DIAMOND
            for field in homology_fields:
                row[field] = hrow.get(field, "")

            # InterPro
            drow = domains.get(
                protein_id,
                {},
            )

            for field in domain_fields:
                row[field] = drow.get(field, "")

            # PLM
            prow = plm.get(protein_id)

            if prow is None:
                row["has_plm_evidence"] = "False"

                for field in plm_fields:
                    row[field] = ""

            else:
                row["has_plm_evidence"] = "True"

                for field in plm_fields:
                    row[field] = prow.get(field, "")

            writer.writerow(row)

    print("Integration complete.")
    print(f"Output proteins: {len(homology)}")
    print(f"Output: {output_path}")


def main():

    parser = argparse.ArgumentParser(
        description=(
            "Integrate DIAMOND, InterPro, "
            "and PLM summary evidence."
        )
    )

    parser.add_argument(
        "--homology",
        required=True,
    )

    parser.add_argument(
        "--domains",
        required=True,
    )

    parser.add_argument(
        "--plm",
        required=True,
    )

    parser.add_argument(
        "--output",
        required=True,
    )

    args = parser.parse_args()

    integrate_evidence(
        homology_file=args.homology,
        domain_file=args.domains,
        plm_file=args.plm,
        output_file=args.output,
    )


if __name__ == "__main__":
    main()
