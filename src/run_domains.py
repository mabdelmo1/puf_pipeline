import argparse

from input_parser import parse_fasta
from domains import (
    parse_interproscan_results,
    create_complete_domain_summaries,
    write_domain_summary,
)


def main():
    parser = argparse.ArgumentParser(
        description=(
            "Create protein-level domain evidence "
            "from InterProScan results."
        )
    )

    parser.add_argument(
        "--fasta",
        required=True,
        help="Original protein FASTA file.",
    )

    parser.add_argument(
        "--interpro",
        required=True,
        help="InterProScan TSV output file.",
    )

    parser.add_argument(
        "--output",
        required=True,
        help="Output TSV containing protein-level domain evidence.",
    )

    args = parser.parse_args()

    print("PUF Pipeline - Domain Summary")
    print("=============================")
    print(f"Input FASTA: {args.fasta}")
    print(f"InterProScan results: {args.interpro}")
    print(f"Output: {args.output}")

    proteins = parse_fasta(
        args.fasta
    )

    protein_ids = [
        protein.protein_id
        for protein in proteins
    ]

    print(f"Proteins in FASTA: {len(protein_ids)}")

    hits = parse_interproscan_results(
        args.interpro
    )

    print(f"InterProScan matches parsed: {len(hits)}")

    summaries = create_complete_domain_summaries(
        protein_ids,
        hits,
    )

    print(f"Protein summaries created: {len(summaries)}")

    write_domain_summary(
        summaries,
        args.output,
    )

    proteins_with_evidence = sum(
        summary.has_domain_evidence
        for summary in summaries
    )

    proteins_without_evidence = (
        len(summaries) - proteins_with_evidence
    )

    print(
        f"Proteins with domain evidence: "
        f"{proteins_with_evidence}"
    )

    print(
        f"Proteins without reported domain evidence: "
        f"{proteins_without_evidence}"
    )

    print("Domain summary complete.")


if __name__ == "__main__":
    main()
