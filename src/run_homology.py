import argparse

from input_parser import parse_fasta
from homology import (
    parse_diamond_results,
    create_complete_homology_summaries,
    write_homology_summary,
)


def main():
    parser = argparse.ArgumentParser(
        description="Create protein-level homology evidence from DIAMOND results."
    )

    parser.add_argument(
        "--fasta",
        required=True,
        help="Original protein FASTA file.",
    )

    parser.add_argument(
        "--diamond",
        required=True,
        help="DIAMOND tabular output file.",
    )

    parser.add_argument(
        "--output",
        required=True,
        help="Output TSV containing protein-level homology evidence.",
    )

    args = parser.parse_args()

    print("PUF Pipeline - Homology Summary")
    print("===============================")
    print(f"Input FASTA: {args.fasta}")
    print(f"DIAMOND results: {args.diamond}")
    print(f"Output: {args.output}")

    proteins = parse_fasta(args.fasta)

    protein_ids = [
        protein.protein_id
        for protein in proteins
    ]

    print(f"Proteins in FASTA: {len(protein_ids)}")

    hits = parse_diamond_results(
        args.diamond
    )

    print(f"DIAMOND hits parsed: {len(hits)}")

    summaries = create_complete_homology_summaries(
        protein_ids,
        hits,
    )

    print(f"Protein summaries created: {len(summaries)}")

    write_homology_summary(
        summaries,
        args.output,
    )

    proteins_with_hits = sum(
        summary.has_homology
        for summary in summaries
    )

    proteins_without_hits = (
        len(summaries) - proteins_with_hits
    )

    print(f"Proteins with homology: {proteins_with_hits}")
    print(f"Proteins without reported homology: {proteins_without_hits}")
    print("Homology summary complete.")


if __name__ == "__main__":
    main()