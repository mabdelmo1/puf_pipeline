import argparse

from input_parser import parse_fasta, validate_proteins


def main():
    """
    Main entry point for the PUF prioritization pipeline.
    """

    parser = argparse.ArgumentParser(
        description="PUF evidence-integration and prioritization pipeline"
    )

    parser.add_argument(
        "--fasta",
        required=True,
        help="Path to the input protein FASTA file",
    )

    args = parser.parse_args()

    print("PUF Pipeline")
    print("============")
    print(f"Input FASTA: {args.fasta}")

    proteins = parse_fasta(args.fasta)

    print(f"Proteins parsed: {len(proteins)}")

    errors = validate_proteins(proteins)

    if errors:
        print("\nInput validation FAILED:")

        for error in errors:
            print(f"  - {error}")

        raise SystemExit(1)

    print("Input validation: PASSED")


if __name__ == "__main__":
    main()