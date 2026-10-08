import argparse
from plm_embeddings_batch8_v1 import generate_embeddings


def main():
    parser = argparse.ArgumentParser(
        description="Generate ESM-2 embeddings using original-order batching."
    )

    parser.add_argument(
        "--fasta",
        required=True,
        help="Input protein FASTA file.",
    )

    parser.add_argument(
        "--output",
        required=True,
        help="Output compressed NPZ file.",
    )

    parser.add_argument(
        "--batch-size",
        type=int,
        default=8,
        help="Number of proteins per batch.",
    )

    args = parser.parse_args()

    if args.batch_size < 1:
        parser.error("--batch-size must be at least 1")

    generate_embeddings(
        fasta_path=args.fasta,
        output_path=args.output,
        batch_size=args.batch_size,
    )


if __name__ == "__main__":
    main()
