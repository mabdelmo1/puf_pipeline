import argparse
import torch

from plm_embeddings import generate_embeddings


def main():
    parser = argparse.ArgumentParser(
        description="Generate mean-pooled ESM-2 protein embeddings."
    )

    parser.add_argument(
        "--fasta",
        required=True,
        help="Input protein FASTA."
    )

    parser.add_argument(
        "--output",
        required=True,
        help="Output NPZ file."
    )

    parser.add_argument(
        "--batch-size",
        type=int,
        default=2,
        help="Number of proteins per GPU batch."
    )

    args = parser.parse_args()

    if not torch.cuda.is_available():
        raise RuntimeError(
            "CUDA GPU is not available. "
            "This job should be run on a GPU compute node."
        )

    print("CUDA available:", torch.cuda.is_available())
    print("GPU:", torch.cuda.get_device_name(0))
    print("Input FASTA:", args.fasta)
    print("Output:", args.output)
    print("Batch size:", args.batch_size)

    generate_embeddings(
        fasta_path=args.fasta,
        output_path=args.output,
        batch_size=args.batch_size,
    )


if __name__ == "__main__":
    main()
