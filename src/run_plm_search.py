import argparse
import csv
from pathlib import Path

from plm_search import cosine_top_neighbors


def main():

    parser = argparse.ArgumentParser(
        description="Search ESM-2 query embeddings against the PLM reference library."
    )

    parser.add_argument(
        "--query",
        required=True,
        help="NPZ file containing query protein embeddings.",
    )

    parser.add_argument(
        "--reference-dir",
        required=True,
        help="Directory containing reference embedding chunks.",
    )

    parser.add_argument(
        "--output",
        required=True,
        help="Output TSV file.",
    )

    parser.add_argument(
        "--top-k",
        type=int,
        default=20,
        help="Number of nearest neighbors to retain.",
    )

    args = parser.parse_args()

    print("Starting PLM nearest-neighbor search.")
    print(f"Query: {args.query}")
    print(f"Reference directory: {args.reference_dir}")
    print(f"Top-k: {args.top_k}")
    print()

    results = cosine_top_neighbors(
        query_npz=args.query,
        reference_dir=args.reference_dir,
        top_k=args.top_k,
    )

    output_path = Path(args.output)
    output_path.parent.mkdir(
        parents=True,
        exist_ok=True,
    )

    with open(output_path, "w", newline="") as handle:

        writer = csv.writer(
            handle,
            delimiter="\t",
        )

        writer.writerow(
            [
                "query_id",
                "rank",
                "reference_id",
                "cosine_similarity",
            ]
        )

        for query_id, neighbors in results.items():

            for rank, (similarity, reference_id) in enumerate(
                neighbors,
                start=1,
            ):

                writer.writerow(
                    [
                        query_id,
                        rank,
                        reference_id,
                        f"{similarity:.6f}",
                    ]
                )

    print()
    print("Search complete.")
    print(f"Output: {output_path}")


if __name__ == "__main__":
    main()
