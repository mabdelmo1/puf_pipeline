import argparse

from plm_annotations import annotate_plm_neighbors


def main():

    parser = argparse.ArgumentParser(
        description=(
            "Annotate PLM nearest-neighbor results "
            "with Swiss-Prot reference metadata."
        )
    )

    parser.add_argument(
        "--neighbors",
        required=True,
        help="PLM neighbor TSV file",
    )

    parser.add_argument(
        "--metadata",
        required=True,
        help="Swiss-Prot reference metadata TSV",
    )

    parser.add_argument(
        "--output",
        required=True,
        help="Output annotated neighbor TSV",
    )

    args = parser.parse_args()

    annotate_plm_neighbors(
        neighbors_file=args.neighbors,
        metadata_file=args.metadata,
        output_file=args.output,
    )


if __name__ == "__main__":
    main()
