import argparse

from plm_features import (
    calculate_plm_features,
    write_plm_features,
)


def main():
    parser = argparse.ArgumentParser(
        description=(
            "Calculate compact PLM neighborhood features "
            "from annotated PLM nearest-neighbor results."
        )
    )

    parser.add_argument(
        "--input",
        required=True,
        help="Annotated PLM neighbor TSV file",
    )

    parser.add_argument(
        "--output",
        required=True,
        help="Output PLM summary TSV file",
    )

    args = parser.parse_args()

    print("Calculating PLM neighborhood features...")
    print(f"Input:  {args.input}")
    print(f"Output: {args.output}")
    print()

    results = calculate_plm_features(
        args.input
    )

    write_plm_features(
        results,
        args.output,
    )

    print("PLM feature calculation complete.")
    print(f"Query proteins: {len(results)}")
    print(f"Output:         {args.output}")


if __name__ == "__main__":
    main()
