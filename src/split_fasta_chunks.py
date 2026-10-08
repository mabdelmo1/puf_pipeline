import argparse
from pathlib import Path


def read_fasta(fasta_path):
    """Yield one FASTA record at a time as (header, sequence)."""
    header = None
    sequence_parts = []

    with open(fasta_path, "r") as handle:
        for line in handle:
            line = line.strip()

            if not line:
                continue

            if line.startswith(">"):
                if header is not None:
                    yield header, "".join(sequence_parts)

                header = line
                sequence_parts = []
            else:
                sequence_parts.append(line)

        if header is not None:
            yield header, "".join(sequence_parts)


def write_chunk(records, output_path):
    """Write FASTA records to one chunk file."""
    with open(output_path, "w") as handle:
        for header, sequence in records:
            handle.write(f"{header}\n")
            handle.write(f"{sequence}\n")


def split_fasta(input_fasta, output_dir, chunk_size):
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)

    records = []
    chunk_number = 0
    total_proteins = 0

    for record in read_fasta(input_fasta):
        records.append(record)
        total_proteins += 1

        if len(records) == chunk_size:
            output_path = output_dir / f"chunk_{chunk_number:03d}.fasta"
            write_chunk(records, output_path)

            print(
                f"Wrote {output_path.name}: "
                f"{len(records)} proteins"
            )

            records = []
            chunk_number += 1

    # Write the final partial chunk.
    if records:
        output_path = output_dir / f"chunk_{chunk_number:03d}.fasta"
        write_chunk(records, output_path)

        print(
            f"Wrote {output_path.name}: "
            f"{len(records)} proteins"
        )

        chunk_number += 1

    print()
    print("Chunking complete.")
    print(f"Total proteins: {total_proteins}")
    print(f"Chunk size: {chunk_size}")
    print(f"Total chunks: {chunk_number}")


def main():
    parser = argparse.ArgumentParser(
        description="Split a protein FASTA into fixed-size chunks."
    )

    parser.add_argument(
        "--input",
        required=True,
        help="Input protein FASTA file.",
    )

    parser.add_argument(
        "--output-dir",
        required=True,
        help="Directory for FASTA chunks.",
    )

    parser.add_argument(
        "--chunk-size",
        type=int,
        default=5000,
        help="Number of proteins per chunk (default: 5000).",
    )

    args = parser.parse_args()

    if args.chunk_size < 1:
        parser.error("--chunk-size must be at least 1")

    split_fasta(
        input_fasta=args.input,
        output_dir=args.output_dir,
        chunk_size=args.chunk_size,
    )


if __name__ == "__main__":
    main()
