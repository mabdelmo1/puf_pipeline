import csv


def load_reference_metadata(metadata_file):
    """
    Load Swiss-Prot reference metadata indexed by UniProt accession.

    Returns
    -------
    dict
        accession -> metadata row
    """

    metadata = {}

    with open(metadata_file, newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")

        for row in reader:
            accession = row["Entry"]
            metadata[accession] = row

    return metadata


def annotate_plm_neighbors(neighbors_file, metadata_file, output_file):
    """
    Join PLM nearest-neighbor results with Swiss-Prot metadata.

    Parameters
    ----------
    neighbors_file : str
        TSV produced by PLM cosine-neighbor search.

    metadata_file : str
        Swiss-Prot metadata TSV corresponding to the PLM
        reference embedding library.

    output_file : str
        Destination annotated TSV.
    """

    # -----------------------------
    # Read PLM neighbors
    # -----------------------------

    with open(neighbors_file, newline="") as handle:
        neighbors = list(
            csv.DictReader(handle, delimiter="\t")
        )

    if not neighbors:
        raise ValueError(
            f"No PLM neighbors found in {neighbors_file}"
        )

    # -----------------------------
    # Load reference metadata
    # -----------------------------

    metadata = load_reference_metadata(metadata_file)

    # -----------------------------
    # Output fields
    # -----------------------------

    metadata_fields = [
        "Entry Name",
        "Protein names",
        "Organism",
        "Organism (ID)",
        "Length",
        "EC number",
        "Gene Ontology IDs",
        "Gene Ontology (molecular function)",
        "Gene Ontology (biological process)",
        "Gene Ontology (cellular component)",
    ]

    output_fields = [
        "query_id",
        "rank",
        "reference_id",
        "cosine_similarity",
    ] + metadata_fields

    annotated_rows = []
    missing_ids = []

    # -----------------------------
    # Join neighbors to metadata
    # -----------------------------

    for neighbor in neighbors:

        reference_id = neighbor["reference_id"]

        meta = metadata.get(reference_id)

        if meta is None:
            missing_ids.append(reference_id)
            meta = {}

        row = {
            "query_id": neighbor["query_id"],
            "rank": neighbor["rank"],
            "reference_id": reference_id,
            "cosine_similarity": neighbor["cosine_similarity"],
        }

        for field in metadata_fields:
            row[field] = meta.get(field, "")

        annotated_rows.append(row)

    # -----------------------------
    # Write output
    # -----------------------------

    with open(output_file, "w", newline="") as handle:

        writer = csv.DictWriter(
            handle,
            fieldnames=output_fields,
            delimiter="\t",
        )

        writer.writeheader()
        writer.writerows(annotated_rows)

    # -----------------------------
    # Report
    # -----------------------------

    matched = len(annotated_rows) - len(missing_ids)

    print("PLM neighbor annotation complete.")
    print(f"Neighbors:        {len(annotated_rows)}")
    print(f"Metadata matches: {matched}")
    print(f"Missing metadata: {len(missing_ids)}")
    print(f"Output:           {output_file}")

    if missing_ids:
        print()
        print("Missing reference IDs:")
        for accession in missing_ids:
            print(f"  {accession}")

    return annotated_rows
