from dataclasses import dataclass
from pathlib import Path


@dataclass
class DomainHit:
    """One protein signature/domain match reported by InterProScan."""

    protein_id: str
    sequence_md5: str
    sequence_length: int

    analysis: str
    signature_accession: str
    signature_description: str

    start: int
    end: int
    signature_score: str

    status: str
    date: str

    interpro_accession: str | None
    interpro_description: str | None

    go_terms: str | None
    pathways: str | None

@dataclass
class DomainSummary:
    """Protein-level summary of InterProScan evidence."""

    protein_id: str
    has_domain_evidence: bool

    number_of_matches: int
    number_of_unique_signatures: int
    number_of_signature_databases: int
    number_of_interpro_entries: int

    max_signature_coverage: float | None

    signature_databases: str | None
    interpro_accessions: str | None
    interpro_descriptions: str | None

def parse_interproscan_results(
    result_path: str,
) -> list[DomainHit]:
    """
    Parse InterProScan TSV output into standardized DomainHit objects.

    Expected InterProScan TSV columns:
        1. protein accession
        2. sequence MD5
        3. sequence length
        4. analysis
        5. signature accession
        6. signature description
        7. start
        8. end
        9. signature score
       10. status
       11. date
       12. InterPro accession
       13. InterPro description
       14. GO terms
       15. pathways
    """

    result_path = Path(result_path)

    if not result_path.exists():
        raise FileNotFoundError(
            f"InterProScan result file not found: {result_path}"
        )

    hits = []

    with result_path.open("r") as result_file:
        for line_number, line in enumerate(result_file, start=1):

            line = line.rstrip("\n")

            if not line:
                continue

            fields = line.split("\t")

            if len(fields) != 15:
                raise ValueError(
                    f"Expected 15 InterProScan columns, "
                    f"found {len(fields)} on line {line_number}."
                )

            interpro_accession = (
                None if fields[11] == "-" else fields[11]
            )

            interpro_description = (
                None if fields[12] == "-" else fields[12]
            )

            go_terms = (
                None if fields[13] == "-" else fields[13]
            )

            pathways = (
                None if fields[14] == "-" else fields[14]
            )

            hit = DomainHit(
                protein_id=fields[0],
                sequence_md5=fields[1],
                sequence_length=int(fields[2]),
                analysis=fields[3],
                signature_accession=fields[4],
                signature_description=fields[5],
                start=int(fields[6]),
                end=int(fields[7]),
                signature_score=fields[8],
                status=fields[9],
                date=fields[10],
                interpro_accession=interpro_accession,
                interpro_description=interpro_description,
                go_terms=go_terms,
                pathways=pathways,
            )

            hits.append(hit)

    return hits

@dataclass
class DomainSummary:
    """Protein-level summary of InterProScan evidence."""

    protein_id: str
    has_domain_evidence: bool

    number_of_matches: int
    number_of_unique_signatures: int
    number_of_signature_databases: int
    number_of_interpro_entries: int

    max_signature_coverage: float | None

    signature_databases: str | None
    interpro_accessions: str | None
    interpro_descriptions: str | None

def summarize_domains(
    hits: list[DomainHit],
) -> DomainSummary:
    """
    Summarize InterProScan matches for one protein.

    This function preserves quantitative domain/signature evidence
    without assigning an arbitrary biological confidence category.
    """

    if not hits:
        raise ValueError(
            "Cannot summarize an empty list of domain hits."
        )

    protein_ids = {hit.protein_id for hit in hits}

    if len(protein_ids) != 1:
        raise ValueError(
            "summarize_domains expects hits from exactly one protein."
        )

    protein_id = hits[0].protein_id

    unique_signatures = {
        (hit.analysis, hit.signature_accession)
        for hit in hits
    }

    signature_databases = {
        hit.analysis
        for hit in hits
    }

    interpro_accessions = {
        hit.interpro_accession
        for hit in hits
        if hit.interpro_accession is not None
    }

    interpro_descriptions = {
        hit.interpro_description
        for hit in hits
        if hit.interpro_description is not None
    }

    coverages = [
        ((hit.end - hit.start + 1) / hit.sequence_length) * 100
        for hit in hits
    ]

    return DomainSummary(
        protein_id=protein_id,
        has_domain_evidence=True,
        number_of_matches=len(hits),
        number_of_unique_signatures=len(unique_signatures),
        number_of_signature_databases=len(signature_databases),
        number_of_interpro_entries=len(interpro_accessions),
        max_signature_coverage=max(coverages),
        signature_databases=";".join(sorted(signature_databases)),
        interpro_accessions=";".join(sorted(interpro_accessions))
        if interpro_accessions
        else None,
        interpro_descriptions=";".join(sorted(interpro_descriptions))
        if interpro_descriptions
        else None,
    )

def create_complete_domain_summaries(
    protein_ids: list[str],
    hits: list[DomainHit],
) -> list[DomainSummary]:
    """
    Create domain summaries for every protein in the original input.

    Proteins with InterProScan matches receive summarized
    domain/signature evidence.

    Proteins with no reported InterProScan matches are retained
    with explicit missing domain evidence.
    """

    hits_by_protein = {}

    for hit in hits:
        if hit.protein_id not in hits_by_protein:
            hits_by_protein[hit.protein_id] = []

        hits_by_protein[hit.protein_id].append(hit)

    summaries = []

    for protein_id in protein_ids:

        if protein_id in hits_by_protein:
            summary = summarize_domains(
                hits_by_protein[protein_id]
            )

        else:
            summary = DomainSummary(
                protein_id=protein_id,
                has_domain_evidence=False,
                number_of_matches=0,
                number_of_unique_signatures=0,
                number_of_signature_databases=0,
                number_of_interpro_entries=0,
                max_signature_coverage=None,
                signature_databases=None,
                interpro_accessions=None,
                interpro_descriptions=None,
            )

        summaries.append(summary)

    return summaries

def write_domain_summary(
    summaries: list[DomainSummary],
    output_path: str,
) -> None:
    """
    Write protein-level InterProScan evidence to a tab-separated file.

    Missing measurements are written as NA.
    """

    output_path = Path(output_path)

    output_path.parent.mkdir(
        parents=True,
        exist_ok=True,
    )

    header = [
        "protein_id",
        "has_domain_evidence",
        "number_of_matches",
        "number_of_unique_signatures",
        "number_of_signature_databases",
        "number_of_interpro_entries",
        "max_signature_coverage",
        "signature_databases",
        "interpro_accessions",
        "interpro_descriptions",
    ]

    with output_path.open("w") as output_file:
        output_file.write("\t".join(header) + "\n")

        for summary in summaries:

            values = [
                summary.protein_id,
                str(summary.has_domain_evidence),
                str(summary.number_of_matches),
                str(summary.number_of_unique_signatures),
                str(summary.number_of_signature_databases),
                str(summary.number_of_interpro_entries),
                (
                    str(summary.max_signature_coverage)
                    if summary.max_signature_coverage is not None
                    else "NA"
                ),
                (
                    summary.signature_databases
                    if summary.signature_databases is not None
                    else "NA"
                ),
                (
                    summary.interpro_accessions
                    if summary.interpro_accessions is not None
                    else "NA"
                ),
                (
                    summary.interpro_descriptions
                    if summary.interpro_descriptions is not None
                    else "NA"
                ),
            ]

            output_file.write(
                "\t".join(values) + "\n"
            )

