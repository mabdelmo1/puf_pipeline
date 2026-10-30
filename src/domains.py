from dataclasses import dataclass
from pathlib import Path


# ============================================================
# Text patterns used for exploratory evidence classification
# ============================================================

UNKNOWN_TERMS = (
    "uncharacterized",
    "unknown function",
    "domain of unknown function",
    "duf",
    "upf",
    "hypothetical",
)

GENERIC_TERMS = (
    "superfamily",
    "fold",
    "structural",
    "coiled-coil",
    "coiled coil",
    "low complexity",
    "low-complexity",
    "transmembrane",
    "membrane region",
    "repeat",
)

FUNCTIONAL_TERMS = (
    "enzyme",
    "synthase",
    "synthetase",
    "kinase",
    "phosphatase",
    "protease",
    "peptidase",
    "hydrolase",
    "oxidase",
    "reductase",
    "dehydrogenase",
    "transferase",
    "transporter",
    "binding protein",
    "ribosomal",
    "chaperone",
    "transcription",
    "regulator",
    "rna-binding",
    "dna-binding",
)


@dataclass
class DomainHit:
    """
    One protein signature/domain match reported by InterProScan.
    """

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
    """
    Protein-level summary of InterProScan evidence.
    """

    protein_id: str
    has_domain_evidence: bool

    number_of_matches: int
    number_of_unique_signatures: int
    number_of_signature_databases: int
    number_of_interpro_entries: int

    max_signature_coverage: float | None

    number_informative_matches: int
    number_unknown_matches: int
    number_generic_matches: int
    number_other_matches: int

    has_informative_domain: bool
    has_unknown_or_duf: bool
    has_generic_structural_evidence: bool

    interpro_evidence_class: str

    signature_databases: str | None
    interpro_accessions: str | None
    interpro_descriptions: str | None
    signature_descriptions: str | None


def normalize_text(value):
    """
    Convert missing or placeholder values into
    a normalized lowercase string.
    """

    if value is None:
        return ""

    value = str(value).strip()

    if value in ("", "-", "NA"):
        return ""

    return value.lower()


def contains_term(
    text,
    terms,
):
    """
    Return True if any term occurs in text.
    """

    text = normalize_text(text)

    return any(
        term in text
        for term in terms
    )


def calculate_signature_coverage(
    hit: DomainHit,
) -> float:
    """
    Calculate how much of the protein sequence is
    covered by one InterProScan signature match.
    """

    if hit.sequence_length <= 0:
        raise ValueError(
            f"Sequence length must be > 0 for "
            f"{hit.protein_id}"
        )

    aligned_length = (
        abs(hit.end - hit.start) + 1
    )

    return (
        aligned_length
        / hit.sequence_length
    ) * 100.0


def classify_domain_hit(
    hit: DomainHit,
) -> str:
    """
    Assign an exploratory evidence type to one
    InterProScan match.

    Classes:

        informative
        unknown_or_duf
        generic
        other

    This classification is intended for evidence
    organization, not as a universal biological
    confidence system.
    """

    combined_text = " ".join(
        [
            hit.signature_description or "",
            hit.interpro_description or "",
        ]
    )

    # --------------------------------------------------------
    # Unknown/DUF evidence
    # --------------------------------------------------------

    if contains_term(
        combined_text,
        UNKNOWN_TERMS,
    ):
        return "unknown_or_duf"

    # --------------------------------------------------------
    # Generic structural evidence
    # --------------------------------------------------------

    if contains_term(
        combined_text,
        GENERIC_TERMS,
    ):
        return "generic"

    # --------------------------------------------------------
    # Stronger evidence of a named family/function
    #
    # An InterPro entry with a non-generic description
    # is treated as informative even if it does not contain
    # one of the explicit functional keywords.
    # --------------------------------------------------------

    if (
        hit.interpro_accession is not None
        and hit.interpro_description is not None
    ):
        return "informative"

    # --------------------------------------------------------
    # Signature descriptions that explicitly indicate a
    # named biological role can also be informative.
    # --------------------------------------------------------

    if contains_term(
        combined_text,
        FUNCTIONAL_TERMS,
    ):
        return "informative"

    return "other"


def classify_domain_summary(
    informative_count,
    unknown_count,
    generic_count,
    other_count,
):
    """
    Assign a protein-level InterPro evidence class.

    Clear categories are retained separately rather
    than forcing every protein into "informative".
    """

    total = (
        informative_count
        + unknown_count
        + generic_count
        + other_count
    )

    if total == 0:
        return "none"

    # Informative evidence plus other evidence types.
    if (
        informative_count > 0
        and (
            unknown_count > 0
            or generic_count > 0
            or other_count > 0
        )
    ):
        return "mixed_informative"

    if informative_count > 0:
        return "informative"

    if (
        unknown_count > 0
        and generic_count == 0
        and other_count == 0
    ):
        return "unknown_or_duf"

    if (
        generic_count > 0
        and unknown_count == 0
        and other_count == 0
    ):
        return "generic_structural"

    if (
        unknown_count > 0
        or generic_count > 0
    ):
        return "mixed_unresolved"

    return "signature_only"


def parse_interproscan_results(
    result_path: str,
) -> list[DomainHit]:
    """
    Parse InterProScan TSV output into DomainHit objects.

    Expected 15-column InterProScan TSV:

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

    result_path = Path(
        result_path
    )

    if not result_path.exists():
        raise FileNotFoundError(
            f"InterProScan result file not found: "
            f"{result_path}"
        )

    hits = []

    with result_path.open(
        "r"
    ) as result_file:

        for line_number, line in enumerate(
            result_file,
            start=1,
        ):

            line = line.rstrip(
                "\n"
            )

            if not line:
                continue

            fields = line.split(
                "\t"
            )

            if len(fields) != 15:
                raise ValueError(
                    f"Expected 15 InterProScan columns, "
                    f"found {len(fields)} on "
                    f"line {line_number}."
                )

            interpro_accession = (
                None
                if fields[11] == "-"
                else fields[11]
            )

            interpro_description = (
                None
                if fields[12] == "-"
                else fields[12]
            )

            go_terms = (
                None
                if fields[13] == "-"
                else fields[13]
            )

            pathways = (
                None
                if fields[14] == "-"
                else fields[14]
            )

            hit = DomainHit(
                protein_id=fields[0],
                sequence_md5=fields[1],
                sequence_length=int(
                    fields[2]
                ),
                analysis=fields[3],
                signature_accession=fields[4],
                signature_description=fields[5],
                start=int(
                    fields[6]
                ),
                end=int(
                    fields[7]
                ),
                signature_score=fields[8],
                status=fields[9],
                date=fields[10],
                interpro_accession=(
                    interpro_accession
                ),
                interpro_description=(
                    interpro_description
                ),
                go_terms=go_terms,
                pathways=pathways,
            )

            hits.append(
                hit
            )

    return hits


def summarize_domains(
    hits: list[DomainHit],
) -> DomainSummary:
    """
    Summarize InterProScan matches for one protein.

    The summary preserves quantitative evidence while
    also separating informative, unknown/DUF, generic,
    and other signature evidence.
    """

    if not hits:
        raise ValueError(
            "Cannot summarize an empty list "
            "of domain hits."
        )

    protein_ids = {
        hit.protein_id
        for hit in hits
    }

    if len(protein_ids) != 1:
        raise ValueError(
            "summarize_domains expects hits "
            "from exactly one protein."
        )

    protein_id = (
        hits[0].protein_id
    )

    unique_signatures = {
        (
            hit.analysis,
            hit.signature_accession,
        )
        for hit in hits
    }

    signature_databases = {
        hit.analysis
        for hit in hits
    }

    interpro_accessions = {
        hit.interpro_accession
        for hit in hits
        if hit.interpro_accession
        is not None
    }

    interpro_descriptions = {
        hit.interpro_description
        for hit in hits
        if hit.interpro_description
        is not None
    }

    signature_descriptions = {
        hit.signature_description
        for hit in hits
        if (
            hit.signature_description
            not in (
                "",
                "-",
            )
        )
    }

    coverages = [
        calculate_signature_coverage(
            hit
        )
        for hit in hits
    ]

    hit_classes = [
        classify_domain_hit(
            hit
        )
        for hit in hits
    ]

    informative_count = (
        hit_classes.count(
            "informative"
        )
    )

    unknown_count = (
        hit_classes.count(
            "unknown_or_duf"
        )
    )

    generic_count = (
        hit_classes.count(
            "generic"
        )
    )

    other_count = (
        hit_classes.count(
            "other"
        )
    )

    evidence_class = (
        classify_domain_summary(
            informative_count,
            unknown_count,
            generic_count,
            other_count,
        )
    )

    return DomainSummary(
        protein_id=protein_id,

        has_domain_evidence=True,

        number_of_matches=len(
            hits
        ),

        number_of_unique_signatures=len(
            unique_signatures
        ),

        number_of_signature_databases=len(
            signature_databases
        ),

        number_of_interpro_entries=len(
            interpro_accessions
        ),

        max_signature_coverage=max(
            coverages
        ),

        number_informative_matches=(
            informative_count
        ),

        number_unknown_matches=(
            unknown_count
        ),

        number_generic_matches=(
            generic_count
        ),

        number_other_matches=(
            other_count
        ),

        has_informative_domain=(
            informative_count > 0
        ),

        has_unknown_or_duf=(
            unknown_count > 0
        ),

        has_generic_structural_evidence=(
            generic_count > 0
        ),

        interpro_evidence_class=(
            evidence_class
        ),

        signature_databases=(
            ";".join(
                sorted(
                    signature_databases
                )
            )
        ),

        interpro_accessions=(
            ";".join(
                sorted(
                    interpro_accessions
                )
            )
            if interpro_accessions
            else None
        ),

        interpro_descriptions=(
            ";".join(
                sorted(
                    interpro_descriptions
                )
            )
            if interpro_descriptions
            else None
        ),

        signature_descriptions=(
            ";".join(
                sorted(
                    signature_descriptions
                )
            )
            if signature_descriptions
            else None
        ),
    )


def create_complete_domain_summaries(
    protein_ids: list[str],
    hits: list[DomainHit],
) -> list[DomainSummary]:
    """
    Create domain summaries for every protein in
    the original FASTA.

    Proteins with no InterProScan matches are retained
    explicitly rather than removed.
    """

    hits_by_protein = {}

    for hit in hits:

        if (
            hit.protein_id
            not in hits_by_protein
        ):
            hits_by_protein[
                hit.protein_id
            ] = []

        hits_by_protein[
            hit.protein_id
        ].append(
            hit
        )

    summaries = []

    for protein_id in protein_ids:

        if (
            protein_id
            in hits_by_protein
        ):

            summary = (
                summarize_domains(
                    hits_by_protein[
                        protein_id
                    ]
                )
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

                number_informative_matches=0,
                number_unknown_matches=0,
                number_generic_matches=0,
                number_other_matches=0,

                has_informative_domain=False,
                has_unknown_or_duf=False,
                has_generic_structural_evidence=False,

                interpro_evidence_class="none",

                signature_databases=None,
                interpro_accessions=None,
                interpro_descriptions=None,
                signature_descriptions=None,
            )

        summaries.append(
            summary
        )

    return summaries


def write_domain_summary(
    summaries: list[DomainSummary],
    output_path: str,
) -> None:
    """
    Write protein-level InterProScan evidence
    to a TSV file.
    """

    output_path = Path(
        output_path
    )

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

        "number_informative_matches",
        "number_unknown_matches",
        "number_generic_matches",
        "number_other_matches",

        "has_informative_domain",
        "has_unknown_or_duf",
        "has_generic_structural_evidence",

        "interpro_evidence_class",

        "signature_databases",
        "interpro_accessions",
        "interpro_descriptions",
        "signature_descriptions",
    ]

    with output_path.open(
        "w"
    ) as output_file:

        output_file.write(
            "\t".join(
                header
            )
            + "\n"
        )

        for summary in summaries:

            values = [
                summary.protein_id,

                str(
                    summary.has_domain_evidence
                ),

                str(
                    summary.number_of_matches
                ),

                str(
                    summary.number_of_unique_signatures
                ),

                str(
                    summary.number_of_signature_databases
                ),

                str(
                    summary.number_of_interpro_entries
                ),

                (
                    str(
                        summary.max_signature_coverage
                    )
                    if (
                        summary.max_signature_coverage
                        is not None
                    )
                    else "NA"
                ),

                str(
                    summary.number_informative_matches
                ),

                str(
                    summary.number_unknown_matches
                ),

                str(
                    summary.number_generic_matches
                ),

                str(
                    summary.number_other_matches
                ),

                str(
                    summary.has_informative_domain
                ),

                str(
                    summary.has_unknown_or_duf
                ),

                str(
                    summary.has_generic_structural_evidence
                ),

                summary.interpro_evidence_class,

                (
                    summary.signature_databases
                    if (
                        summary.signature_databases
                        is not None
                    )
                    else "NA"
                ),

                (
                    summary.interpro_accessions
                    if (
                        summary.interpro_accessions
                        is not None
                    )
                    else "NA"
                ),

                (
                    summary.interpro_descriptions
                    if (
                        summary.interpro_descriptions
                        is not None
                    )
                    else "NA"
                ),

                (
                    summary.signature_descriptions
                    if (
                        summary.signature_descriptions
                        is not None
                    )
                    else "NA"
                ),
            ]

            output_file.write(
                "\t".join(
                    values
                )
                + "\n"
            )
