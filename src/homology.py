from dataclasses import dataclass
from pathlib import Path


@dataclass
class HomologyHit:
    """
    One protein-sequence similarity hit reported by DIAMOND.
    """

    query_id: str
    subject_id: str
    percent_identity: float

    alignment_length: int | None
    query_length: int | None
    subject_length: int | None

    query_coverage: float
    subject_coverage: float | None

    evalue: float
    bit_score: float
    subject_title: str


@dataclass
class HomologySummary:
    """
    Protein-level summary of DIAMOND homology evidence.
    """

    query_id: str
    has_homology: bool
    number_of_hits: int

    best_subject_id: str | None
    best_percent_identity: float | None

    best_alignment_length: int | None
    best_query_coverage: float | None
    best_subject_coverage: float | None

    best_evalue: float | None
    best_bit_score: float | None
    best_subject_title: str | None


def calculate_query_coverage(
    qstart,
    qend,
    qlen,
):
    """
    Calculate percentage of the query sequence covered
    by one DIAMOND alignment.

    Formula:

        aligned query span / full query length * 100
    """

    qstart = int(qstart)
    qend = int(qend)
    qlen = int(qlen)

    if qlen <= 0:
        raise ValueError(
            f"Query length must be > 0, found {qlen}"
        )

    aligned_span = (
        abs(qend - qstart) + 1
    )

    coverage = (
        aligned_span / qlen
    ) * 100.0

    return coverage


def calculate_subject_coverage(
    sstart,
    send,
    slen,
):
    """
    Calculate percentage of the subject sequence covered
    by one DIAMOND alignment.

    Formula:

        aligned subject span / full subject length * 100
    """

    sstart = int(sstart)
    send = int(send)
    slen = int(slen)

    if slen <= 0:
        raise ValueError(
            f"Subject length must be > 0, found {slen}"
        )

    aligned_span = (
        abs(send - sstart) + 1
    )

    coverage = (
        aligned_span / slen
    ) * 100.0

    return coverage


def parse_diamond_results(
    result_path: str,
) -> list[HomologyHit]:
    """
    Parse DIAMOND tabular output into HomologyHit objects.

    Two formats are supported.

    --------------------------------------------------
    Legacy 7-column format
    --------------------------------------------------

        qseqid
        sseqid
        pident
        qcovhsp
        evalue
        bitscore
        stitle

    --------------------------------------------------
    Extended 13-column format
    --------------------------------------------------

        qseqid
        sseqid
        pident
        length
        qlen
        slen
        qstart
        qend
        sstart
        send
        evalue
        bitscore
        stitle

    For the 13-column format, both query coverage and
    subject coverage are calculated from alignment
    coordinates and full sequence lengths.
    """

    result_path = Path(
        result_path
    )

    if not result_path.exists():
        raise FileNotFoundError(
            f"DIAMOND result file not found: "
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

            line = line.rstrip("\n")

            if not line:
                continue

            fields = line.split("\t")

            # ---------------------------------
            # Legacy 7-column format
            # ---------------------------------

            if len(fields) == 7:

                query_id = fields[0]
                subject_id = fields[1]

                percent_identity = float(
                    fields[2]
                )

                query_coverage = float(
                    fields[3]
                )

                alignment_length = None
                query_length = None
                subject_length = None
                subject_coverage = None

                evalue = float(
                    fields[4]
                )

                bit_score = float(
                    fields[5]
                )

                subject_title = fields[6]

            # ---------------------------------
            # Extended 13-column format
            # ---------------------------------

            elif len(fields) == 13:

                query_id = fields[0]
                subject_id = fields[1]

                percent_identity = float(
                    fields[2]
                )

                alignment_length = int(
                    fields[3]
                )

                query_length = int(
                    fields[4]
                )

                subject_length = int(
                    fields[5]
                )

                qstart = fields[6]
                qend = fields[7]

                sstart = fields[8]
                send = fields[9]

                query_coverage = (
                    calculate_query_coverage(
                        qstart,
                        qend,
                        query_length,
                    )
                )

                subject_coverage = (
                    calculate_subject_coverage(
                        sstart,
                        send,
                        subject_length,
                    )
                )

                evalue = float(
                    fields[10]
                )

                bit_score = float(
                    fields[11]
                )

                subject_title = fields[12]

            else:
                raise ValueError(
                    f"Line {line_number}: expected "
                    f"7 or 13 DIAMOND columns, "
                    f"found {len(fields)}"
                )

            hit = HomologyHit(
                query_id=query_id,
                subject_id=subject_id,
                percent_identity=percent_identity,
                alignment_length=alignment_length,
                query_length=query_length,
                subject_length=subject_length,
                query_coverage=query_coverage,
                subject_coverage=subject_coverage,
                evalue=evalue,
                bit_score=bit_score,
                subject_title=subject_title,
            )

            hits.append(
                hit
            )

    return hits


def summarize_homology(
    hits: list[HomologyHit],
) -> HomologySummary:
    """
    Summarize DIAMOND hits for one query protein.

    The best hit is defined as the hit with the
    highest bit score.

    This summarizes quantitative homology evidence.
    It does NOT assign a biological confidence class
    or claim a protein function.
    """

    if not hits:
        raise ValueError(
            "Cannot summarize an empty list "
            "of homology hits."
        )

    query_ids = {
        hit.query_id
        for hit in hits
    }

    if len(query_ids) != 1:
        raise ValueError(
            "summarize_homology expects hits "
            "from exactly one query protein."
        )

    best_hit = max(
        hits,
        key=lambda hit: hit.bit_score,
    )

    return HomologySummary(
        query_id=best_hit.query_id,
        has_homology=True,
        number_of_hits=len(hits),

        best_subject_id=best_hit.subject_id,

        best_percent_identity=(
            best_hit.percent_identity
        ),

        best_alignment_length=(
            best_hit.alignment_length
        ),

        best_query_coverage=(
            best_hit.query_coverage
        ),

        best_subject_coverage=(
            best_hit.subject_coverage
        ),

        best_evalue=best_hit.evalue,
        best_bit_score=best_hit.bit_score,

        best_subject_title=(
            best_hit.subject_title
        ),
    )


def summarize_all_queries(
    hits: list[HomologyHit],
) -> list[HomologySummary]:
    """
    Group DIAMOND hits by query protein and summarize
    each query independently.

    Only proteins appearing in the DIAMOND result
    file are represented by this function.
    """

    hits_by_query = {}

    for hit in hits:

        if hit.query_id not in hits_by_query:
            hits_by_query[
                hit.query_id
            ] = []

        hits_by_query[
            hit.query_id
        ].append(
            hit
        )

    summaries = []

    for query_hits in (
        hits_by_query.values()
    ):

        summary = summarize_homology(
            query_hits
        )

        summaries.append(
            summary
        )

    return summaries


def create_complete_homology_summaries(
    protein_ids: list[str],
    hits: list[HomologyHit],
) -> list[HomologySummary]:
    """
    Create homology summaries for every protein
    in the original input.

    Proteins with DIAMOND hits receive their
    quantitative homology evidence.

    Proteins with no reported DIAMOND hits are
    retained with:

        has_homology = False
        number_of_hits = 0
        best-hit measurements = None
    """

    hits_by_query = {}

    for hit in hits:

        if hit.query_id not in hits_by_query:
            hits_by_query[
                hit.query_id
            ] = []

        hits_by_query[
            hit.query_id
        ].append(
            hit
        )

    summaries = []

    for protein_id in protein_ids:

        if protein_id in hits_by_query:

            summary = summarize_homology(
                hits_by_query[
                    protein_id
                ]
            )

        else:

            summary = HomologySummary(
                query_id=protein_id,
                has_homology=False,
                number_of_hits=0,
                best_subject_id=None,
                best_percent_identity=None,
                best_alignment_length=None,
                best_query_coverage=None,
                best_subject_coverage=None,
                best_evalue=None,
                best_bit_score=None,
                best_subject_title=None,
            )

        summaries.append(
            summary
        )

    return summaries


def write_homology_summary(
    summaries: list[HomologySummary],
    output_path: str,
) -> None:
    """
    Write protein-level homology evidence to
    a tab-separated file.

    Missing measurements for proteins with no
    DIAMOND hit are written as NA.
    """

    output_path = Path(
        output_path
    )

    header = [
        "protein_id",
        "has_homology",
        "number_of_hits",
        "best_subject_id",
        "best_percent_identity",
        "best_alignment_length",
        "best_query_coverage",
        "best_subject_coverage",
        "best_evalue",
        "best_bit_score",
        "best_subject_title",
    ]

    with output_path.open(
        "w"
    ) as output_file:

        output_file.write(
            "\t".join(header)
            + "\n"
        )

        for summary in summaries:

            row = [
                summary.query_id,

                str(
                    summary.has_homology
                ),

                str(
                    summary.number_of_hits
                ),

                (
                    summary.best_subject_id
                    if summary.best_subject_id
                    is not None
                    else "NA"
                ),

                (
                    str(
                        summary.best_percent_identity
                    )
                    if summary.best_percent_identity
                    is not None
                    else "NA"
                ),

                (
                    str(
                        summary.best_alignment_length
                    )
                    if summary.best_alignment_length
                    is not None
                    else "NA"
                ),

                (
                    str(
                        summary.best_query_coverage
                    )
                    if summary.best_query_coverage
                    is not None
                    else "NA"
                ),

                (
                    str(
                        summary.best_subject_coverage
                    )
                    if summary.best_subject_coverage
                    is not None
                    else "NA"
                ),

                (
                    str(
                        summary.best_evalue
                    )
                    if summary.best_evalue
                    is not None
                    else "NA"
                ),

                (
                    str(
                        summary.best_bit_score
                    )
                    if summary.best_bit_score
                    is not None
                    else "NA"
                ),

                (
                    summary.best_subject_title
                    if summary.best_subject_title
                    is not None
                    else "NA"
                ),
            ]

            output_file.write(
                "\t".join(row)
                + "\n"
            )
