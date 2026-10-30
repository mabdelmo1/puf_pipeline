import argparse
import csv
from pathlib import Path


UNKNOWN_TERMS = (
    "uncharacterized",
    "unknown function",
    "hypothetical",
    "domain of unknown function",
    "duf",
    "upf",
)


def as_float(value):
    try:
        if value in ("", "NA", "None", None):
            return None
        return float(value)
    except ValueError:
        return None


def as_bool(value):
    return str(value).lower() == "true"


def contains_unknown(text):
    text = (text or "").lower()

    return any(
        term in text
        for term in UNKNOWN_TERMS
    )


def classify_diamond(row):
    """
    Exploratory DIAMOND evidence classification.

    These categories are intended for comparison
    within this project and are not universal
    biological thresholds.
    """

    if not as_bool(
        row["has_homology"]
    ):
        return "no_hit"

    identity = as_float(
        row.get(
            "best_percent_identity"
        )
    )

    qcov = as_float(
        row.get(
            "best_query_coverage"
        )
    )

    scov = as_float(
        row.get(
            "best_subject_coverage"
        )
    )

    if (
        identity is None
        or qcov is None
    ):
        return "uncertain"

    # Strong approximately full-length match
    if (
        identity >= 50
        and qcov >= 80
        and scov is not None
        and scov >= 80
    ):
        return "strong_full_length"

    # Strong match covering most of query,
    # but only part of reference protein
    if (
        identity >= 50
        and qcov >= 80
        and scov is not None
        and scov < 80
    ):
        return "strong_query_partial_subject"

    # Moderate broad homology
    if (
        identity >= 30
        and qcov >= 50
    ):
        return "moderate"

    return "weak_or_partial"


def classify_plm(row):
    """
    Classify PLM neighborhood evidence.

    High cosine similarity by itself is not treated
    as functional confidence. Annotation coverage
    and agreement are also considered.
    """

    if not as_bool(
        row["has_plm_evidence"]
    ):
        return "none"

    top1_name = row.get(
        "plm_top1_protein_name",
        ""
    )

    go_cov = as_float(
        row.get(
            "plm_top10_go_mf_coverage"
        )
    )

    go_agree = as_float(
        row.get(
            "plm_top10_go_mf_agreement"
        )
    )

    ec_cov = as_float(
        row.get(
            "plm_top10_ec_coverage"
        )
    )

    ec_agree = as_float(
        row.get(
            "plm_top10_ec_agreement"
        )
    )

    go_coherent = (
        go_cov is not None
        and go_agree is not None
        and go_cov >= 0.5
        and go_agree >= 0.8
    )

    ec_coherent = (
        ec_cov is not None
        and ec_agree is not None
        and ec_cov >= 0.5
        and ec_agree >= 0.8
    )

    if contains_unknown(
        top1_name
    ):

        if (
            go_coherent
            or ec_coherent
        ):
            return (
                "coherent_but_top1_uncharacterized"
            )

        return "unresolved_neighborhood"

    if (
        go_coherent
        or ec_coherent
    ):
        return "coherent"

    return "mixed"


def comparison_group(
    diamond,
    interpro,
    plm,
):
    """
    Assign broad evidence-comparison groups.

    Proteins that do not fit a clear category remain
    MIXED_OTHER rather than being forced into one.
    """

    strong_diamond = diamond in (
        "strong_full_length",
        "strong_query_partial_subject",
        "moderate",
    )

    weak_diamond = diamond in (
        "weak_or_partial",
        "no_hit",
    )

    informative_interpro = interpro in (
        "informative",
        "mixed_informative",
    )

    weak_interpro = interpro in (
        "none",
        "signature_only",
        "generic_structural",
        "unknown_or_duf",
        "mixed_unresolved",
    )

    # --------------------------------------------------
    # Multiple independent evidence streams converge
    # --------------------------------------------------

    if (
        strong_diamond
        and informative_interpro
        and plm == "coherent"
    ):
        return "CONVERGENT"

    # --------------------------------------------------
    # InterPro contributes information where sequence
    # homology is weak or absent
    # --------------------------------------------------

    if (
        weak_diamond
        and informative_interpro
    ):
        return "DOMAIN_COMPLEMENT"

    # --------------------------------------------------
    # PLM provides coherent evidence where conventional
    # evidence is weak
    # --------------------------------------------------

    if (
        weak_diamond
        and weak_interpro
        and plm == "coherent"
    ):
        return "PLM_COMPLEMENT"

    # --------------------------------------------------
    # Remains unresolved across evidence types
    # --------------------------------------------------

    if (
        weak_diamond
        and weak_interpro
        and plm in (
            "mixed",
            "unresolved_neighborhood",
            "coherent_but_top1_uncharacterized",
            "none",
        )
    ):
        return "UNRESOLVED"

    return "MIXED_OTHER"


def main():

    parser = argparse.ArgumentParser(
        description=(
            "Refine integrated PUF evidence and "
            "assign comparison groups."
        )
    )

    parser.add_argument(
        "--input",
        required=True,
    )

    parser.add_argument(
        "--output",
        required=True,
    )

    args = parser.parse_args()

    with open(
        args.input
    ) as handle:

        reader = csv.DictReader(
            handle,
            delimiter="\t",
        )

        rows = list(
            reader
        )

        original_fields = list(
            reader.fieldnames
        )

    # InterPro evidence class already comes from
    # domains.py, so do NOT create or overwrite it here.
    output_fields = (
        original_fields
        + [
            "diamond_evidence_class",
            "plm_evidence_class",
            "comparison_group",
        ]
    )

    counts = {}

    for row in rows:

        diamond = classify_diamond(
            row
        )

        # Use the refined classification produced
        # by the InterPro/domain module.
        interpro = row.get(
            "interpro_evidence_class",
            "none",
        )

        plm = classify_plm(
            row
        )

        group = comparison_group(
            diamond,
            interpro,
            plm,
        )

        row[
            "diamond_evidence_class"
        ] = diamond

        row[
            "plm_evidence_class"
        ] = plm

        row[
            "comparison_group"
        ] = group

        counts[group] = (
            counts.get(
                group,
                0,
            )
            + 1
        )

    output = Path(
        args.output
    )

    output.parent.mkdir(
        parents=True,
        exist_ok=True,
    )

    with open(
        output,
        "w",
        newline="",
    ) as handle:

        writer = csv.DictWriter(
            handle,
            fieldnames=output_fields,
            delimiter="\t",
        )

        writer.writeheader()
        writer.writerows(
            rows
        )

    print(
        "Evidence refinement complete."
    )

    print()

    for group, count in sorted(
        counts.items()
    ):
        print(
            f"{group}: {count}"
        )

    print()
    print(
        f"Output: {output}"
    )


if __name__ == "__main__":
    main()
