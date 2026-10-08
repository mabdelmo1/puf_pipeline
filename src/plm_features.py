import csv
import re
import statistics
from collections import Counter, defaultdict


def load_annotated_neighbors(input_file):
    """
    Load annotated PLM neighbors and group them by query protein.

    Returns
    -------
    dict
        query_id -> list of neighbor rows sorted by rank
    """

    grouped = defaultdict(list)

    with open(input_file, newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")

        for row in reader:
            row["rank"] = int(row["rank"])
            row["cosine_similarity"] = float(
                row["cosine_similarity"]
            )

            grouped[row["query_id"]].append(row)

    for query_id in grouped:
        grouped[query_id].sort(
            key=lambda row: row["rank"]
        )

    return grouped


def mean_top_k(scores, k):
    """
    Calculate mean similarity among the top-k neighbors.

    If fewer than k neighbors are available, use all
    available neighbors.
    """

    selected = scores[:k]

    if not selected:
        return None

    return statistics.mean(selected)


def normalize_ec(ec_value):
    """
    Clean an EC annotation.

    Returns None when the reference protein has no
    usable EC annotation.
    """

    if ec_value is None:
        return None

    ec_value = ec_value.strip()

    if not ec_value:
        return None

    return ec_value

def calculate_ec_agreement(rows, k):
    """
    Calculate exact EC annotation agreement among the
    top-k PLM neighbors.

    coverage:
        Fraction of the top-k neighbors that have an
        EC annotation.

    agreement:
        Fraction of EC-annotated neighbors carrying
        the most frequent exact EC annotation.

    If multiple EC annotations are tied for the highest
    count, all tied annotations are retained and separated
    by semicolons.

    Important:
        Agreement is NOT a probability that the query
        protein has that function. It only measures
        consistency among neighboring reference proteins.
    """

    selected = rows[:k]

    if not selected:
        return {
            "dominant_ec": None,
            "coverage": 0.0,
            "agreement": None,
            "annotated_count": 0,
            "neighbor_count": 0,
        }

    ec_values = []

    for row in selected:
        ec = normalize_ec(
            row.get("EC number")
        )

        if ec is not None:
            ec_values.append(ec)

    neighbor_count = len(selected)
    annotated_count = len(ec_values)

    coverage = (
        annotated_count / neighbor_count
    )

    if not ec_values:
        return {
            "dominant_ec": None,
            "coverage": coverage,
            "agreement": None,
            "annotated_count": annotated_count,
            "neighbor_count": neighbor_count,
        }

    counts = Counter(ec_values)

    dominant_count = max(
        counts.values()
    )

    dominant_ecs = sorted(
        ec
        for ec, count in counts.items()
        if count == dominant_count
    )

    dominant_ec = ";".join(
        dominant_ecs
    )

    agreement = (
        dominant_count / annotated_count
    )

    return {
        "dominant_ec": dominant_ec,
        "coverage": coverage,
        "agreement": agreement,
        "annotated_count": annotated_count,
        "neighbor_count": neighbor_count,
    }

def extract_go_ids(go_mf_value):
    """
    Extract GO identifiers from a molecular-function
    annotation string.

    Example
    -------
    'homoserine O-acetyltransferase activity [GO:0004414];
     homoserine O-succinyltransferase activity [GO:0008899]'

    becomes:

    {'GO:0004414', 'GO:0008899'}
    """

    if go_mf_value is None:
        return set()

    return set(
        re.findall(
            r"GO:\d{7}",
            go_mf_value
        )
    )


def calculate_go_mf_agreement(rows, k):
    """
    Calculate GO molecular-function neighborhood agreement.

    coverage:
        Fraction of top-k neighbors having at least one
        GO molecular-function annotation.

    agreement:
        Fraction of GO-MF-annotated neighbors containing
        the most frequently observed GO-MF term.

    A protein carrying multiple GO-MF terms contributes
    once to each distinct term that it carries.

    If multiple GO-MF terms are tied for the highest
    count, all tied terms are retained and separated
    by semicolons.

    Important:
        Agreement measures neighborhood consistency.
        It is not a probability that the query protein
        possesses that molecular function.
    """

    selected = rows[:k]

    if not selected:
        return {
            "dominant_go_mf": None,
            "coverage": 0.0,
            "agreement": None,
            "annotated_count": 0,
            "neighbor_count": 0,
        }

    go_sets = []

    for row in selected:
        terms = extract_go_ids(
            row.get(
                "Gene Ontology (molecular function)"
            )
        )

        if terms:
            go_sets.append(terms)

    neighbor_count = len(selected)
    annotated_count = len(go_sets)

    coverage = (
        annotated_count / neighbor_count
    )

    if not go_sets:
        return {
            "dominant_go_mf": None,
            "coverage": coverage,
            "agreement": None,
            "annotated_count": annotated_count,
            "neighbor_count": neighbor_count,
        }

    counts = Counter()

    for terms in go_sets:
        for term in terms:
            counts[term] += 1

    dominant_count = max(
        counts.values()
    )

    dominant_go_terms = sorted(
        term
        for term, count in counts.items()
        if count == dominant_count
    )

    dominant_go_mf = ";".join(
        dominant_go_terms
    )

    agreement = (
        dominant_count / annotated_count
    )

    return {
        "dominant_go_mf": dominant_go_mf,
        "coverage": coverage,
        "agreement": agreement,
        "annotated_count": annotated_count,
        "neighbor_count": neighbor_count,
    }

def calculate_similarity_features(rows):
    """
    Calculate PLM neighborhood similarity features
    for one query protein.
    """

    if not rows:
        raise ValueError(
            "Cannot calculate PLM features from zero neighbors."
        )

    scores = [
        row["cosine_similarity"]
        for row in rows
    ]

    top1 = scores[0]

    top5_mean = mean_top_k(
        scores,
        5,
    )

    top10_mean = mean_top_k(
        scores,
        10,
    )

    top20_mean = mean_top_k(
        scores,
        20,
    )

    features = {
        "plm_top1_reference":
            rows[0]["reference_id"],

        "plm_top1_protein_name":
            rows[0].get(
                "Protein names",
                "",
            ),

        "plm_top1_ec":
            rows[0].get(
                "EC number",
                "",
            ),

        "plm_top1_similarity":
            top1,

        "plm_top5_mean_similarity":
            top5_mean,

        "plm_top10_mean_similarity":
            top10_mean,

        "plm_top20_mean_similarity":
            top20_mean,

        "plm_top1_rank5_drop":
            (
                top1 - scores[4]
                if len(scores) >= 5
                else None
            ),

        "plm_top1_rank10_drop":
            (
                top1 - scores[9]
                if len(scores) >= 10
                else None
            ),
    }

    return features


def calculate_plm_features(input_file):
    """
    Calculate compact PLM evidence features for every
    query protein in an annotated-neighbor TSV.

    Features include:

    1. Nearest-neighbor information
    2. Top-k similarity summaries
    3. Exact EC annotation agreement
    4. GO molecular-function annotation agreement
    """

    grouped = load_annotated_neighbors(
        input_file
    )

    results = {}

    for query_id, rows in grouped.items():

        # ---------------------------------
        # Similarity evidence
        # ---------------------------------

        features = (
            calculate_similarity_features(
                rows
            )
        )

        # ---------------------------------
        # EC annotation agreement
        # ---------------------------------

        for k in [5, 10]:

            ec = calculate_ec_agreement(
                rows,
                k,
            )

            features[
                f"plm_top{k}_dominant_ec"
            ] = ec["dominant_ec"]

            features[
                f"plm_top{k}_ec_coverage"
            ] = ec["coverage"]

            features[
                f"plm_top{k}_ec_agreement"
            ] = ec["agreement"]

        # ---------------------------------
        # GO molecular-function agreement
        # ---------------------------------

        for k in [5, 10]:

            go = calculate_go_mf_agreement(
                rows,
                k,
            )

            features[
                f"plm_top{k}_dominant_go_mf"
            ] = go["dominant_go_mf"]

            features[
                f"plm_top{k}_go_mf_coverage"
            ] = go["coverage"]

            features[
                f"plm_top{k}_go_mf_agreement"
            ] = go["agreement"]

        results[query_id] = features

    return results


def write_plm_features(results, output_file):
    """
    Write one-row-per-query PLM evidence summary
    to a TSV file.

    Floating-point values are written to six decimal
    places for consistent downstream reporting.
    Missing values are written as empty cells.
    """

    fields = [
        "query_id",

        # Nearest neighbor
        "plm_top1_reference",
        "plm_top1_protein_name",
        "plm_top1_ec",
        "plm_top1_similarity",

        # Similarity neighborhood
        "plm_top5_mean_similarity",
        "plm_top10_mean_similarity",
        "plm_top20_mean_similarity",
        "plm_top1_rank5_drop",
        "plm_top1_rank10_drop",

        # Top-5 EC
        "plm_top5_dominant_ec",
        "plm_top5_ec_coverage",
        "plm_top5_ec_agreement",

        # Top-10 EC
        "plm_top10_dominant_ec",
        "plm_top10_ec_coverage",
        "plm_top10_ec_agreement",

        # Top-5 GO molecular function
        "plm_top5_dominant_go_mf",
        "plm_top5_go_mf_coverage",
        "plm_top5_go_mf_agreement",

        # Top-10 GO molecular function
        "plm_top10_dominant_go_mf",
        "plm_top10_go_mf_coverage",
        "plm_top10_go_mf_agreement",
    ]

    with open(
        output_file,
        "w",
        newline="",
    ) as handle:

        writer = csv.DictWriter(
            handle,
            fieldnames=fields,
            delimiter="\t",
        )

        writer.writeheader()

        for query_id, features in results.items():

            row = {
                "query_id": query_id,
            }

            for key, value in features.items():

                if isinstance(value, float):
                    row[key] = f"{value:.6f}"

                elif value is None:
                    row[key] = ""

                else:
                    row[key] = value

            writer.writerow(row)
