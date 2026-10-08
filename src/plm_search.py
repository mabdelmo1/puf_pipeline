from pathlib import Path
import heapq
import numpy as np


def cosine_top_neighbors(
    query_npz,
    reference_dir,
    top_k=20,
):
    """
    Find the top-k reference proteins most similar to each query protein
    using cosine similarity.

    Parameters
    ----------
    query_npz : str or Path
        NPZ file containing query protein IDs and ESM-2 embeddings.

    reference_dir : str or Path
        Directory containing the reference embedding chunk NPZ files.

    top_k : int
        Number of nearest neighbors to retain for each query.

    Returns
    -------
    dict
        query_id -> list of (similarity, reference_id)
    """

    query_npz = Path(query_npz)
    reference_dir = Path(reference_dir)

    # -----------------------------
    # Load query embeddings
    # -----------------------------
    query_data = np.load(query_npz, allow_pickle=True)

    query_ids = query_data["protein_ids"]
    query_embeddings = query_data["embeddings"].astype(np.float32)

    if query_embeddings.ndim != 2:
        raise ValueError("Query embeddings must be a 2D matrix.")

    # Normalize query embeddings.
    # After normalization, dot product = cosine similarity.
    query_norms = np.linalg.norm(
        query_embeddings,
        axis=1,
        keepdims=True,
    )

    if np.any(query_norms == 0):
        raise ValueError("Query contains a zero-length embedding vector.")

    query_embeddings = query_embeddings / query_norms

    # One heap for each query protein.
    # Each heap stores the current top-k:
    #
    # (similarity, reference_id)
    heaps = [[] for _ in range(len(query_ids))]

    chunk_files = sorted(
        reference_dir.glob("chunk_*_embeddings.npz")
    )

    if not chunk_files:
        raise FileNotFoundError(
            f"No reference embedding chunks found in {reference_dir}"
        )

    print(f"Query proteins: {len(query_ids)}")
    print(f"Reference chunks: {len(chunk_files)}")
    print(f"Top-k: {top_k}")
    print()

    # -----------------------------
    # Search reference chunks
    # -----------------------------
    for chunk_number, chunk_path in enumerate(chunk_files, start=1):

        data = np.load(chunk_path, allow_pickle=True)

        reference_ids = data["protein_ids"]
        reference_embeddings = data["embeddings"].astype(np.float32)

        if reference_embeddings.ndim != 2:
            raise ValueError(
                f"Reference embeddings in {chunk_path} are not 2D."
            )

        # Normalize reference vectors.
        reference_norms = np.linalg.norm(
            reference_embeddings,
            axis=1,
            keepdims=True,
        )

        if np.any(reference_norms == 0):
            raise ValueError(
                f"Zero-length embedding found in {chunk_path}"
            )

        reference_embeddings = (
            reference_embeddings / reference_norms
        )

        # Matrix multiplication:
        #
        # query matrix:      Q x 1280
        # reference matrix:  R x 1280
        #
        # result:
        # Q x R cosine similarity matrix
        similarities = (
            query_embeddings @ reference_embeddings.T
        )

        # Process each query independently.
        for q_idx in range(len(query_ids)):

            scores = similarities[q_idx]

            # We only need the best top_k proteins
            # from this chunk.
            local_k = min(top_k, len(scores))

            candidate_indices = np.argpartition(
                scores,
                -local_k,
            )[-local_k:]

            for ref_idx in candidate_indices:

                similarity = float(scores[ref_idx])
                reference_id = str(reference_ids[ref_idx])

                item = (similarity, reference_id)

                if len(heaps[q_idx]) < top_k:
                    heapq.heappush(
                        heaps[q_idx],
                        item,
                    )

                elif similarity > heaps[q_idx][0][0]:
                    heapq.heapreplace(
                        heaps[q_idx],
                        item,
                    )

        print(
            f"Processed chunk "
            f"{chunk_number}/{len(chunk_files)}: "
            f"{chunk_path.name}"
        )

    # -----------------------------
    # Sort final neighbors
    # -----------------------------
    results = {}

    for q_idx, query_id in enumerate(query_ids):

        neighbors = sorted(
            heaps[q_idx],
            key=lambda x: x[0],
            reverse=True,
        )

        results[str(query_id)] = neighbors

    return results
