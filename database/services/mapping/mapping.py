"""
Created on 12/11/2026


This file implements main functions to map a query sequence on the pangenome graph
Main algorithm steps :

1. Retrieves kmer of the query in the graph kmer indexes
2. Filter the detected nodes to have a minimum query coverage or a minimum node coverage
3. Selects seeds (with a maximum seeds parameters set by default to 10000):
    3.a Select the best query coverage nodes (only for nodes with sufficient query coverage)
    3.b Select the nodes with higher node coverage to complet the max_seeds seeds
4. For each seed compute a synteny score (with a LIS algorithm)
5. Cluster seeds by genomic distance for each genome
6. Merge clustered if they share a minimum of common nodes (set by default to 20%) => regions
7. Chains clustered nodes
8. Compute a global synteny score on each region and general statistics

Notes
----------
- Small kmer are used (13 by default and max 15) to detect small nodes and to be resilient to mutations
"""
import logging
import time

import numpy as np

from database.services.mapping.index_kmer_requests import get_encoded_kmer_node_counts_batch, get_node_sizes_batch, encode_kmers
from database.services.neo4j_requests import get_nodes_from_sequence_id, get_sequence_from_ids

from database.services.mapping.Query import Query
from database.services.mapping.Seed import Seed, calculate_chains_numba
from database.services.mapping.chaining import build_chain

logger = logging.getLogger("panabyss_logger")


"""
Select seed indices based on query coverage, node coverage, and node size.

Nodes passing the minimum k-mer count and at least one coverage
threshold are retained as candidates.

Selection is performed in three priority levels:

1. Nodes meeting the query coverage threshold have the highest
   priority. They are ranked by decreasing query coverage, with
   node coverage as a secondary criterion. For this step a minimal
   kmer max is set to avoid selection of big nodes when searching
   small query.

2. Remaining medium and large nodes, together with small nodes
   having sufficient k-mer support, are ranked by decreasing
   node coverage.

3. If slots are still available, the remaining small nodes are
   selected, also ranked by decreasing node coverage.

The selection stops when max_selected_seeds is reached or when
no more candidates are available.

Parameters
----------
node_coverage : np.ndarray
    Node coverage percentages.
query_coverage : np.ndarray
    Query coverage percentages.
valid_counts : np.ndarray
    Number of query k-mers found in each node.
node_sizes : np.ndarray
    Sizes of the corresponding nodes.
k : int
    K-mer length, used to calculate the minimum k-mer support
    required for small nodes.
min_node_coverage : float
    Minimum node coverage percentage required to retain a node
    and used to calculate the minimum k-mer support for small nodes.
min_query_coverage : float
    Minimum query coverage percentage required to retain a node
    and qualify it for priority selection.
max_selected_seeds : int
    Maximum number of selected nodes.
min_kmer_matches : int, optional
    Minimum number of query k-mers required for a node to be
    retained as a candidate. Default is 2.
reference_node_size : int, optional
    Reference node size used to calculate the minimum k-mer
    support required for small nodes. Default is 150.
small_node_limit : int, optional
    Node size threshold below which a node is considered small.
    Default is 155.
timings : bool, optional
    If True, print selection statistics. Default is False.

Returns
-------
candidate_indices : np.ndarray
    Indices of nodes passing the initial candidate filters.
selected_indices : np.ndarray
    Indices of selected nodes relative to candidate_indices,
    ordered by selection priority.
"""
def select_seed_indices(
    node_coverage,
    query_coverage,
    valid_counts,
    node_sizes,
    query_kmer_count,
    k,
    min_node_coverage,
    min_query_coverage,
    max_selected_seeds,
    min_kmer_matches=2,
    reference_node_size=150,
    small_node_limit=155,
    timings=False,
):

    empty = np.empty(0, dtype=np.int64)

    if max_selected_seeds <= 0 or len(node_coverage) == 0:
        return empty, empty

    if query_kmer_count <= 0:
        return empty, empty

    # --------------------------------------------------------
    # Adaptive query coverage threshold
    # --------------------------------------------------------

    min_query_matches = min(query_kmer_count, max(100,int(np.ceil(query_kmer_count * min_query_coverage / 100.0))))

    adaptive_min_query_coverage = 100.0 * min_query_matches / query_kmer_count

    # --------------------------------------------------------
    # Initial candidate filtering
    # --------------------------------------------------------

    # Small nodes must contain at least min_query_matches
    # distinct query k-mers.
    small_nodes_mask = node_sizes < 1000

    # --------------------------------------------------------
    # Initial candidate filtering
    # --------------------------------------------------------

    count_mask = valid_counts >= min_kmer_matches

    coverage_mask = (
            (node_coverage >= min_node_coverage)
            | (query_coverage >= adaptive_min_query_coverage)
    )

    candidate_mask = count_mask & coverage_mask

    candidate_indices = np.flatnonzero(candidate_mask)

    if len(candidate_indices) == 0:
        return candidate_indices, empty

    candidate_node_coverage = node_coverage[candidate_indices]
    candidate_query_coverage = query_coverage[candidate_indices]
    candidate_valid_counts = valid_counts[candidate_indices]
    candidate_node_sizes = node_sizes[candidate_indices]

    if timings:
        print("\n--- DEBUG INITIAL FILTER ---")
        print("Query unique k-mers:", query_kmer_count)
        print("Original min_query_coverage:", min_query_coverage)
        print("Adaptive min_query_coverage:", adaptive_min_query_coverage)
        print("Adaptive min_query_matches:", min_query_matches)
        print("Candidates:", len(candidate_indices))

        print(
            "Priority 1:",
            np.sum(
                candidate_query_coverage >= adaptive_min_query_coverage
            )
        )

        print(
            "Candidate indices hash:",
            hash(candidate_indices.tobytes())
        )

        print(
            "Candidate query coverage min/max:",
            candidate_query_coverage.min(),
            candidate_query_coverage.max()
        )

    # --------------------------------------------------------
    # Priority 1: Query coverage
    # --------------------------------------------------------

    priority_mask = candidate_query_coverage >= adaptive_min_query_coverage

    priority_indices = np.flatnonzero(priority_mask)

    priority_order = np.lexsort((
        -candidate_node_coverage[priority_indices],
        -candidate_query_coverage[priority_indices],
    ))

    priority_indices = priority_indices[priority_order]
    priority_indices = priority_indices[:max_selected_seeds]

    remaining_slots = max_selected_seeds - len(priority_indices)

    if remaining_slots <= 0:
        return candidate_indices, priority_indices

    # --------------------------------------------------------
    # Calculate minimum k-mer support for small nodes
    # --------------------------------------------------------

    max_reference_kmers = reference_node_size - k + 1

    min_kmer_count = int(np.ceil(max_reference_kmers * min_node_coverage / 100.0))

    # --------------------------------------------------------
    # Priority 2: Medium/large nodes + reliable small nodes
    # --------------------------------------------------------

    remaining_mask = ~priority_mask

    large_nodes_mask = candidate_node_sizes >= small_node_limit

    reliable_small_nodes_mask = (
        (candidate_node_sizes < small_node_limit)
        & (candidate_valid_counts >= min_kmer_count)
    )

    second_priority_mask = (
        remaining_mask
        & (large_nodes_mask | reliable_small_nodes_mask)
    )

    second_priority_indices = np.flatnonzero(second_priority_mask)

    second_priority_order = np.argsort(candidate_node_coverage[second_priority_indices])[::-1]

    second_priority_indices = second_priority_indices[second_priority_order]

    selected_second = second_priority_indices[:remaining_slots]

    remaining_slots -= len(selected_second)

    if timings:
        print("\n--- DEBUG PRIORITY 2 ---")
        print("Priority 2 eligible:", np.sum(second_priority_mask))

        print(
            "Priority 2 indices hash:",
            hash(np.flatnonzero(second_priority_mask).tobytes())
        )

    # --------------------------------------------------------
    # Priority 3: Remaining small nodes
    # --------------------------------------------------------

    selected_third = empty

    if remaining_slots > 0:

        remaining_small_mask = remaining_mask& ~second_priority_mask


        remaining_small_indices = np.flatnonzero(remaining_small_mask)

        remaining_small_order = np.argsort(candidate_node_coverage[remaining_small_indices])[::-1]

        remaining_small_indices = remaining_small_indices[remaining_small_order]

        selected_third = remaining_small_indices[:remaining_slots]

    # --------------------------------------------------------
    # Final selection
    # --------------------------------------------------------

    if timings:
        print("Selected second hash:",hash(selected_second.tobytes()))

    selected_indices = np.concatenate((
        priority_indices,
        selected_second,
        selected_third,
    ))

    if timings:
        print("\n------------------------------------")
        print(f"STEP 1 selected:           {len(priority_indices):,}")
        print(f"STEP 2 selected:           {len(selected_second):,}")
        print(f"STEP 3 selected:           {len(selected_third):,}")
        print("------------------------------------")
        print(
            f"FINAL SELECTION:           "
            f"{len(selected_indices):,}/{max_selected_seeds:,}"
        )
        print("====================================\n")

    return candidate_indices, selected_indices

def select_seed_indices_old(
    node_coverage,
    query_coverage,
    valid_counts,
    node_sizes,
    k,
    min_node_coverage,
    min_query_coverage,
    max_selected_seeds,
    min_kmer_matches=2,
    reference_node_size=150,
    small_node_limit=155,
    timings=False,
):

    empty = np.empty(0, dtype=np.int64)

    if max_selected_seeds <= 0 or len(node_coverage) == 0:
        return empty, empty

    # --------------------------------------------------------
    # Initial candidate filtering
    # --------------------------------------------------------

    count_mask = valid_counts >= min_kmer_matches

    coverage_mask = (
        (node_coverage >= min_node_coverage)
        | (query_coverage >= min_query_coverage)
    )

    candidate_mask = count_mask & coverage_mask
    candidate_indices = np.flatnonzero(candidate_mask)


    if len(candidate_indices) == 0:
        return candidate_indices, empty

    candidate_node_coverage = node_coverage[candidate_indices]
    candidate_query_coverage = query_coverage[candidate_indices]
    candidate_valid_counts = valid_counts[candidate_indices]
    candidate_node_sizes = node_sizes[candidate_indices]


    print("\n--- DEBUG INITIAL FILTER ---")
    print("min_query_coverage:", min_query_coverage)
    print("Candidates:", len(candidate_indices))
    print("Priority 1:", np.sum(
        query_coverage[candidate_indices] >= min_query_coverage
    ))

    print("Candidate indices hash:",
          hash(candidate_indices.tobytes()))

    print("Candidate query coverage min/max:",
          candidate_query_coverage.min() if len(candidate_indices) else None,
          candidate_query_coverage.max() if len(candidate_indices) else None)
    # --------------------------------------------------------
    # Priority 1: Query coverage
    # --------------------------------------------------------

    priority_mask = candidate_query_coverage >= min_query_coverage

    priority_indices = np.flatnonzero(priority_mask)

    priority_order = np.lexsort((
        -candidate_node_coverage[priority_indices],
        -candidate_query_coverage[priority_indices],
    ))

    priority_indices = priority_indices[priority_order]
    priority_indices = priority_indices[:max_selected_seeds]

    remaining_slots = max_selected_seeds - len(priority_indices)


    if remaining_slots <= 0:
        return candidate_indices, priority_indices

    # --------------------------------------------------------
    # Calculate minimum k-mer support for small nodes
    # --------------------------------------------------------

    max_reference_kmers = reference_node_size - k + 1

    min_kmer_count = int(np.ceil(max_reference_kmers * min_node_coverage / 100.0))

    # --------------------------------------------------------
    # Priority 2: Medium/large nodes + reliable small nodes
    # --------------------------------------------------------

    remaining_mask = ~priority_mask

    large_nodes_mask = candidate_node_sizes >= small_node_limit

    reliable_small_nodes_mask = (
        (candidate_node_sizes < small_node_limit)
        & (candidate_valid_counts >= min_kmer_count)
    )

    second_priority_mask = (
        remaining_mask
        & (large_nodes_mask | reliable_small_nodes_mask)
    )

    second_priority_indices = np.flatnonzero(second_priority_mask)

    # Sort all eligible nodes by node coverage
    second_priority_order = np.argsort(
        candidate_node_coverage[second_priority_indices]
    )[::-1]

    second_priority_indices = second_priority_indices[
        second_priority_order
    ]

    selected_second = second_priority_indices[:remaining_slots]

    remaining_slots -= len(selected_second)

    print("\n--- DEBUG PRIORITY 2 ---")
    print("Priority 2 eligible:", np.sum(second_priority_mask))

    print("Priority 2 indices hash:",
          hash(np.flatnonzero(second_priority_mask).tobytes()))
    # --------------------------------------------------------
    # Priority 3: Remaining small nodes
    # --------------------------------------------------------

    selected_third = empty

    if remaining_slots > 0:

        remaining_small_mask = (
            remaining_mask
            & ~second_priority_mask
        )

        remaining_small_indices = np.flatnonzero(remaining_small_mask)

        remaining_small_order = np.argsort(
            candidate_node_coverage[remaining_small_indices]
        )[::-1]

        remaining_small_indices = remaining_small_indices[remaining_small_order]

        selected_third = remaining_small_indices[:remaining_slots]


    # --------------------------------------------------------
    # Final selection
    # --------------------------------------------------------
    print("Selected second hash:",
          hash(selected_second.tobytes()))
    selected_indices = np.concatenate((
        priority_indices,
        selected_second,
        selected_third,
    ))

    if timings:
        print("\n------------------------------------")
        print(f"STEP 1 selected:           {len(priority_indices):,}")
        print(f"STEP 2 selected:           {len(selected_second):,}")
        print(f"STEP 3 selected:           {len(selected_third):,}")
        print("------------------------------------")
        print(f"FINAL SELECTION:           {len(selected_indices):,}/{max_selected_seeds:,}")
        print("====================================\n")

    return candidate_indices, selected_indices


"""
Find candidate sequences in the pangenome graph that match a query sequence.

The function:
    1. Builds a Query object from the input sequence.
    2. Retrieves graph nodes matching the query k-mers.
    3. Filters nodes by sequence size.
    4. Computes node and query coverage for each candidate.
    5. Retains nodes meeting at least one coverage threshold.
    6. Selects up to max_selected_seeds candidates, prioritizing nodes
       meeting the minimum query coverage threshold.
    7. Retrieves the selected nodes' k-mers and DNA sequences.
    8. Creates Seed objects and calculates synteny.
    9. Retrieves all physical Neo4j Node occurrences.

Parameters
----------
seq : str
    Input DNA sequence.

k : int
    K-mer size.

canonical : bool, default=True
    Whether canonical k-mer encoding is used.

min_node_coverage : float, default=20
    Minimum node coverage percentage required to retain a candidate.

min_query_coverage : float, default=20
    Minimum query coverage percentage required to retain a candidate.
    Candidates meeting this threshold are given selection priority.

min_node_size : int or None, default=None
    Minimum node sequence size.
    If None, the minimum size is set to k + 4.

max_selected_seeds : int, default=10000
    Maximum number of candidates selected for Seed construction
    and synteny calculation.

max_kmer_distance : int, default=20
    Maximum difference between consecutive anchor diagonals
    when clustering anchors into collinear chains.

max_query_occurrences : int, default=50
    Maximum number of occurrences of a query k-mer allowed
    during anchor construction.

timings : bool, default=False
    Whether to display execution timings.

Returns
-------
selected_seeds : dict
    Dictionary mapping Sequence node IDs to Seed objects.

all_seeds : np.ndarray
    Structured array containing all candidates passing the node size
    and coverage filters, before limiting the number of selected seeds.

query : Query
    Prepared query object.
"""
def get_seeds(
    seq: str,
    k: int,
    canonical: bool = True,
    min_node_coverage: float = 20,
    min_query_coverage: float = 10,
    min_node_size: int = None,
    max_selected_seeds: int = 1000,
    max_kmer_distance: int = 20,
    max_query_occurrences: int = 50,
    timings: bool = False,
):

    t_total = time.perf_counter()

    # --------------------------------------------------------
    # Validate input parameters.
    # --------------------------------------------------------

    if not isinstance(seq, str):
        raise TypeError("seq must be a string.")

    if k <= 0:
        raise ValueError("k must be > 0.")

    if max_selected_seeds < 0:
        raise ValueError("max_selected_seeds must be >= 0.")

    if min_node_size is None or min_node_size < k:
        min_node_size = k + 4

    empty_dtype = np.dtype([
        ("sequence_id", "<u8"),
        ("count", "<u8"),
        ("size", "<u8"),
        ("coverage", "<f8"),
        ("query_coverage", "<f8"),
    ])

    empty_seeds = np.empty(0, dtype=empty_dtype)

    if len(seq) < k:
        logger.warning("Query sequence is shorter than k.")
        return {}, empty_seeds, None

    # --------------------------------------------------------
    # Prepare query.
    # --------------------------------------------------------

    t0 = time.perf_counter()

    query = Query(
        sequence=seq,
        k=k,
        canonical=canonical,
    )

    t_query = time.perf_counter() - t0

    if not query.has_kmers:
        logger.warning("No valid k-mers found in query.")
        return {}, empty_seeds, query

    # Use unique query k-mers for index lookup.
    unique_query_kmer_codes = query.unique_kmer_codes

    # --------------------------------------------------------
    # Retrieve matching Sequence entities.
    # --------------------------------------------------------

    t0 = time.perf_counter()

    sequence_ids, sequence_counts, sequence_kmer_index = (
        get_encoded_kmer_node_counts_batch(
            unique_query_kmer_codes,
            k=k,
            canonical=canonical,
            return_node_kmer_index=True,
            timings=timings,
        )
    )

    t_index = time.perf_counter() - t0

    if len(sequence_ids) == 0:
        logger.info("No sequences match the query k-mers.")
        return {}, empty_seeds, query

    # --------------------------------------------------------
    # Retrieve Sequence sizes.
    # --------------------------------------------------------

    t0 = time.perf_counter()

    # The external function still expects the parameter name node_ids.
    sequence_sizes = get_node_sizes_batch(
        k=k,
        node_ids=sequence_ids,
    )

    t_sizes = time.perf_counter() - t0

    # --------------------------------------------------------
    # Filter sequences by size.
    # --------------------------------------------------------

    t0 = time.perf_counter()

    valid_mask = (
        (sequence_sizes > 0)
        & (sequence_sizes >= min_node_size)
    )

    valid_sequence_ids = sequence_ids[valid_mask]
    valid_counts = sequence_counts[valid_mask]
    valid_sizes = sequence_sizes[valid_mask]

    if len(valid_sequence_ids) == 0:
        logger.info("No sequences passed the minimum size filter.")
        return {}, empty_seeds, query

    # --------------------------------------------------------
    # Calculate coverage.
    # --------------------------------------------------------

    max_kmer_counts = valid_sizes - k + 1

    sequence_coverage = (
        100.0 * valid_counts / max_kmer_counts
    )

    query_coverage = (
        100.0 * valid_counts / len(unique_query_kmer_codes)
    )

    # --------------------------------------------------------
    # Filter and select candidates.
    # --------------------------------------------------------

    t0 = time.perf_counter()

    candidate_indices, selected_indices = select_seed_indices(
        node_coverage=sequence_coverage,
        query_coverage=query_coverage,
        valid_counts=valid_counts,
        node_sizes=valid_sizes,
        query_kmer_count=len(unique_query_kmer_codes),
        k=k,
        min_node_coverage=min_node_coverage,
        min_query_coverage=min_query_coverage,
        max_selected_seeds=max_selected_seeds,
        timings=timings,
    )

    t_filtering = time.perf_counter() - t0

    if len(candidate_indices) == 0:
        logger.info("No sequences passed the coverage filters.")
        return {}, empty_seeds, query

    # --------------------------------------------------------
    # Build candidate array.
    # --------------------------------------------------------

    all_seeds = np.empty(
        len(candidate_indices),
        dtype=empty_dtype,
    )

    all_seeds["sequence_id"] = (
        valid_sequence_ids[candidate_indices]
    )
    all_seeds["count"] = valid_counts[candidate_indices]
    all_seeds["size"] = valid_sizes[candidate_indices]
    all_seeds["coverage"] = sequence_coverage[candidate_indices]
    all_seeds["query_coverage"] = query_coverage[candidate_indices]

    # --------------------------------------------------------
    # Retrieve selected candidates.
    # --------------------------------------------------------

    t0 = time.perf_counter()

    selected_data = all_seeds[selected_indices]

    (
        unique_sequence_ids,
        starts,
        ends,
        sorted_kmers,
    ) = sequence_kmer_index

    selected_sequence_ids = selected_data["sequence_id"]

    # Find the position of each selected Sequence in the sorted index.
    indexes = np.searchsorted(
        unique_sequence_ids,
        selected_sequence_ids,
    )

    # Identify positions that are within the bounds of unique_sequence_ids.
    valid = indexes < len(unique_sequence_ids)

    # Verify that the Sequence ID actually matches the index entry.
    valid_positions = np.flatnonzero(valid)

    valid[valid_positions] = (
        unique_sequence_ids[indexes[valid_positions]]
        == selected_sequence_ids[valid_positions]
    )

    selected_kmers = {}

    for sequence_id, index, is_valid in zip(
        selected_sequence_ids,
        indexes,
        valid,
    ):

        sequence_id = int(sequence_id)

        if is_valid:
            selected_kmers[sequence_id] = np.ascontiguousarray(
                sorted_kmers[starts[index]:ends[index]],
                dtype=np.uint32,
            )
        else:
            selected_kmers[sequence_id] = np.empty(
                0,
                dtype=np.uint32,
            )

    selected_sequence_ids_list = selected_sequence_ids.tolist()

    t_selection = time.perf_counter() - t0

    if not selected_sequence_ids_list:
        logger.info("No seeds selected.")
        return {}, all_seeds, query

    # --------------------------------------------------------
    # Retrieve selected sequences.
    # --------------------------------------------------------

    t0 = time.perf_counter()

    # Keep the existing external function call unchanged.
    node_sequences = get_sequence_from_ids(
        selected_sequence_ids_list
    )

    t_sequences = time.perf_counter() - t0

    if node_sequences is None:
        raise RuntimeError(
            "Unable to retrieve selected sequences from Neo4j."
        )

    # --------------------------------------------------------
    # Create Seed objects.
    # --------------------------------------------------------

    selected_seeds = {}

    missing_sequences = 0

    for sequence_data in selected_data:

        sequence_id = int(sequence_data["sequence_id"])

        sequence = node_sequences.get(sequence_id)

        if sequence is None:
            sequence = node_sequences.get(str(sequence_id))

        if sequence is None:
            missing_sequences += 1
            continue

        seed = Seed(
            sequence_id=sequence_id,
            count=int(sequence_data["count"]),
            size=int(sequence_data["size"]),
            coverage=float(sequence_data["coverage"]),
            query_coverage=float(sequence_data["query_coverage"]),
            sequence=sequence,
            query_coverage_count=int(sequence_data["count"]),
            kmer_codes=selected_kmers[sequence_id],
        )

        selected_seeds[sequence_id] = seed

    if missing_sequences:
        logger.warning(
            "Could not retrieve %d selected sequences.",
            missing_sequences,
        )

    if not selected_seeds:
        logger.warning("No selected sequences could be retrieved.")
        return {}, all_seeds, query

    # --------------------------------------------------------
    # Calculate synteny.
    # --------------------------------------------------------

    t0 = time.perf_counter()

    synteny_timings = {
        "encoding": 0.0,
        "anchors": 0.0,
        "chains": 0.0,
    }

    for seed in selected_seeds.values():

        seed.calculate_synteny(
            query=query,
            max_kmer_distance=max_kmer_distance,
            max_query_occurrences=max_query_occurrences,
            timings=synteny_timings if timings else None,
        )

    t_synteny = time.perf_counter() - t0

    # --------------------------------------------------------
    # Retrieve physical Neo4j Node occurrences.
    # --------------------------------------------------------

    t0 = time.perf_counter()

    neo4j_nodes = get_nodes_from_sequence_id(
        list(selected_seeds.keys())
    )

    t_neo4j = time.perf_counter() - t0

    t0 = time.perf_counter()

    if neo4j_nodes:

        for result in neo4j_nodes:

            sequence_id = int(result["sequence_id"])
            seed = selected_seeds.get(sequence_id)

            if seed is None:
                continue

            # Keep all properties of the physical Node occurrence.
            node_properties = dict(result["node"])
            node_properties["annotations"] = (
                result.get("annotations") or []
            )

            seed.add_neo4j_node(node_properties)

    t_occurrences = time.perf_counter() - t0

    # --------------------------------------------------------
    # Log results.
    # --------------------------------------------------------

    logger.info(
        "Seed detection completed: %d candidates, %d selected.",
        len(all_seeds),
        len(selected_seeds),
    )

    if timings:

        logger.debug("\n============= GET SEEDS TIMINGS =============")
        logger.debug(f"Query k-mers:          {query.n_kmers:,}")
        logger.debug(f"Unique query k-mers:   {query.n_unique_kmers:,}")
        logger.debug(f"Candidate sequences:   {len(sequence_ids):,}")
        logger.debug(f"Filtered sequences:    {len(all_seeds):,}")
        logger.debug(f"Selected seeds:        {len(selected_seeds):,}")
        logger.debug("---------------------------------------------")
        logger.debug(f"Neo4j nodes retrieval: {t_neo4j:.3f} s")
        logger.debug(f"Query preparation:     {t_query:.3f} s")
        logger.debug(f"Index retrieval:       {t_index:.3f} s")
        logger.debug(f"Sequence sizes:        {t_sizes:.3f} s")
        logger.debug(f"Filtering:             {t_filtering:.3f} s")
        logger.debug(f"Seed selection:        {t_selection:.3f} s")
        logger.debug(f"Sequence retrieval:    {t_sequences:.3f} s")
        logger.debug(f"Synteny calculation:   {t_synteny:.3f} s")
        logger.debug(f"Occurrence retrieval:  {t_occurrences:.3f} s")

        logger.debug("---------------------------------------------")
        logger.debug(
            f"  K-mer encoding:      "
            f"{synteny_timings['encoding']:.3f} s"
        )
        logger.debug(
            f"  Anchor construction: "
            f"{synteny_timings['anchors']:.3f} s"
        )
        logger.debug(
            f"  Chain calculation:   "
            f"{synteny_timings['chains']:.3f} s"
        )

        logger.debug("---------------------------------------------")
        logger.debug(
            f"Total:                 "
            f"{time.perf_counter() - t_total:.3f} s"
        )
        logger.debug("=============================================\n")

    return selected_seeds, all_seeds, query


"""
Merge genome clusters based on their shared occurrence IDs.

Two clusters are merged when the number of shared occurrences,
divided by the size of the larger cluster, reaches the specified
overlap threshold.
Uses a Union-Find data structure to merge connected clusters.

Clusters are merged transitively: if cluster A overlaps with B,
and B overlaps with C, all three clusters are merged, even if
A and C do not directly overlap.

Parameters
----------
    genome_clusters (list[set]): Collection of genome clusters,
        where each cluster contains occurrence IDs.
    min_overlap (float, optional): Minimum overlap ratio required
        to merge two clusters. Calculated as the number of shared
        occurrences divided by the size of the larger cluster.
        Defaults to 0.10.

Returns
----------
    list[set]: Merged clusters, with each cluster containing the
        union of occurrence IDs from all merged clusters.
"""
def merge_clusters_by_overlap(node_clusters, min_overlap=0.10):

    n_clusters = len(node_clusters)

    if n_clusters <= 1:
        return list(node_clusters)

    cluster_sizes = [len(cluster) for cluster in node_clusters]

    # Node name -> clusters containing this node
    node_to_clusters = {}

    for cluster_index, cluster in enumerate(node_clusters):

        for node_name in cluster:
            node_to_clusters.setdefault(node_name, []).append(cluster_index)

    # Count shared nodes between cluster pairs
    shared_node_counts = {}

    for cluster_indices in node_to_clusters.values():

        for i in range(len(cluster_indices)):

            for j in range(i + 1, len(cluster_indices)):

                cluster_a = cluster_indices[i]
                cluster_b = cluster_indices[j]

                pair = (cluster_a, cluster_b)

                shared_node_counts[pair] = (
                    shared_node_counts.get(pair, 0) + 1
                )

    # Union-Find
    parent = list(range(n_clusters))
    rank = [0] * n_clusters

    def find(x):

        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]

        return x

    def union(a, b):

        root_a = find(a)
        root_b = find(b)

        if root_a == root_b:
            return

        if rank[root_a] < rank[root_b]:
            parent[root_a] = root_b

        elif rank[root_a] > rank[root_b]:
            parent[root_b] = root_a

        else:
            parent[root_b] = root_a
            rank[root_a] += 1

    # Merge overlapping clusters
    for (cluster_a, cluster_b), shared_count in shared_node_counts.items():

        denominator = max(
            cluster_sizes[cluster_a],
            cluster_sizes[cluster_b]
        )

        if denominator == 0:
            continue

        overlap = shared_count / denominator

        if overlap >= min_overlap:
            union(cluster_a, cluster_b)

    # Build merged clusters
    merged_clusters = {}

    for cluster_index, cluster in enumerate(node_clusters):

        root = find(cluster_index)

        merged_clusters.setdefault(root, set()).update(cluster)

    return list(merged_clusters.values())

def merge_clusters_by_overlap_old(genome_clusters, min_overlap=0.10):

    n_clusters = len(genome_clusters)

    if n_clusters <= 1:
        return list(genome_clusters)

    cluster_sizes = [len(cluster) for cluster in genome_clusters]

    # --------------------------------------------------------
    # Build inverted index: occurrence ID -> cluster IDs.
    # --------------------------------------------------------

    occurrence_to_clusters = {}

    for cluster_id, cluster in enumerate(genome_clusters):

        for occurrence_id in cluster:

            if occurrence_id not in occurrence_to_clusters:
                occurrence_to_clusters[occurrence_id] = []

            occurrence_to_clusters[occurrence_id].append(cluster_id)

    # --------------------------------------------------------
    # Count shared occurrences between cluster pairs.
    # Encode each pair as an integer instead of a tuple.
    # --------------------------------------------------------

    shared_counts = {}

    for cluster_ids in occurrence_to_clusters.values():

        n = len(cluster_ids)

        for i in range(n):

            cluster_a = cluster_ids[i]
            base = cluster_a * n_clusters

            for j in range(i + 1, n):

                cluster_b = cluster_ids[j]
                pair_key = base + cluster_b

                shared_counts[pair_key] = (
                    shared_counts.get(pair_key, 0) + 1
                )

    # --------------------------------------------------------
    # Union-Find.
    # --------------------------------------------------------

    parent = list(range(n_clusters))
    rank = [0] * n_clusters

    def find(x):

        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]

        return x

    def union(a, b):

        root_a = find(a)
        root_b = find(b)

        if root_a == root_b:
            return

        if rank[root_a] < rank[root_b]:
            parent[root_a] = root_b

        elif rank[root_a] > rank[root_b]:
            parent[root_b] = root_a

        else:
            parent[root_b] = root_a
            rank[root_a] += 1

    # --------------------------------------------------------
    # Merge sufficiently overlapping clusters.
    # --------------------------------------------------------

    for pair_key, shared_count in shared_counts.items():

        cluster_a, cluster_b = divmod(pair_key, n_clusters)

        denominator = max(
            cluster_sizes[cluster_a],
            cluster_sizes[cluster_b],
        )

        if denominator == 0:
            continue

        overlap = shared_count / denominator

        if overlap >= min_overlap:
            union(cluster_a, cluster_b)

    # --------------------------------------------------------
    # Reconstruct merged clusters.
    # --------------------------------------------------------

    merged_clusters = {}

    for cluster_id, cluster in enumerate(genome_clusters):

        root = find(cluster_id)

        if root not in merged_clusters:
            merged_clusters[root] = set()

        merged_clusters[root].update(cluster)

    return list(merged_clusters.values())

"""
Infer the most likely haplotype from a cluster of syntenic nodes.

Parameters
----------
cluster_nodes : list
    Ordered list of node dictionaries.
    Each node must contain a 'genomes' list holding haplotype IDs.

weights : dict, optional
    Weights used to combine the different metrics.

tie_tolerance : float
    Tolerance used to identify tied candidates.

Returns
-------
dict
    Best haplotype, confidence, coverage, continuity,
    dominance, specificity and ranked candidates.
"""
def infer_haplotype_from_synteny(
    cluster_nodes,
    weights=None,
    tie_tolerance=1e-6,
):


    if weights is None:
        weights = {
            "coverage": 0.40,
            "continuity": 0.30,
            "dominance": 0.20,
            "specificity": 0.10,
        }

    empty_result = {
        "best_haplotype": [],
        "confidence": 0.0,
        "margin": 0.0,
        "coverage": 0.0,
        "continuity": 0.0,
        "dominance": 0.0,
        "specificity": 0.0,
        "candidates": [],
    }

    if not cluster_nodes:
        return empty_result

    # --------------------------------------------------------
    # 1. Extract haplotypes from each node.
    # --------------------------------------------------------

    # Sort nodes by their genomic position.
    ordered_nodes = sorted(
        cluster_nodes,
        key=lambda node: (
            node.get("position_mean") is None,
            node.get("position_mean")
            if node.get("position_mean") is not None
            else 0,
        ),
    )

    node_haplotypes = []

    for node in ordered_nodes:

        genomes = node.get("genomes", [])

        if isinstance(genomes, str):
            genomes = [genomes]

        node_haplotypes.append(list(genomes))

    # All candidate haplotypes.
    candidate_haplotypes = set()

    for haplotypes in node_haplotypes:
        candidate_haplotypes.update(haplotypes)

    if not candidate_haplotypes:
        return empty_result

    n_nodes = len(node_haplotypes)

    # --------------------------------------------------------
    # 2. Evaluate each candidate haplotype.
    # --------------------------------------------------------

    results = []

    for haplotype in candidate_haplotypes:

        presence = [
            haplotype in haplotypes
            for haplotypes in node_haplotypes
        ]

        # ----------------------------------------
        # Coverage
        # ----------------------------------------

        coverage = (
            sum(presence) / n_nodes
        )

        # ----------------------------------------
        # Continuity
        # ----------------------------------------

        if n_nodes > 1:

            continuous_transitions = sum(
                presence[i] and presence[i + 1]
                for i in range(n_nodes - 1)
            )

            continuity = continuous_transitions / (n_nodes - 1)

        else:
            continuity = coverage

        # ----------------------------------------
        # Dominance
        # ----------------------------------------

        dominance_values = []

        for haplotypes in node_haplotypes:

            if haplotypes:

                frequency = (
                    haplotypes.count(haplotype) / len(haplotypes)
                )

                dominance_values.append(frequency)

            else:
                dominance_values.append(0.0)

        dominance = sum(dominance_values) / n_nodes

        # ----------------------------------------
        # Specificity
        # ----------------------------------------

        nodes_containing_haplotype = [
            haplotypes
            for haplotypes in node_haplotypes
            if haplotype in haplotypes
        ]

        if nodes_containing_haplotype:

            specific_nodes = sum(
                len(set(haplotypes)) == 1
                for haplotypes in nodes_containing_haplotype
            )

            specificity = (
                specific_nodes / len(nodes_containing_haplotype)
            )

        else:
            specificity = 0.0

        # ----------------------------------------
        # Weighted score
        # ----------------------------------------

        score = (
            weights["coverage"] * coverage
            + weights["continuity"] * continuity
            + weights["dominance"] * dominance
            + weights["specificity"] * specificity
        )

        results.append({
            "haplotype": haplotype,
            "score": float(score),
            "coverage": float(coverage),
            "continuity": float(continuity),
            "dominance": float(dominance),
            "specificity": float(specificity),
        })

    # --------------------------------------------------------
    # 3. Rank candidates.
    # --------------------------------------------------------

    results.sort(
        key=lambda x: x["score"],
        reverse=True,
    )

    best_score = results[0]["score"]

    best_haplotypes = [
        candidate["haplotype"]
        for candidate in results
        if abs(candidate["score"] - best_score) <= tie_tolerance
    ]

    second_score = (
        results[1]["score"]
        if len(results) > 1 else 0.0
    )

    margin = best_score - second_score

    best_candidate = results[0]

    return {
        "best_haplotype": best_haplotypes,
        "confidence": float(best_score),
        "margin": float(margin),
        "coverage": best_candidate["coverage"],
        "continuity": best_candidate["continuity"],
        "dominance": best_candidate["dominance"],
        "specificity": best_candidate["specificity"],
        "candidates": results,
    }



"""
Cluster physical Neo4j node occurrences into genomic regions and
calculate their associated synteny and k-mer statistics.

Physical node occurrences from the selected Seeds are first grouped
by chromosome. Within each chromosome, overlapping or nearby genomic
intervals are clustered independently for each genome.

Clusters sharing physical node occurrences are then merged to obtain
consolidated genomic regions. Occurrences without genomic position
information are preserved as singleton clusters.

For each resulting region, the function calculates:
    - The number of unique Seeds and physical node occurrences.
    - The genomic position ranges across genomes.
    - The total physical size of the region.
    - The sum of individual Seed synteny scores.
    - The global cluster synteny score, calculated from the anchors
      of all Seeds using calculate_cluster_synteny().
    - The number of unique and shared k-mers.
    - The percentage of query k-mers covered by the region.

Regions are filtered according to their minimum number of physical
node occurrences and sorted by global synteny score, number of
unique Seeds and total physical size.

Parameters
----------
selected_seeds : dict
    Dictionary mapping sequence IDs to their corresponding Seed
    objects. Each Seed must provide its Neo4j node occurrences,
    synteny score and matched k-mer codes.

query : Query
    Query object providing the total number of unique query k-mers
    through its n_unique_kmers attribute.

max_distance : int, default (None) = 10% of query length
    Maximum allowed genomic distance between consecutive intervals
    when building clusters independently for each genome.

min_nodes : int, default=1
    Minimum number of physical Neo4j node occurrences required
    for a region to be retained.

min_nodes : int, default=0.1
    Minimum synteny score for a region to be retained.

max_kmer_distance : int, default=100
    Maximum allowed diagonal distance passed to
    calculate_cluster_synteny() when computing the global
    synteny score of each region.

min_overlap : float, default=0.10
    Minimum overlap ratio required when merging clusters that
    share physical node occurrences. Must be between 0 and 1.

Returns
-------
list of dict
    Regions sorted by decreasing global synteny score. Each region
    contains chromosome information, genomic position ranges,
    Seed and node counts, total size, synteny scores, k-mer
    statistics and physical node occurrence names.

"""
def cluster_selected_seeds(
    selected_seeds,
    query,
    max_distance=None,
    min_nodes=1,
    min_synteny_score=0.1,
    max_kmer_distance=100,
    min_overlap=0.10,
    print_chr_stats=False,
):
    if max_distance is None or max_distance < 0:
        if max_distance is None:
            max_distance = max(10000, 0.1 * len(query.sequence))
        else:
            raise ValueError("max_distance must be >= 0.")

    logger.debug(
        f"Clustering selected seeds with max distance {max_distance}."
    )

    if min_nodes < 1:
        raise ValueError("min_nodes must be >= 1.")

    if not 0.0 <= min_synteny_score <= 1.0:
        raise ValueError("min_synteny_score must be between 0 and 1")

    if not 0 <= min_overlap <= 1:
        raise ValueError("min_overlap must be between 0 and 1.")

    if not selected_seeds:
        return []

    # --------------------------------------------------------
    # Group physical Nodes by chromosome.
    # --------------------------------------------------------

    chromosomes = {}
    seen_nodes = set()

    for sequence_id, seed in selected_seeds.items():

        for node_data in seed.neo4j_nodes:

            node_name = node_data.get("name")

            if node_name is None:
                raise ValueError(
                    "A physical Neo4j Node has no 'name'."
                )

            # Avoid duplicate physical Nodes.
            if node_name in seen_nodes:
                continue

            seen_nodes.add(node_name)

            node_data = dict(node_data)
            node_data["sequence_id"] = int(sequence_id)

            chromosome = node_data.get("chromosome")

            if chromosome is None:
                continue

            if chromosome not in chromosomes:
                chromosomes[chromosome] = {}

            chromosomes[chromosome][node_name] = node_data

    regions = []
    chromosome_stats = {}

    # ========================================================
    # Process each chromosome independently.
    # ========================================================

    for chromosome, nodes_by_name in chromosomes.items():

        chromosome_stats[chromosome] = {
            "n_regions": 0,
            "regions": [],
        }

        chromosome_node_names = list(nodes_by_name.keys())

        # ----------------------------------------------------
        # Build genomic position indexes.
        # ----------------------------------------------------

        genome_index = {}
        node_positions = {}
        node_end_positions = {}

        for node_name, node_data in nodes_by_name.items():

            node_positions[node_name] = {}
            node_end_positions[node_name] = {}

            genomes = node_data.get("genomes", [])

            if isinstance(genomes, str):
                genomes = [genomes]

            node_size = int(node_data.get("size", 0))

            for genome in genomes:

                position = node_data.get(f"{genome}_position")

                if position is None:
                    continue

                position = int(position)
                end_position = position + node_size

                if genome in node_positions[node_name]:
                    continue

                if genome not in genome_index:
                    genome_index[genome] = []

                genome_index[genome].append((
                    position,
                    end_position,
                    node_name,
                ))

                node_positions[node_name][genome] = position
                node_end_positions[node_name][genome] = end_position

        # ====================================================
        # 1. Build interval clusters independently per genome.
        # ====================================================

        genome_clusters = []

        for genome, entries in genome_index.items():

            entries.sort(key=lambda item: item[0])

            current_component = set()
            component_max_end = None

            for start, end, node_name in entries:

                if component_max_end is None:

                    current_component.add(node_name)
                    component_max_end = end

                    continue

                distance = start - component_max_end

                if distance <= max_distance:

                    current_component.add(node_name)

                    if end > component_max_end:
                        component_max_end = end

                else:

                    genome_clusters.append(current_component)

                    current_component = {node_name}
                    component_max_end = end

            if current_component:
                genome_clusters.append(current_component)

        # ====================================================
        # 2. Merge clusters sharing physical Nodes.
        # ====================================================

        merged_clusters = merge_clusters_by_overlap(
            genome_clusters,
            min_overlap=min_overlap,
        )

        # ====================================================
        # 3. Build region dictionaries.
        # ====================================================

        for cluster_set in merged_clusters:

            # Preserve original Node order.
            cluster_node_names = [
                node_name
                for node_name in chromosome_node_names
                if node_name in cluster_set
            ]

            if len(cluster_node_names) < min_nodes:
                continue

            cluster_nodes = [
                nodes_by_name[node_name]
                for node_name in cluster_node_names
            ]

            # ------------------------------------------------
            # Retrieve unique Sequence IDs.
            # ------------------------------------------------

            sequence_ids = list(dict.fromkeys(
                nodes_by_name[node_name]["sequence_id"]
                for node_name in cluster_node_names
            ))

            # ------------------------------------------------
            # Calculate region score.
            # ------------------------------------------------

            region_sum_score = sum(
                selected_seeds[sequence_id].synteny
                for sequence_id in sequence_ids
                if sequence_id in selected_seeds
            )

            # ------------------------------------------------
            # Calculate global cluster synteny.
            # ------------------------------------------------

            cluster_seeds = [
                selected_seeds[sequence_id]
                for sequence_id in sequence_ids
                if sequence_id in selected_seeds
            ]

            total_query_kmer_count = (
                len(query.sequence) - query.k + 1
            )

            # Keep the existing chaining call unchanged.
            chain_result = build_chain(
                seeds=selected_seeds,
                nodes=cluster_nodes,
                positions=[
                    node_positions[node_name]
                    for node_name in cluster_node_names
                ],
                total_query_kmer_count=total_query_kmer_count,
                max_kmer_distance=max_kmer_distance,
            )

            region_score = chain_result["synteny"]

            # ------------------------------------------------
            # Filter low synteny score.
            # ------------------------------------------------

            if region_score < min_synteny_score:
                continue

            # ------------------------------------------------
            # Retrieve physical Nodes selected by chaining.
            # ------------------------------------------------

            selected_node_names = {
                node["name"]
                for node in chain_result["ordered_nodes"]
            }

            # ------------------------------------------------
            # Collect unique annotations from ordered Nodes.
            # ------------------------------------------------

            annotations = []
            seen_annotations = set()

            for node in chain_result["ordered_nodes"]:

                for annotation in node.get("annotations", []):

                    if annotation in seen_annotations:
                        continue

                    seen_annotations.add(annotation)
                    annotations.append(annotation)

            selected_cluster_node_names = [
                node_name
                for node_name in cluster_node_names
                if nodes_by_name[node_name].get("name")
                in selected_node_names
            ]

            selected_cluster_nodes = [
                nodes_by_name[node_name]
                for node_name in selected_cluster_node_names
            ]

            # ------------------------------------------------
            # Calculate genome-specific position ranges.
            # Only selected Nodes are considered.
            # ------------------------------------------------

            genome_positions = {}

            for node_name in selected_cluster_node_names:

                for genome, position in node_positions[node_name].items():

                    end_position = node_end_positions[node_name][genome]

                    if genome not in genome_positions:
                        genome_positions[genome] = {
                            "min": position,
                            "max": end_position,
                        }

                    else:
                        genome_positions[genome]["min"] = min(
                            genome_positions[genome]["min"],
                            position,
                        )

                        genome_positions[genome]["max"] = max(
                            genome_positions[genome]["max"],
                            end_position,
                        )

            # ------------------------------------------------
            # Calculate region position boundaries.
            # Include Node sizes.
            # ------------------------------------------------

            region_starts = []
            region_ends = []

            for node_name in selected_cluster_node_names:

                node_data = nodes_by_name[node_name]

                position_mean = node_data.get("position_mean")

                if position_mean is None:
                    continue

                node_size = int(node_data.get("size", 0))

                region_starts.append(position_mean)
                region_ends.append(position_mean + node_size)

            region_position_min = (
                min(region_starts)
                if region_starts
                else None
            )

            region_position_max = (
                max(region_ends)
                if region_ends
                else None
            )

            # ------------------------------------------------
            # Calculate total physical size.
            # Only selected Nodes are considered.
            # ------------------------------------------------

            genome_sizes = [
                positions["max"] - positions["min"]
                for positions in genome_positions.values()
            ]

            total_size = (
                max(genome_sizes)
                if genome_sizes
                else 0
            )

            min_size = (
                min(genome_sizes)
                if genome_sizes
                else 0
            )

            # ------------------------------------------------
            # Infer the most likely haplotype.
            # ------------------------------------------------

            haplotype_result = infer_haplotype_from_synteny(
                cluster_nodes=cluster_nodes,
            )

            # ------------------------------------------------
            # Calculate region k-mer metrics.
            # Only selected Nodes are considered.
            # ------------------------------------------------

            selected_sequence_ids = list(dict.fromkeys(
                int(nodes_by_name[node_name]["sequence_id"])
                for node_name in selected_cluster_node_names
            ))

            sequence_kmers = []

            for sequence_id in selected_sequence_ids:

                seed = selected_seeds.get(sequence_id)

                if seed is None:
                    continue

                if seed.matched_kmer_codes.size > 0:
                    sequence_kmers.append(
                        np.unique(
                            np.asarray(
                                seed.matched_kmer_codes,
                                dtype=np.uint32,
                            )
                        )
                    )

            if sequence_kmers:

                all_region_kmers = np.concatenate(sequence_kmers)

                unique_region_kmers, kmer_sequence_counts = (
                    np.unique(
                        all_region_kmers,
                        return_counts=True,
                    )
                )

                n_kmers = len(unique_region_kmers)

                n_shared_kmers = int(
                    np.count_nonzero(kmer_sequence_counts > 1)
                )

            else:

                unique_region_kmers = np.empty(
                    0,
                    dtype=np.uint32,
                )

                n_kmers = 0
                n_shared_kmers = 0

            # ------------------------------------------------
            # Calculate query k-mer coverage.
            # ------------------------------------------------

            n_query_kmers = query.n_unique_kmers

            query_kmer_coverage = (
                100.0 * n_kmers / n_query_kmers
                if n_query_kmers > 0
                else 0.0
            )

            # ------------------------------------------------
            # Build Node names.
            # ------------------------------------------------

            region_node_names = [
                nodes_by_name[node_name].get(
                    "name",
                    str(node_name),
                )
                for node_name in cluster_node_names
            ]

            # ------------------------------------------------
            # Store region.
            # ------------------------------------------------

            region = {
                "chromosome": chromosome,

                "position_min": region_position_min,
                "position_max": region_position_max,

                # Unique DNA sequences.
                "n_seeds": len(sequence_ids),

                # Annotations.
                "annotations": annotations,

                # Physical Neo4j Nodes.
                "n_nodes": len(cluster_node_names),

                "total_size": int(total_size),
                "min_size": int(min_size),

                "score": float(region_score),
                "sum_score": float(region_sum_score),

                "genome_positions": genome_positions,

                "nodes": region_node_names,

                # Ordered Nodes selected by chaining.
                "ordered_nodes": chain_result["ordered_nodes"],

                "coverage": chain_result["coverage"],
                "chain_score": chain_result["chain_score"],

                "haplotype_inference": haplotype_result,

                # Region k-mer information.
                "n_kmers": int(n_kmers),
                "query_kmer_coverage": float(query_kmer_coverage),
                "n_shared_kmers": int(n_shared_kmers),
                "kmer_codes": unique_region_kmers,
            }

            regions.append(region)

            chromosome_stats[chromosome]["regions"].append({
                "score": float(region_score),
                "n_nodes": len(cluster_node_names),
                "total_size": int(total_size),
                "n_kmers": int(n_kmers),
                "query_kmer_coverage": float(
                    query_kmer_coverage
                ),
                "n_shared_kmers": int(n_shared_kmers),
                "position_min": region_position_min,
                "position_max": region_position_max,
                "best_haplotype": (
                    region["haplotype_inference"]["best_haplotype"]
                ),
            })

            chromosome_stats[chromosome]["n_regions"] += 1

    # --------------------------------------------------------
    # Sort regions by score, number of seeds and total size.
    # --------------------------------------------------------

    regions.sort(
        key=lambda region: (
            region["score"],
            region["n_seeds"],
            region["total_size"],
        ),
        reverse=True,
    )

    # --------------------------------------------------------
    # Print chromosome statistics.
    # --------------------------------------------------------

    logger.debug(
        "\n========== CHROMOSOME REGION STATISTICS =========="
    )

    for chromosome, stats in chromosome_stats.items():

        logger.debug(f"\nChromosome: {chromosome}")

        logger.debug(
            f"Number of regions: {stats['n_regions']}"
        )

        sorted_stats = sorted(
            stats["regions"],
            key=lambda region: region["score"],
            reverse=True,
        )

        for index, region in enumerate(
            sorted_stats,
            start=1,
        ):

            logger.debug(
                f"  Region {index}: "
                f"score={region['score']:.3f}, "
                f"nodes={region['n_nodes']}, "
                f"n_kmers={region['n_kmers']}, "
                f"total size={region['total_size']}, "
                f"best haplotypes={region['best_haplotype']}, "
                f"query_kmer_coverage="
                f"{region['query_kmer_coverage']:.2f}%, "
                f"shared_kmers={region['n_shared_kmers']}, "
                f"start={region['position_min']}, "
                f"end={region['position_max']}"
            )

    logger.debug(
        "\n================================================="
    )

    return regions



"""
Main entry point for query mapping and genomic region detection.

Identifies candidate DNA sequences matching the query, evaluates
their coverage and synteny, selects the best candidate seeds, and
clusters their physical Neo4j occurrences into genomic regions
based on their genomic positions.

The clustering process groups nearby occurrences independently
for each genome and merges clusters sharing physical occurrences
across genomes.

Parameters
----------
seq : str
    Input DNA query sequence.

k : int, default=13
    K-mer length used for sequence matching.

canonical : bool, default=True
    Whether to use canonical k-mers, treating reverse-complement
    k-mers as equivalent.

min_coverage : float, default=20
    Minimum query and node k-mer coverage percentage required
    for candidate selection.

min_node_size : int or None, default=None
    Minimum physical node size required for candidate selection.
    If None, no additional minimum node size is imposed.

max_selected_seeds : int, default=10000
    Maximum number of candidate seeds retained for further
    analysis.

max_distance : int, default (None) = 10% of query length
    Maximum genomic distance, in base pairs, between consecutive
    intervals for them to belong to the same genomic cluster.

min_nodes : int, default=1
    Minimum number of distinct physical Neo4j occurrences
    required for a genomic region to be retained.
    
min_synteny_score : int, default=0.1 (min 0, max 1)
    Minimum of synteny score
    required for a genomic region to be retained.
    
max_kmer_distance : int, default=20
    Maximum k-mer distance allowed when evaluating synteny
    between candidate seeds.

max_query_occurrences : int, default=50
    Maximum number of occurrences of a query k-mer considered
    during candidate detection.

print_stats : bool, default=True
    Whether to display timing information and chromosome-level
    region statistics.

Returns
-------
regions : list of dict
    Detected genomic regions, sorted by decreasing synteny score.
    Each dictionary contains:

    - chromosome : Chromosome identifier.
    - position_min : Minimum genomic position across all genomes.
    - position_max : Maximum genomic position across all genomes.
    - n_seeds : Number of unique DNA sequences represented.
    - n_nodes : Number of distinct physical Neo4j occurrences.
    - total_size : Maximum genomic span (in base pairs) among
      the genomes represented in the region.
    - score : Global cluster synteny score.
    - sum_score : Sum of individual seed synteny scores.
    - genome_positions : Minimum and maximum genomic positions
      for each genome.
    - nodes : Names of the physical Neo4j occurrences.
    - n_kmers : Number of unique k-mers represented in the region.
    - query_kmer_coverage : Percentage of unique query k-mers
      represented in the region.
    - n_shared_kmers : Number of k-mers shared by multiple
      candidate sequences.
    - kmer_codes : Unique k-mer codes represented in the region.

selected_seeds : dict
    Selected Seed objects indexed by Sequence node ID.
    These seeds are used for genomic clustering and region
    characterization.

all_seeds : np.ndarray
    All candidate seeds passing the initial filtering steps
    performed during query mapping.

query : Query or None
    Prepared query object containing the query k-mer information.
    None if no valid query could be constructed.

Notes
-----
If no valid query or selected seeds are found, the function
returns an empty region list together with the available
candidate information.

The genomic region size (total_size) is defined as the maximum
difference between the minimum and maximum genomic positions
among all genomes represented in the region.
"""
def find_regions(
    seq: str,
    k: int = 15,
    canonical: bool = True,
    min_node_coverage: float = 10,
    min_query_coverage: float = 2,
    min_node_size: int = None,
    max_selected_seeds: int = None,
    max_distance: int = None,
    min_nodes: int = 1,
    min_synteny_score=0.1,
    max_kmer_distance: int = 20,
    max_query_occurrences: int = 50,
    print_stats: bool = True,
):


    t_total = time.perf_counter()

    if not max_selected_seeds:
        max_selected_seeds = int(min(0.1*len(seq),10000))
    logger.debug(f"kmer size: {k}, max selected seeds: {max_selected_seeds}")

    # --------------------------------------------------------
    # Detect candidate seeds.
    # --------------------------------------------------------

    selected_seeds, all_seeds, query = get_seeds(
        seq=seq,
        k=k,
        canonical=canonical,
        min_node_coverage=min_node_coverage,
        min_query_coverage=min_query_coverage,
        min_node_size=min_node_size,
        max_selected_seeds=max_selected_seeds,
        max_kmer_distance=max_kmer_distance,
        max_query_occurrences=max_query_occurrences,
        timings=print_stats,
    )

    if query is None or not selected_seeds:
        logger.info("No selected seeds found.")
        return [], selected_seeds, all_seeds

    # --------------------------------------------------------
    # Cluster physical occurrences into genomic regions.
    # --------------------------------------------------------

    t0 = time.perf_counter()

    regions = cluster_selected_seeds(
        selected_seeds=selected_seeds,
        query=query,
        max_distance=max_distance,
        min_nodes=min_nodes,
        min_synteny_score=min_synteny_score,
        max_kmer_distance=max_kmer_distance,
        print_chr_stats=print_stats
    )

    t_clustering = time.perf_counter() - t0

    logger.info(
        "%d regions found from %d selected seeds in %.3f seconds.",
        len(regions),
        len(selected_seeds),
        time.perf_counter() - t_total,
    )

    if print_stats:
        logger.info(f"Region clustering: {t_clustering:.3f} s")
        logger.info(
            f"Total mapping:     "
            f"{time.perf_counter() - t_total:.3f} s"
        )

    return regions, selected_seeds, all_seeds



