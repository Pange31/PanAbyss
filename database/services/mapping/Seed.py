import numpy as np
from numba import njit

from database.services.mapping.index_kmer_requests import encode_kmers

"""
Build anchor correspondences between query elements and node elements.

For each node, the function searches for matching query elements based
on their codes. Each valid match generates an anchor linking a query
position to a node index, together with their relative orientation.

Only matches whose number of occurrences in the query does not exceed
`max_query_occurrences` are retained. This filtering helps avoid
ambiguous matches caused by codes that appear too frequently in the
query.

The function uses a two-pass strategy:
    1. Count the exact number of valid anchors to allocate output arrays
       with the required size.
    2. Populate the preallocated arrays with query positions, node
       indices, and relative orientations.

The implementation is optimized for performance using Numba's JIT
compilation (`@njit`) and avoids dynamic array resizing.

Parameters
----------
query_codes : numpy.ndarray
    Sorted array of codes associated with query elements.
    Multiple occurrences of the same code are allowed.

query_positions : numpy.ndarray
    Array containing the original positions or indices of query
    elements. Its length must match `query_codes`.

query_orientations : numpy.ndarray
    Array containing the orientation values associated with query
    elements. Used only when `has_query_orientations` is True.
    Its length must match `query_codes` when orientations are enabled.

has_query_orientations : bool
    Indicates whether query orientation information is available.

    If True, the relative orientation is computed as the product of
    the query orientation and the corresponding node orientation.

    If False, all generated anchors are assigned a default orientation
    of +1.

node_codes : numpy.ndarray
    Array containing the codes associated with node elements.
    Each element is compared against `query_codes` to identify matches.

node_orientations : numpy.ndarray
    Array containing the orientation values associated with node
    elements. Its length must match `node_codes`.

max_query_occurrences : int
    Maximum allowed number of occurrences of a given code in the query.
    Codes occurring more frequently than this threshold are ignored
    when generating anchors.

Returns
-------
anchor_query : numpy.ndarray
    One-dimensional array of dtype int64 containing the query positions
    associated with each generated anchor.

anchor_node : numpy.ndarray
    One-dimensional array of dtype int64 containing the indices of the
    corresponding nodes.

anchor_orientation : numpy.ndarray
    One-dimensional array of dtype int8 containing the relative
    orientation of each anchor.

    Possible values:
        +1 : Same orientation.
        -1 : Opposite orientation.

Notes
-----
- The three returned arrays always have the same length.
- Each anchor represents a correspondence between one query element
  and one node element sharing the same code.
- A node may generate multiple anchors if its code appears multiple
  times in the query.
- Nodes with no matching query code are ignored.
- Nodes whose matching code occurs more than `max_query_occurrences`
  times in the query are ignored.
- The function assumes that `query_codes` is sorted in ascending order,
  as required by `numpy.searchsorted`.
- If no valid anchors are found, three empty arrays with the expected
  data types are returned.

Complexity
----------
Let:
    N = number of nodes
    Q = number of query elements
    A = number of generated anchors

Time complexity:
    O(N * log(Q) + A)

The algorithm performs two binary searches per node during each of
the two passes, resulting in O(N * log(Q) + A) overall complexity.

Space complexity:
    O(A)

The output arrays are preallocated using the exact number of valid
anchors, avoiding unnecessary memory allocations or resizing.

Implementation Details
----------------------
The relative orientation is calculated as:

    relative_orientation = query_orientation * node_orientation

The resulting value is normalized to either +1 or -1:

    orientation = -1 if relative_orientation < 0 else +1

When query orientations are unavailable, the relative orientation
defaults to +1.
"""


@njit(cache=True)
def build_anchors_numba(
        query_codes,
        query_positions,
        query_orientations,
        has_query_orientations,
        node_codes,
        node_orientations,
        max_query_occurrences,
):
    n_node = node_codes.size
    n_anchors = 0

    # First pass: calculate the exact number of anchors.
    for i in range(n_node):
        code = node_codes[i]
        left = np.searchsorted(query_codes, code, side="left")
        right = np.searchsorted(query_codes, code, side="right")
        occurrences = right - left

        if occurrences == 0 or occurrences > max_query_occurrences:
            continue

        n_anchors += occurrences

    if n_anchors == 0:
        return (
            np.empty(0, dtype=np.int64),
            np.empty(0, dtype=np.int64),
            np.empty(0, dtype=np.int8),
        )

    anchor_query = np.empty(n_anchors, dtype=np.int64)
    anchor_node = np.empty(n_anchors, dtype=np.int64)
    anchor_orientation = np.empty(n_anchors, dtype=np.int8)

    # Second pass: populate the anchor arrays.
    index = 0

    for i in range(n_node):
        code = node_codes[i]
        left = np.searchsorted(query_codes, code, side="left")
        right = np.searchsorted(query_codes, code, side="right")
        occurrences = right - left

        if occurrences == 0 or occurrences > max_query_occurrences:
            continue

        node_orientation = node_orientations[i]

        for j in range(left, right):
            if has_query_orientations:
                relative_orientation = (
                        query_orientations[j] * node_orientation
                )
            else:
                relative_orientation = 1

            orientation = -1 if relative_orientation < 0 else 1

            anchor_query[index] = query_positions[j]
            anchor_node[index] = i
            anchor_orientation[index] = orientation

            index += 1

    return anchor_query, anchor_node, anchor_orientation


"""
Calculate a normalized synteny score from anchor correspondences.

The function identifies coherent chains of anchors by grouping them
according to their diagonal positions and orientations, then computing
the Longest Increasing Subsequence (LIS) within each group.

The algorithm uses a multi-stage strategy:

    1. Orientation separation:
       Anchors are processed independently according to their relative
       orientation (+1 or -1).

    2. Diagonal clustering:
       Each anchor is assigned a diagonal value based on its orientation.
       Anchors are sorted by their diagonal values and grouped dynamically.
       Two consecutive anchors belong to the same cluster if the difference
       between their diagonal values is less than or equal to
       `max_kmer_distance`.

    3. Chain detection:
       Within each cluster, anchors are sorted by node position and the
       Longest Increasing Subsequence (LIS) of their query positions is
       computed using a binary search approach.

       Reverse-oriented anchors use negated query positions during LIS
       computation so that both orientations can use the same algorithm.

    4. LIS reconstruction:
       For each cluster containing a valid LIS (at least two anchors),
       the selected anchors are reconstructed and their minimum and maximum
       query positions are used to define a query interval.

       Each anchor belonging to a selected LIS receives a score equal
       to the length of that LIS. Other anchors retain a score of zero.

    5. Interval merging:
       All query intervals obtained from valid LIS are sorted and merged.
       Overlapping or adjacent intervals are combined to avoid counting
       the same query positions multiple times.

    6. Global coverage calculation:
       The total length of the merged intervals is normalized by the
       total number of possible query k-mer positions.

    7. Anchor support calculation:
       The total number of anchors belonging to selected LIS is normalized
       by the total number of possible query k-mer positions.
       A logarithmic saturation function is applied to this fraction.

    8. Final score calculation:
       The final synteny score combines global query coverage and anchor
       support.

The final score is calculated as:

    global_coverage = min(1.0, global_covered_length / total_query_kmer_count)

    anchor_fraction = min(1.0, total_lis_anchors / total_query_kmer_count)

    anchor_support = log(1 + anchor_scale * anchor_fraction) / log(1 + anchor_scale)

    spatial_score = sqrt(global_coverage)

    synteny_score = spatial_score * anchor_support

where:

    anchor_scale = 100.0

The final score is capped at 1.0.

Parameters
----------
anchor_query : numpy.ndarray
    One-dimensional array containing the query positions associated
    with each anchor.

anchor_node : numpy.ndarray
    One-dimensional array containing the node positions associated
    with each anchor.

anchor_orientation : numpy.ndarray
    One-dimensional array containing the relative orientation of
    each anchor.

    Possible values:
        +1 : Forward orientation.
        -1 : Reverse orientation.

max_kmer_distance : int
    Maximum allowed difference between the diagonal values of two
    consecutive anchors belonging to the same cluster.

total_query_kmer_count : int
    Total number of possible k-mer positions in the query sequence.

    Usually calculated as:

        len(query_sequence) - k + 1

    This value is used to normalize global query coverage and
    anchor support.

Returns
-------
synteny_score : float
    Normalized synteny score ranging from 0.0 to 1.0.

    A score close to 1.0 indicates extensive query coverage supported
    by a large number of anchors belonging to coherent LIS chains.

    A score close to 0.0 indicates limited query coverage, weak anchor
    support, or the absence of valid chains.

anchor_scores : numpy.ndarray
    One-dimensional array of dtype int64 containing the LIS length
    assigned to each anchor belonging to a selected LIS.

    Anchors not belonging to a selected LIS retain a score of zero.

Notes
-----
- All input arrays are expected to have the same length.
- Anchor orientations are expected to be either +1 or -1.
- Forward and reverse orientations are processed independently.
- Forward-oriented anchors use the following diagonal:

      diagonal = node_position - query_position

- Reverse-oriented anchors use the following diagonal:

      diagonal = node_position + query_position

- Only LIS containing at least two anchors contribute to the
  synteny score.
- The query interval of each LIS is defined by the minimum and
  maximum query positions among its reconstructed anchors.
- Query intervals that overlap or are adjacent are merged before
  calculating global coverage.
- Merging intervals prevents overlapping query regions from being
  counted multiple times in the coverage calculation.
- The anchor support uses a logarithmic saturation function with
  a fixed scaling parameter:

      anchor_scale = 100.0

- The spatial component is the square root of global query coverage.
- The final score is the product of spatial coverage and anchor support.
- If no valid LIS is detected, the function returns a score of 0.0
  and an array of zero-valued anchor scores.
- If the total query k-mer count is less than or equal to 1,
  the function returns 0.0 and an empty anchor score array.

"""


@njit(cache=True)
def calculate_chains_numba(
        anchor_query,
        anchor_node,
        anchor_orientation,
        max_kmer_distance,
        total_query_kmer_count,
):
    n = anchor_query.size

    if n == 0 or total_query_kmer_count <= 1:
        return 0.0, np.empty(0, dtype=np.int64)

    diagonals = np.empty(n, dtype=np.int64)
    anchor_indices = np.empty(n, dtype=np.int64)

    anchor_scores = np.zeros(n, dtype=np.int64)

    expected_kmer_count = total_query_kmer_count

    # Anchor contribution parameter
    anchor_scale = 100.0
    log_denominator = np.log(1.0 + anchor_scale)

    # Store all LIS intervals
    interval_starts = np.empty(n, dtype=np.int64)
    interval_ends = np.empty(n, dtype=np.int64)

    # Total number of anchors belonging to selected LIS
    total_lis_anchors = 0

    interval_count = 0

    # =========================================================
    # STEP 1: Process each orientation independently
    # =========================================================

    for orientation_value in (1, -1):

        orientation_count = 0

        for anchor_index in range(n):

            if anchor_orientation[anchor_index] != orientation_value:
                continue

            query_position = anchor_query[anchor_index]
            node_position = anchor_node[anchor_index]

            if orientation_value == 1:
                diagonal = node_position - query_position
            else:
                diagonal = node_position + query_position

            diagonals[orientation_count] = diagonal
            anchor_indices[orientation_count] = anchor_index

            orientation_count += 1

        if orientation_count < 2:
            continue

        # Sort anchors by diagonal
        sorted_positions = np.argsort(diagonals[:orientation_count])

        # =====================================================
        # STEP 2: Identify diagonal clusters
        # =====================================================

        cluster_start = 0

        for i in range(1, orientation_count + 1):

            if (
                    i == orientation_count
                    or diagonals[sorted_positions[i]]
                    - diagonals[sorted_positions[i - 1]]
                    > max_kmer_distance
            ):

                cluster_end = i
                cluster_size = cluster_end - cluster_start

                # =================================================
                # STEP 3: Compute LIS
                # =================================================

                if cluster_size >= 2:

                    cluster_anchor_indices = anchor_indices[sorted_positions[cluster_start:cluster_end]]

                    node_order = np.argsort(anchor_node[cluster_anchor_indices])

                    tails = np.empty(
                        cluster_size,
                        dtype=np.int64
                    )

                    tails_indices = np.empty(
                        cluster_size,
                        dtype=np.int64
                    )

                    predecessors = np.full(
                        cluster_size,
                        -1,
                        dtype=np.int64
                    )

                    lis_length = 0

                    # Calculate LIS
                    for j in range(cluster_size):

                        anchor_index = cluster_anchor_indices[node_order[j]]

                        query_position = anchor_query[anchor_index]

                        if orientation_value == -1:
                            query_position = -query_position

                        search_start = 0
                        search_end = lis_length

                        while search_start < search_end:

                            search_middle = (search_start + search_end) // 2

                            if tails[search_middle] < query_position:
                                search_start = search_middle + 1
                            else:
                                search_end = search_middle

                        if search_start > 0:
                            predecessors[j] = tails_indices[search_start - 1]

                        tails[search_start] = query_position
                        tails_indices[search_start] = j

                        if search_start == lis_length:
                            lis_length += 1

                    # =================================================
                    # STEP 4: Reconstruct LIS
                    # =================================================

                    if lis_length >= 2:

                        current_index = tails_indices[lis_length - 1]

                        min_query_position = np.iinfo(np.int64).max

                        max_query_position = np.iinfo(np.int64).min

                        # Reconstruct selected LIS
                        while current_index != -1:

                            anchor_index = cluster_anchor_indices[node_order[current_index]]

                            query_position = anchor_query[anchor_index]

                            if query_position < min_query_position:
                                min_query_position = query_position

                            if query_position > max_query_position:
                                max_query_position = query_position

                            anchor_scores[anchor_index] = lis_length

                            current_index = predecessors[current_index]

                        # =================================================
                        # STEP 5: Store LIS interval
                        # =================================================

                        interval_starts[interval_count] = (min_query_position)

                        interval_ends[interval_count] = (max_query_position)

                        interval_count += 1

                        total_lis_anchors += lis_length

                # Next cluster
                cluster_start = i

    # =========================================================
    # STEP 6: Merge all LIS intervals
    # =========================================================

    if interval_count == 0:
        return 0.0, anchor_scores

    sorted_intervals = np.argsort(interval_starts[:interval_count])

    global_covered_length = 0

    current_start = interval_starts[sorted_intervals[0]]

    current_end = interval_ends[sorted_intervals[0]]

    for i in range(1, interval_count):

        idx = sorted_intervals[i]

        next_start = interval_starts[idx]
        next_end = interval_ends[idx]

        # Intervals overlap or are adjacent
        if next_start <= current_end + 1:

            if next_end > current_end:
                current_end = next_end

        else:

            # Finalize current interval
            global_covered_length += (current_end - current_start + 1)

            # Start next interval
            current_start = next_start
            current_end = next_end

    # Final interval
    global_covered_length += (current_end - current_start + 1)

    # =========================================================
    # STEP 7: Calculate global coverage
    # =========================================================

    global_coverage = min(1.0, global_covered_length / expected_kmer_count)

    # =========================================================
    # STEP 8: Calculate anchor support
    # =========================================================

    anchor_fraction = min(1.0, total_lis_anchors / expected_kmer_count)

    anchor_support = (np.log(1.0 + anchor_scale * anchor_fraction) / log_denominator)

    # =========================================================
    # STEP 9: Final synteny score
    # =========================================================

    spatial_score = np.sqrt(global_coverage)

    synteny = spatial_score * anchor_support

    synteny = min(1.0, synteny)

    return synteny, anchor_scores


"""
Calculate the synteny score of a set of anchors AND return the LIS segments.

This function applies exactly the same algorithm (and the same score) as
calculate_chains_numba, but it additionally returns every selected LIS as
an explicit segment. The segments are what the chaining step
(chaining.py) orders to build the best virtual node.

A segment is one LIS (one diagonal cluster, one orientation) described by:
    - its query interval   [seg_q_start, seg_q_end]
    - its node interval    [seg_n_start, seg_n_end]
    - its orientation      (+1 forward, -1 reverse)
    - its number of anchors (LIS length)

For a forward segment seg_n_start is paired with seg_q_start.
For a reverse segment seg_n_start is paired with seg_q_end
(the query decreases when the node position increases).

Returns
-------
synteny : float
    Same score as calculate_chains_numba.
coverage : float
    Fraction of the query k-mers covered by the merged LIS intervals
    (value of global_coverage, between 0 and 1).
anchor_segment : numpy.ndarray (int64)
    For every anchor, the index of the segment it belongs to,
    or -1 when the anchor is not part of any selected LIS.
seg_q_start, seg_q_end, seg_n_start, seg_n_end : numpy.ndarray (int64)
seg_orient : numpy.ndarray (int8)
seg_n_anchors : numpy.ndarray (int64)
"""


@njit(cache=True)
def calculate_chains_segments_numba(
        anchor_query,
        anchor_node,
        anchor_orientation,
        max_kmer_distance,
        total_query_kmer_count,
):
    n = anchor_query.size

    # A segment needs at least two anchors.
    max_segments = n // 2 + 1

    seg_q_start = np.empty(max_segments, dtype=np.int64)
    seg_q_end = np.empty(max_segments, dtype=np.int64)
    seg_n_start = np.empty(max_segments, dtype=np.int64)
    seg_n_end = np.empty(max_segments, dtype=np.int64)
    seg_orient = np.empty(max_segments, dtype=np.int8)
    seg_n_anchors = np.empty(max_segments, dtype=np.int64)

    anchor_segment = np.full(n, -1, dtype=np.int64)

    if n == 0 or total_query_kmer_count <= 1:
        return (
            0.0, 0.0, anchor_segment,
            seg_q_start[:0], seg_q_end[:0],
            seg_n_start[:0], seg_n_end[:0],
            seg_orient[:0], seg_n_anchors[:0],
        )

    diagonals = np.empty(n, dtype=np.int64)
    anchor_indices = np.empty(n, dtype=np.int64)

    expected_kmer_count = total_query_kmer_count

    anchor_scale = 100.0
    log_denominator = np.log(1.0 + anchor_scale)

    total_lis_anchors = 0
    segment_count = 0

    # =========================================================
    # STEP 1: Process each orientation independently
    # =========================================================

    for orientation_value in (1, -1):

        orientation_count = 0

        for anchor_index in range(n):

            if anchor_orientation[anchor_index] != orientation_value:
                continue

            query_position = anchor_query[anchor_index]
            node_position = anchor_node[anchor_index]

            if orientation_value == 1:
                diagonal = node_position - query_position
            else:
                diagonal = node_position + query_position

            diagonals[orientation_count] = diagonal
            anchor_indices[orientation_count] = anchor_index

            orientation_count += 1

        if orientation_count < 2:
            continue

        sorted_positions = np.argsort(diagonals[:orientation_count])

        # =====================================================
        # STEP 2: Identify diagonal clusters
        # =====================================================

        cluster_start = 0

        for i in range(1, orientation_count + 1):

            if (
                    i == orientation_count
                    or diagonals[sorted_positions[i]]
                    - diagonals[sorted_positions[i - 1]]
                    > max_kmer_distance
            ):

                cluster_end = i
                cluster_size = cluster_end - cluster_start

                # =================================================
                # STEP 3: Compute LIS
                # =================================================

                if cluster_size >= 2:

                    cluster_anchor_indices = anchor_indices[
                        sorted_positions[cluster_start:cluster_end]
                    ]

                    node_order = np.argsort(
                        anchor_node[cluster_anchor_indices]
                    )

                    tails = np.empty(cluster_size, dtype=np.int64)
                    tails_indices = np.empty(cluster_size, dtype=np.int64)
                    predecessors = np.full(cluster_size, -1, dtype=np.int64)

                    lis_length = 0

                    for j in range(cluster_size):

                        anchor_index = cluster_anchor_indices[node_order[j]]

                        query_position = anchor_query[anchor_index]

                        if orientation_value == -1:
                            query_position = -query_position

                        search_start = 0
                        search_end = lis_length

                        while search_start < search_end:

                            search_middle = (search_start + search_end) // 2

                            if tails[search_middle] < query_position:
                                search_start = search_middle + 1
                            else:
                                search_end = search_middle

                        if search_start > 0:
                            predecessors[j] = tails_indices[search_start - 1]

                        tails[search_start] = query_position
                        tails_indices[search_start] = j

                        if search_start == lis_length:
                            lis_length += 1

                    # =================================================
                    # STEP 4: Reconstruct LIS and store the segment
                    # =================================================

                    if lis_length >= 2:

                        current_index = tails_indices[lis_length - 1]

                        min_query_position = np.iinfo(np.int64).max
                        max_query_position = np.iinfo(np.int64).min
                        min_node_position = np.iinfo(np.int64).max
                        max_node_position = np.iinfo(np.int64).min

                        while current_index != -1:

                            anchor_index = cluster_anchor_indices[node_order[current_index]]

                            query_position = anchor_query[anchor_index]
                            node_position = anchor_node[anchor_index]

                            if query_position < min_query_position:
                                min_query_position = query_position

                            if query_position > max_query_position:
                                max_query_position = query_position

                            if node_position < min_node_position:
                                min_node_position = node_position

                            if node_position > max_node_position:
                                max_node_position = node_position

                            anchor_segment[anchor_index] = segment_count

                            current_index = predecessors[current_index]

                        seg_q_start[segment_count] = min_query_position
                        seg_q_end[segment_count] = max_query_position
                        seg_n_start[segment_count] = min_node_position
                        seg_n_end[segment_count] = max_node_position
                        seg_orient[segment_count] = orientation_value
                        seg_n_anchors[segment_count] = lis_length

                        segment_count += 1
                        total_lis_anchors += lis_length

                cluster_start = i

    # =========================================================
    # STEP 5: Merge all LIS intervals and compute the score
    # =========================================================

    if segment_count == 0:
        return (
            0.0, 0.0, anchor_segment,
            seg_q_start[:0], seg_q_end[:0],
            seg_n_start[:0], seg_n_end[:0],
            seg_orient[:0], seg_n_anchors[:0],
        )

    sorted_intervals = np.argsort(seg_q_start[:segment_count])

    global_covered_length = 0

    current_start = seg_q_start[sorted_intervals[0]]
    current_end = seg_q_end[sorted_intervals[0]]

    for i in range(1, segment_count):

        idx = sorted_intervals[i]

        next_start = seg_q_start[idx]
        next_end = seg_q_end[idx]

        if next_start <= current_end + 1:

            if next_end > current_end:
                current_end = next_end

        else:

            global_covered_length += (current_end - current_start + 1)

            current_start = next_start
            current_end = next_end

    global_covered_length += (current_end - current_start + 1)

    global_coverage = min(1.0, global_covered_length / expected_kmer_count)

    anchor_fraction = min(1.0, total_lis_anchors / expected_kmer_count)

    anchor_support = np.log(1.0 + anchor_scale * anchor_fraction) / log_denominator

    synteny = min(1.0, np.sqrt(global_coverage) * anchor_support)

    return (
        synteny, global_coverage, anchor_segment,
        seg_q_start[:segment_count], seg_q_end[:segment_count],
        seg_n_start[:segment_count], seg_n_end[:segment_count],
        seg_orient[:segment_count], seg_n_anchors[:segment_count],
    )


"""
Represents a unique candidate sequence (Neo4j Sequence node).

A sequence can have multiple physical occurrences in the graph.
These occurrences are stored in neo4j_nodes, each preserving
its own name and genomic location properties.
"""


class Seed:
    def __init__(
            self,
            sequence_id: int,
            count: int,
            size: int,
            coverage: float,
            query_coverage: float,
            sequence: str = None,
            query_coverage_count: int = None,
            kmer_codes=None,
    ):
        # Sequence node attributes.
        self.sequence_id = int(sequence_id)
        self.count = int(count)
        self.size = int(size)
        self.coverage = float(coverage)
        self.query_coverage = float(query_coverage)

        # Sequence data.
        self.sequence = sequence
        self.synteny = 0.0
        self.anchor_scores = None

        # K-mer codes and orientations.
        self.kmer_codes = (
            np.ascontiguousarray(kmer_codes, dtype=np.uint32)
            if kmer_codes is not None
            else np.empty(0, dtype=np.uint32)
        )
        self.matched_kmer_codes = self.kmer_codes.copy()

        self.kmer_orientations = np.empty(
            0,
            dtype=np.int8,
        )

        # Anchors used for cluster-level synteny.
        self.anchor_query = np.empty(0, dtype=np.int64)
        self.anchor_node = np.empty(0, dtype=np.int64)
        self.anchor_orientation = np.empty(0, dtype=np.int8)

        # LIS segments (filled by calculate_synteny) used by chaining.py.
        self._clear_segments()

        # Physical Neo4j Node occurrences associated with this sequence.
        self.neo4j_nodes = []
        self.node_names = []

        # Additional query coverage information.
        self.query_coverage_count = query_coverage_count

    # ========================================================
    # Properties
    # ========================================================

    @property
    def node_id(self):
        """
        Return the Sequence node identifier.

        This identifier is different from the name of a physical
        Node occurrence.
        """
        return self.sequence_id

    @property
    def name(self):
        """Return the names of all physical Node occurrences."""
        return self.node_names

    # ========================================================
    # LIS segments
    # ========================================================

    def _clear_segments(self):
        """
        Reset the LIS segments.

        Segments are the LIS selected by calculate_synteny. Each one has
        a query interval, a node interval, an orientation and a number
        of anchors. The lis_* arrays keep only the anchors that belong
        to a selected LIS (lis_segment gives the segment of each one).
        """
        empty_i64 = np.empty(0, dtype=np.int64)

        self.anchor_segment = empty_i64
        self.seg_q_start = empty_i64
        self.seg_q_end = empty_i64
        self.seg_n_start = empty_i64
        self.seg_n_end = empty_i64
        self.seg_orient = np.empty(0, dtype=np.int8)
        self.seg_n_anchors = empty_i64

        self.lis_query = empty_i64
        self.lis_node = empty_i64
        self.lis_orientation = np.empty(0, dtype=np.int8)
        self.lis_segment = empty_i64

    @property
    def n_segments(self):
        """Return the number of selected LIS segments."""
        return int(self.seg_q_start.size)

    # ========================================================
    # Neo4j node management
    # ========================================================

    def add_neo4j_node(self, properties):
        """
        Add a physical Node occurrence only once.
        Different physical nodes may share the same sequence_id.
        """
        data = dict(properties)

        node_name = data.get("name")

        if node_name is None:
            raise ValueError("A physical Node occurrence has no 'name'.")

        if node_name in self.node_names:
            return

        self.node_names.append(node_name)
        self.neo4j_nodes.append(data)

    # ========================================================
    # Synteny calculation
    # ========================================================
    """
    Calculate the synteny score between this Seed and a Query.

    The calculation consists of three main steps:
    1. Encode the Seed sequence into k-mers.
    2. Build anchors between matching query and Seed k-mers.
    3. Calculate collinear chains from these anchors.

    Optional timing information can be collected for each step.
    """

    def calculate_synteny(
            self,
            query,
            max_kmer_distance: int = 20,
            max_query_occurrences: int = 50,
            timings: dict = None,
    ) -> float:

        import time

        if max_kmer_distance < 0:
            raise ValueError("max_kmer_distance must be >= 0")

        if max_query_occurrences < 1:
            raise ValueError("max_query_occurrences must be >= 1")

        self._clear_segments()

        if not query.has_kmers or self.sequence is None:
            self.synteny = 0.0
            return self.synteny

        # ----------------------------------------------------
        # Encode Seed k-mers.
        # ----------------------------------------------------

        t0 = time.perf_counter()

        node_codes, node_orientations = encode_kmers(
            self.sequence,
            k=query.k,
            canonical=query.canonical,
            orientations=True,
        )

        node_codes = np.ascontiguousarray(
            node_codes,
            dtype=np.uint32,
        )

        node_orientations = np.ascontiguousarray(
            node_orientations,
            dtype=np.int8,
        )

        # Store the k-mers and orientations associated with this Seed.
        self.kmer_codes = node_codes
        self.kmer_orientations = node_orientations

        if timings is not None:
            timings["encoding"] = timings.get("encoding", 0.0) + (
                    time.perf_counter() - t0
            )

        if node_codes.size == 0:
            self.synteny = 0.0
            return self.synteny

        # ----------------------------------------------------
        # Build anchors.
        # ----------------------------------------------------

        t0 = time.perf_counter()

        anchors = build_anchors_numba(
            query.sorted_kmer_codes,
            query.sorted_positions,
            query.sorted_orientations,
            True,
            node_codes,
            node_orientations,
            max_query_occurrences,
        )

        if timings is not None:
            timings["anchors"] = timings.get("anchors", 0.0) + (
                    time.perf_counter() - t0
            )

        anchor_query, anchor_node, anchor_orientation = anchors
        # Store anchors for subsequent cluster-level calculations.
        self.anchor_query = anchor_query
        self.anchor_node = anchor_node
        self.anchor_orientation = anchor_orientation

        if anchor_query.size == 0:
            self.synteny = 0.0
            return self.synteny

        # ----------------------------------------------------
        # Calculate collinear chains.
        # ----------------------------------------------------

        t0 = time.perf_counter()
        total_query_kmer_count = len(query.sequence) - query.k + 1

        (
            self.synteny,
            _coverage,
            self.anchor_segment,
            self.seg_q_start,
            self.seg_q_end,
            self.seg_n_start,
            self.seg_n_end,
            self.seg_orient,
            self.seg_n_anchors,
        ) = calculate_chains_segments_numba(
            self.anchor_query,
            self.anchor_node,
            self.anchor_orientation,
            max_kmer_distance,
            total_query_kmer_count
        )

        # Anchors that belong to a selected LIS.
        in_lis = self.anchor_segment >= 0

        self.lis_query = self.anchor_query[in_lis]
        self.lis_node = self.anchor_node[in_lis]
        self.lis_orientation = self.anchor_orientation[in_lis]
        self.lis_segment = self.anchor_segment[in_lis]

        # Keep the previous per-anchor score (LIS length) for compatibility.
        self.anchor_scores = np.zeros(self.anchor_query.size, dtype=np.int64)
        if self.lis_segment.size:
            self.anchor_scores[in_lis] = self.seg_n_anchors[self.lis_segment]

        if timings is not None:
            timings["chains"] = timings.get("chains", 0.0) + (
                    time.perf_counter() - t0
            )

        return self.synteny