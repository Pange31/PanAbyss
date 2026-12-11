"""
Place physical graph node occurrences onto a query and construct
a query-centric synteny chain.

Physical graph nodes sharing the same sequence ID are grouped
together to avoid redundant Seed processing. Candidate placements
are generated from LIS segments by grouping segments with compatible
diagonals and projecting their genomic coordinates into query space.

Candidate placements are selected globally using weighted interval
scheduling to maximize query coverage while preventing overlapping
placements.

When multiple physical nodes share the same sequence ID, selected
placements are assigned to physical occurrences according to their
mean genomic positions across the available genomes. The number of
retained physical nodes is limited by the number of distinct
non-overlapping placements available on the query.

Finally, anchors from the selected placements are combined to
calculate the global synteny and query coverage.

The algorithm prioritizes:
    - Query coverage through non-overlapping node placements.
    - The number of retained physical node occurrences.
    - LIS support for each selected placement.
    - Genomic order consistency for duplicated physical nodes.

Seed preparation and candidate generation are performed once per
sequence ID rather than once per physical node occurrence.

"""
from collections import deque
from bisect import bisect_left
import re

import numpy as np

from database.services.mapping.Seed import calculate_chains_segments_numba



"""
Convert a Seed attribute into a NumPy array of the requested type.

Missing attributes are represented by an empty array.

Parameters
----------
seed : Seed
    Seed object providing the requested attribute.

key : str
    Name of the Seed attribute to retrieve.

dtype : numpy.dtype
    Data type used for the resulting array.

Returns
-------
numpy.ndarray
    Array containing the requested Seed attribute, or an empty
    array if the attribute is missing.
"""
def _array(seed, key, dtype):
    value = getattr(seed, key, None)

    if value is None:
        return np.empty(0, dtype=dtype)

    return np.asarray(value, dtype=dtype)

"""
Generate a natural sorting key for physical node names.

Numeric portions of node names are converted to integers so that
names such as n1_2 are sorted before n1_10.

Parameters
----------
name : str
    Physical node name.

Returns
-------
tuple
    Natural sorting key suitable for use with sorted().
"""
def _natural_name_key(name):

    return tuple(
        int(part) if part.isdigit() else part.lower()
        for part in re.split(r"(\d+)", str(name))
    )


"""
Calculate the mean genomic position of a physical node occurrence.

The mean is calculated across all available genome positions.
Natural node-name ordering is used as a secondary sorting criterion
when genomic positions are identical or unavailable.

Parameters
----------
node : dict
    Physical graph node occurrence containing its name.

positions_by_name : dict
    Dictionary mapping physical node names to dictionaries of
    genome names and genomic positions.

Returns
-------
tuple
    Mean genomic position and natural node-name sorting key.
"""
def _genomic_order(node, positions_by_name):

    positions = positions_by_name.get(node.get("name"), {})

    if not positions:
        return float("inf"), _natural_name_key(node.get("name", ""))

    values = [
        float(position)
        for position in positions.values()
        if position is not None
    ]

    if not values:
        return float("inf"), _natural_name_key(node.get("name", ""))

    return (
        sum(values) / len(values),
        _natural_name_key(node.get("name", "")),
    )

"""
Load and validate the arrays required for Seed placement.

The function extracts LIS segment coordinates, orientations,
anchor weights and individual LIS anchor information.

This preparation is performed once per sequence ID and reused
for all candidate placements generated from the corresponding Seed.

Parameters
----------
seed : Seed
    Seed object containing LIS segments and anchor information.

Returns
-------
dict or None
    Dictionary containing the validated NumPy arrays and the
    number of LIS segments. Returns None if the Seed does not
    contain valid placement information.
"""
def _prepare_seed(seed):

    nseg = int(getattr(seed, "n_segments", 0))

    if nseg <= 0:
        return None

    orient = _array(seed, "seg_orient", np.int8)
    q0 = _array(seed, "seg_q_start", np.int64)
    q1 = _array(seed, "seg_q_end", np.int64)
    n0 = _array(seed, "seg_n_start", np.int64)
    n1 = _array(seed, "seg_n_end", np.int64)
    weights = _array(seed, "seg_n_anchors", np.int64)

    if not all(
        len(x) == nseg
        for x in (orient, q0, q1, n0, n1, weights)
    ):
        return None

    lis_seg = _array(seed, "lis_segment", np.int64)
    lis_q = _array(seed, "lis_query", np.int64)
    lis_n = _array(seed, "lis_node", np.int64)
    lis_o = _array(seed, "lis_orientation", np.int8)

    if not (
        len(lis_seg) == len(lis_q)
        == len(lis_n) == len(lis_o)
    ):
        return None

    if not lis_seg.size:
        return None

    if np.any(lis_seg < 0) or np.any(lis_seg >= nseg):
        return None

    return {
        "nseg": nseg,
        "orient": orient,
        "q0": q0,
        "q1": q1,
        "n0": n0,
        "n1": n1,
        "weights": weights,
        "lis_seg": lis_seg,
        "lis_q": lis_q,
        "lis_n": lis_n,
        "lis_o": lis_o,
    }

"""
Generate candidate query placements for a Seed.

LIS segments are grouped according to their orientation and
diagonal proximity. A sliding-window algorithm calculates the
query-space projection, interval coverage and total LIS support
for each candidate placement.

Candidate generation is performed once per sequence ID,
independently of the number of physical graph node occurrences.

Identical placements are removed and candidates are ranked
according to their query interval coverage, LIS support and
number of contributing segments.

The number of returned candidates is limited by the number
of available physical node occurrences.

Parameters
----------
seed_data : dict
    Validated Seed arrays returned by _prepare_seed().

sequence_id : int
    Sequence ID associated with the Seed.

max_placements : int
    Maximum number of candidate placements to retain.

tolerance : int
    Maximum allowed diagonal difference within a candidate
    placement.

Returns
-------
list of dict
    Candidate placements sorted by decreasing interval coverage,
    LIS support and number of contributing segments. Each
    candidate contains its orientation, diagonal, query interval,
    coverage, score and associated Seed data.
"""
def _best_candidate_placements(
    seed_data,
    sequence_id,
    max_placements,
    tolerance,
):

    nseg = seed_data["nseg"]

    orient = seed_data["orient"]
    q0 = seed_data["q0"]
    q1 = seed_data["q1"]
    n0 = seed_data["n0"]
    n1 = seed_data["n1"]
    weights = seed_data["weights"]

    candidates = []

    for ori in (1, -1):

        ids = np.flatnonzero(orient == ori)

        if not ids.size:
            continue

        if ori == 1:
            diag = n0[ids] - q0[ids]
        else:
            diag = n0[ids] + q1[ids]

        order = np.argsort(diag, kind="stable")

        ids = ids[order]
        diag = diag[order]

        if ori == 1:
            projected_start = n0[ids] - diag
            projected_end = n1[ids] - diag
        else:
            projected_start = -n1[ids] + diag
            projected_end = -n0[ids] + diag

        m = len(ids)

        prefix = np.empty(m + 1, dtype=np.int64)
        prefix[0] = 0
        np.cumsum(weights[ids], out=prefix[1:])

        min_q0 = deque()
        max_q1 = deque()
        min_ps = deque()
        max_pe = deque()

        left = 0
        right = 0

        for i in range(m):

            low = diag[i] - tolerance
            high = diag[i] + tolerance

            while right < m and diag[right] <= high:

                j = right

                while (
                    min_q0
                    and q0[ids[min_q0[-1]]] >= q0[ids[j]]
                ):
                    min_q0.pop()

                min_q0.append(j)

                while (
                    max_q1
                    and q1[ids[max_q1[-1]]] <= q1[ids[j]]
                ):
                    max_q1.pop()

                max_q1.append(j)

                while (
                    min_ps
                    and projected_start[min_ps[-1]]
                    >= projected_start[j]
                ):
                    min_ps.pop()

                min_ps.append(j)

                while (
                    max_pe
                    and projected_end[max_pe[-1]]
                    <= projected_end[j]
                ):
                    max_pe.pop()

                max_pe.append(j)

                right += 1

            while left < right and diag[left] < low:

                if min_q0 and min_q0[0] == left:
                    min_q0.popleft()

                if max_q1 and max_q1[0] == left:
                    max_q1.popleft()

                if min_ps and min_ps[0] == left:
                    min_ps.popleft()

                if max_pe and max_pe[0] == left:
                    max_pe.popleft()

                left += 1

            if left >= right:
                continue

            start = min(
                int(q0[ids[min_q0[0]]]),
                int(projected_start[min_ps[0]]),
            )

            end = max(
                int(q1[ids[max_q1[0]]]),
                int(projected_end[max_pe[0]]),
            )

            coverage = max(1, end - start + 1)
            score = int(prefix[right] - prefix[left])

            candidates.append({
                "sequence_id": int(sequence_id),
                "orientation": int(ori),
                "diagonal": int(diag[i]),
                "start": start,
                "end": end,
                "interval_coverage": coverage,
                "score": score,
                "n_segments": int(right - left),
                "_seed_data": seed_data,
            })

    if not candidates:
        return []

    # Remove identical candidates.
    unique = {}

    for candidate in candidates:

        key = (
            candidate["orientation"],
            candidate["diagonal"],
            candidate["start"],
            candidate["end"],
        )

        previous = unique.get(key)

        if (
            previous is None
            or candidate["score"] > previous["score"]
        ):
            unique[key] = candidate

    candidates = list(unique.values())

    # Keep only as many possible placements as physical copies.
    candidates.sort(
        key=lambda c: (
            c["interval_coverage"],
            c["score"],
            c["n_segments"],
        ),
        reverse=True,
    )

    return candidates[:max_placements]


"""
Select non-overlapping candidate placements using weighted
interval scheduling.

Candidate intervals are considered inclusive. Two placements
are compatible only when the end coordinate of the first interval
is strictly smaller than the start coordinate of the second.

The dynamic programming algorithm maximizes the following
criteria lexicographically:
    1. Total query interval coverage.
    2. Number of selected placements.
    3. Total LIS support.

Parameters
----------
candidates : list of dict
    Candidate placements containing query start and end
    coordinates, interval coverage and LIS support scores.

Returns
-------
list of dict
    Selected non-overlapping candidate placements sorted by
    increasing query coordinates.

Notes
-----
Time complexity: O(C log C), where C is the number of candidates.
"""
def _select_candidates(candidates):

    if not candidates:
        return []

    candidates = sorted(
        candidates,
        key=lambda c: (c["end"], c["start"]),
    )

    n = len(candidates)

    ends = [c["end"] for c in candidates]

    previous = np.empty(n, dtype=np.int64)

    for i, candidate in enumerate(candidates):

        previous[i] = (
            bisect_left(
                ends,
                candidate["start"],
                0,
                i,
            ) - 1
        )

    coverage = np.zeros(n + 1, dtype=np.int64)
    count = np.zeros(n + 1, dtype=np.int64)
    score = np.zeros(n + 1, dtype=np.int64)

    take = np.zeros(n, dtype=np.bool_)

    for i, candidate in enumerate(candidates):

        p = previous[i] + 1

        new_cov = (
            coverage[p] + candidate["interval_coverage"]
        )

        new_count = count[p] + 1
        new_score = score[p] + candidate["score"]

        old = (
            coverage[i],
            count[i],
            score[i],
        )

        new = (
            new_cov,
            new_count,
            new_score,
        )

        if new > old:

            coverage[i + 1] = new_cov
            count[i + 1] = new_count
            score[i + 1] = new_score

            take[i] = True

        else:

            coverage[i + 1] = coverage[i]
            count[i + 1] = count[i]
            score[i + 1] = score[i]

    selected = []

    i = n - 1

    while i >= 0:

        if take[i]:

            p = previous[i]
            base = p + 1

            expected = (
                coverage[base]
                + candidates[i]["interval_coverage"],

                count[base] + 1,

                score[base] + candidates[i]["score"],
            )

            current = (
                coverage[i + 1],
                count[i + 1],
                score[i + 1],
            )

            if expected == current:

                selected.append(candidates[i])
                i = p
                continue

        i -= 1

    selected.reverse()

    return selected

"""
Assign selected query placements to physical graph node occurrences.

Placements are grouped by sequence ID and assigned to physical
nodes according to their mean genomic positions across the
available genomes.

For forward placements, increasing genomic order corresponds
to increasing query order. For reverse placements, the genomic
order is reversed.

When fewer placements than physical node occurrences are
available, only the corresponding number of physical nodes
is retained.

Parameters
----------
selected : list of dict
    Candidate placements selected by _select_candidates().

nodes_by_sequence : dict
    Dictionary mapping sequence IDs to their physical graph
    node occurrences.

positions_by_name : dict
    Dictionary mapping physical node names to their genomic
    positions across genomes.

Returns
-------
list of dict
    Physical node occurrences assigned to selected placements,
    sorted by increasing query coordinates.
"""
def _assign_physical_nodes(
    selected,
    nodes_by_sequence,
    positions_by_name,
):


    selected_by_sequence = {}

    for candidate in selected:

        sid = candidate["sequence_id"]

        if sid not in selected_by_sequence:
            selected_by_sequence[sid] = []

        selected_by_sequence[sid].append(candidate)

    assigned = []

    for sid, placements in selected_by_sequence.items():

        physical_nodes = nodes_by_sequence[sid]

        # A placement cannot be assigned to more physical nodes
        # than there are available copies.
        placements.sort(
            key=lambda c: (
                c["start"],
                c["end"],
            )
        )

        if not placements:
            continue

        orientation = placements[0]["orientation"]

        genomic_nodes = sorted(
            physical_nodes,
            key=lambda node: _genomic_order(
                node,
                positions_by_name,
            ),
        )

        if orientation == -1:
            genomic_nodes.reverse()

        # If fewer placements than physical copies exist,
        # only the first corresponding nodes are retained.
        for node, candidate in zip(genomic_nodes, placements):

            assigned.append({
                "name": node["name"],
                "sequence_id": int(sid),
                "orientation": int(candidate["orientation"]),
                "inverted": bool(
                    candidate["orientation"] == -1
                ),
                "query_start": int(candidate["start"]),
                "query_end": int(candidate["end"]),
                "n_segments": int(candidate["n_segments"]),
                "annotations": node.get("annotations") or [],
                "_candidate": candidate,
            })

    assigned.sort(
        key=lambda x: (
            x["query_start"],
            x["query_end"],
            str(x["name"]),
        )
    )

    return assigned

"""
Build the combined anchor arrays from selected physical node placements.

For each selected placement, LIS anchors belonging to supported
segments are extracted and projected into query space using the
placement diagonal.

When multiple placements contribute an anchor at the same query
k-mer, only the anchor with the highest placement score is retained.

Parameters
----------
assigned : list of dict
    Physical node occurrences assigned to selected query placements.
    Each occurrence must contain its associated candidate placement.

Returns
-------
tuple of numpy.ndarray
    Three contiguous arrays containing:
        - Query anchor coordinates (int64).
        - Projected node anchor coordinates (int64).
        - Anchor orientations (int8).

    Empty arrays are returned when no valid anchors are available.
"""
def _build_anchors(assigned):

    anchor_q = []
    anchor_n = []
    anchor_o = []
    anchor_scores = []

    for node in assigned:

        candidate = node["_candidate"]
        seed_data = candidate["_seed_data"]

        diagonal = candidate["diagonal"]
        orientation = candidate["orientation"]

        orient = seed_data["orient"]
        n0 = seed_data["n0"]
        q0 = seed_data["q0"]
        q1 = seed_data["q1"]

        lis_seg = seed_data["lis_seg"]
        lis_q = seed_data["lis_q"]
        lis_n = seed_data["lis_n"]
        lis_o = seed_data["lis_o"]

        if orientation == 1:
            diag = n0 - q0
        else:
            diag = n0 + q1

        supported = (
            (orient == orientation)
            & (np.abs(diag - diagonal) <= candidate["_tolerance"])
        )

        mask = supported[lis_seg]

        if not np.any(mask):
            continue

        anchor_q.append(lis_q[mask])
        anchor_n.append(lis_n[mask] - diagonal)
        anchor_o.append(lis_o[mask])

        anchor_scores.append(
            np.full(
                int(np.count_nonzero(mask)),
                candidate["score"],
                dtype=np.float64,
            )
        )

    if not anchor_q:
        return (
            np.empty(0, dtype=np.int64),
            np.empty(0, dtype=np.int64),
            np.empty(0, dtype=np.int8),
        )

    q = np.concatenate(anchor_q).astype(
        np.int64,
        copy=False,
    )

    n = np.concatenate(anchor_n).astype(
        np.int64,
        copy=False,
    )

    o = np.concatenate(anchor_o).astype(
        np.int8,
        copy=False,
    )

    ranks = np.concatenate(anchor_scores)

    # Keep the highest-scoring anchor for each query k-mer.
    order = np.lexsort((-ranks, q))

    sorted_q = q[order]

    keep_mask = np.ones(
        sorted_q.size,
        dtype=np.bool_,
    )

    if sorted_q.size > 1:
        keep_mask[1:] = (
            sorted_q[1:] != sorted_q[:-1]
        )

    keep = order[keep_mask]

    return (
        np.ascontiguousarray(q[keep], dtype=np.int64),
        np.ascontiguousarray(n[keep], dtype=np.int64),
        np.ascontiguousarray(o[keep], dtype=np.int8),
    )

"""
Create an empty chaining result with the expected output structure.

Returns
-------
dict
    Empty chaining result containing zero-valued synteny,
    coverage and chain score, an empty ordered node list
    and empty anchor arrays.
"""
def _empty_result():
    return {
        "synteny": 0.0,
        "coverage": 0.0,
        "chain_score": 0.0,
        "ordered_nodes": [],
        "anchor_query": np.empty(0, dtype=np.int64),
        "anchor_node": np.empty(0, dtype=np.int64),
        "anchor_orientation": np.empty(0, dtype=np.int8),
        "n_candidates": 0,
    }

"""
Place physical graph node occurrences onto a query and construct
the global synteny chain.

Physical nodes are grouped by sequence ID so that each Seed is
prepared and processed only once, regardless of the number of
physical occurrences sharing that sequence.

Candidate placements are generated from LIS segments using their
orientation and diagonal consistency. Multiple candidate placements
can be retained for sequences having multiple physical occurrences.

A global weighted interval scheduling algorithm selects compatible
placements to maximize query coverage while preventing overlaps.

Selected placements are subsequently assigned to physical graph
nodes according to their genomic order across the available genomes.
When fewer distinct query placements than physical occurrences
are available, excess physical occurrences are discarded.

Finally, anchors from all retained placements are combined to
calculate the global synteny and query coverage.

Parameters
----------
seeds : dict
    Dictionary mapping sequence IDs to their corresponding Seed
    objects. Each Seed must provide LIS segment coordinates,
    orientations, anchor weights and individual LIS anchors.

occurrences : list of dict
    Physical graph node occurrences to place. Each occurrence
    must contain its name and sequence_id. Optional annotations
    are preserved in the resulting ordered node list.

positions : list of dict or None
    Genomic positions parallel to occurrences. Each dictionary
    maps genome names to genomic start coordinates for the
    corresponding physical node occurrence.

total_query_kmer_count : int
    Total number of unique k-mers in the query.

max_kmer_distance : int, default=20
    Maximum allowed diagonal distance used when grouping LIS
    segments into candidate placements and calculating the
    final synteny chain.


Returns
-------
dict
    Chaining result containing:
        - synteny : float
            Global synteny score calculated from the selected anchors.
        - coverage : float
            Percentage of query k-mers covered by the resulting chain.
        - chain_score : float
            Sum of LIS support scores from selected placements.
        - ordered_nodes : list of dict
            Selected physical graph node occurrences sorted by
            increasing query coordinates.
        - anchor_query : numpy.ndarray
            Query coordinates of the selected anchors.
        - anchor_node : numpy.ndarray
            Projected node coordinates of the selected anchors.
        - anchor_orientation : numpy.ndarray
            Orientations of the selected anchors.
        - n_candidates : int
            Total number of candidate placements generated.

Notes
-----
Seed preparation and candidate generation are performed once per
sequence ID. This avoids redundant processing when multiple
physical graph nodes share the same underlying sequence.

Candidate selection uses weighted interval scheduling with
a time complexity of O(C log C), where C is the number of
generated candidate placements.
"""
def build_chain(
    seeds,
    occurrences,
    positions,
    total_query_kmer_count,
    max_kmer_distance=20
):

    nodes = occurrences

    if (
        not nodes
        or not seeds
        or total_query_kmer_count <= 1
    ):
        return _empty_result()

    if max_kmer_distance < 0:
        raise ValueError(
            "max_kmer_distance must be >= 0"
        )

    tolerance = int(max_kmer_distance)

    nodes_by_sequence = {}
    positions_by_name = {}

    # Group physical nodes by sequence_id.
    for i, node in enumerate(nodes):

        node_name = node.get("name")
        sequence_id = node.get("sequence_id")

        if node_name is None or sequence_id is None:
            continue

        try:
            sid = int(sequence_id)
        except (TypeError, ValueError):
            continue

        seed = seeds.get(sid)

        if seed is None:
            continue

        if sid not in nodes_by_sequence:
            nodes_by_sequence[sid] = []

        nodes_by_sequence[sid].append(node)

        if positions is not None and i < len(positions):
            positions_by_name[node_name] = positions[i] or {}

    if not nodes_by_sequence:
        return _empty_result()

    all_candidates = []

    # One Seed preparation and one placement computation per sequence.
    for sid, physical_nodes in nodes_by_sequence.items():

        seed = seeds.get(sid)

        seed_data = _prepare_seed(seed)

        if seed_data is None:
            continue

        candidates = _best_candidate_placements(
            seed_data=seed_data,
            sequence_id=sid,
            max_placements=len(physical_nodes),
            tolerance=tolerance,
        )

        for candidate in candidates:
            candidate["_tolerance"] = tolerance

        all_candidates.extend(candidates)

    if not all_candidates:
        return _empty_result()

    selected = _select_candidates(all_candidates)

    if not selected:
        return _empty_result()

    # Assign placements to physical graph nodes.
    ordered_nodes = _assign_physical_nodes(
        selected,
        nodes_by_sequence,
        positions_by_name,
    )

    if not ordered_nodes:
        return _empty_result()

    # Build anchors only after placement selection.
    anchor_query, anchor_node, anchor_orientation = (
        _build_anchors(ordered_nodes)
    )

    if anchor_query.size == 0:
        return _empty_result()

    synteny, coverage, *_ = calculate_chains_segments_numba(
        anchor_query,
        anchor_node,
        anchor_orientation,
        int(max_kmer_distance),
        int(total_query_kmer_count),
    )

    # Remove internal candidate data from the public result.
    public_nodes = []

    for node in ordered_nodes:

        public_nodes.append({
            "name": node["name"],
            "sequence_id": node["sequence_id"],
            "orientation": node["orientation"],
            "inverted": node["inverted"],
            "query_start": node["query_start"],
            "query_end": node["query_end"],
            "n_segments": node["n_segments"],
            "annotations": node["annotations"],
        })

    return {
        "synteny": float(synteny),
        "coverage": float(coverage),
        "chain_score": float(
            sum(candidate["score"] for candidate in selected)
        ),
        "ordered_nodes": public_nodes,
        "anchor_query": anchor_query,
        "anchor_node": anchor_node,
        "anchor_orientation": anchor_orientation,
        "n_candidates": int(len(all_candidates)),
    }
