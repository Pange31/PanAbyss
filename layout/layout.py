"""
Created on 02/12/2026

@author: fgraziani

This file implements specific layouts used for cytoscape representation.
"""
import math
"""
Reference-anchored graph layout for Dash Cytoscape.
 
Reference nodes are placed on a horizontal line. The other nodes are split
into paths, highest flow first, and each path is drawn as an arc between the
two already placed nodes it is attached to. All positions are computed in
Python, so Cytoscape only applies the "preset" layout.
"""

import math
from collections import Counter

MAX_ARC_ANGLE = 1.85 * math.pi   # largest arc opening (almost a full circle)
MAX_OVERLAP_RATIO = 0.05         # accepted fraction of overlapping nodes
MAX_TESTED_NODES = 60            # nodes sampled per path for the overlap test


def _to_float(value, default):
    try:
        number = float(value)
    except (TypeError, ValueError):
        return default
    return number if math.isfinite(number) else default

"""
Grid of placed nodes, used to test overlaps in near constant time.

The size of a cell is set to be the 95th centile of nodes size.
x and y are the coordinates of a node.


Parameters
----------
cell_size : float
    Width and height of a grid cell.
"""
class _SpatialGrid:
    def __init__(self, cell_size):
        #Create an empty grid.
        self.cell_size = cell_size
        self.cells = {}

    def _covered_cells(self, x, y, radius):
        #List the grid cells covered by a node.
        size = self.cell_size
        for column in range(int((x - radius) // size), int((x + radius) // size) + 1):
            for row in range(int((y - radius) // size), int((y + radius) // size) + 1):
                yield column, row

    def add(self, x, y, radius):
        #Register a placed node.
        for key in self._covered_cells(x, y, radius):
            self.cells.setdefault(key, []).append((x, y, radius))

    def collides(self, x, y, radius):
        #Test whether a node would overlap a registered node.

        for key in self._covered_cells(x, y, radius):
            for other_x, other_y, other_radius in self.cells.get(key, ()):
                min_distance = radius + other_radius
                if (x - other_x) ** 2 + (y - other_y) ** 2 < min_distance ** 2:
                    return True
        return False

"""
Place the nodes of a path on a circular arc between two points.

A short path gives a flat arc of the requested height. A path much longer
than the distance between its ends (large insertion) closes into a circle.

Parameters
----------
start, end : tuple
    (x, y) ends of the arc.

arc_direction : tuple
    Unit vector toward which the arc should bulge.

node_radii : list
    Radius of each node, in path order.

height : float
    Requested arc height.

node_gap : float
    Free space between two consecutive nodes.

Returns
-------
tuple
    (points, center): node positions and center of the circle.
"""
def _arc_positions(start, end, arc_direction, node_radii, height, node_gap):

    (start_x, start_y), (end_x, end_y) = start, end
    chord = math.hypot(end_x - start_x, end_y - start_y)
    if chord > 1e-9:
        chord_x, chord_y = (end_x - start_x) / chord, (end_y - start_y) / chord
    else:
        chord_x, chord_y = 1.0, 0.0

    # Normal: part of the bulge direction perpendicular to the chord
    projection = arc_direction[0] * chord_x + arc_direction[1] * chord_y
    normal_x = arc_direction[0] - projection * chord_x
    normal_y = arc_direction[1] - projection * chord_y
    normal_length = math.hypot(normal_x, normal_y)
    if normal_length < 1e-6:
        normal_x, normal_y = -chord_y, chord_x
    else:
        normal_x, normal_y = normal_x / normal_length, normal_y / normal_length
    if normal_y * arc_direction[1] < 0:  # never bulge back to the reference
        normal_x, normal_y = -normal_x, -normal_y

    # Length needed along the arc so that nodes do not touch
    steps = [node_radii[0] + node_gap]
    steps += [a + b + node_gap for a, b in zip(node_radii, node_radii[1:])]
    steps.append(node_radii[-1] + node_gap)
    path_length = sum(steps)

    # Widen the chord when both ends are too close (or identical)
    half_max_angle = MAX_ARC_ANGLE / 2
    chord = max(chord,
                path_length * math.sin(half_max_angle) / half_max_angle,
                2 * node_gap)

    # Opening angle given by the height, then enlarged to fit the path length
    angle = 4 * math.atan(2 * height / chord)
    if path_length > chord:
        low, high = 1e-6, MAX_ARC_ANGLE
        for _ in range(30):  # bisection on arc length / chord
            middle = (low + high) / 2
            if (middle / 2) / math.sin(middle / 2) < path_length / chord:
                low = middle
            else:
                high = middle
        angle = max(angle, high)
    angle = min(max(angle, 1e-3), MAX_ARC_ANGLE)

    circle_radius = chord / (2 * math.sin(angle / 2))
    cos_half_angle = math.cos(angle / 2)
    mid_x, mid_y = (start_x + end_x) / 2, (start_y + end_y) / 2

    points = []
    travelled = 0.0
    for step in steps[:-1]:
        travelled += step
        node_angle = angle * (travelled / path_length - 0.5)
        along_chord = circle_radius * math.sin(node_angle)
        away_from_chord = circle_radius * (math.cos(node_angle) - cos_half_angle)
        points.append((
            mid_x + chord_x * along_chord + normal_x * away_from_chord,
            mid_y + chord_y * along_chord + normal_y * away_from_chord,
        ))

    center = (mid_x - normal_x * circle_radius * cos_half_angle,
              mid_y - normal_y * circle_radius * cos_half_angle)
    return points, center

"""
    Choose a reference genome when none is given.

    The genome present on most of the highest flow nodes is selected. Ties
    are broken by the total number of nodes crossed by each genome. If a
    tie remains, the first genome encountered is kept.

    Parameters
    ----------
    nodes : dict
        Node id to Cytoscape node element.

    node_flow : dict
        Node id to flow.

    Returns
    -------
    str or None
        Name of the selected genome, or None if no genome is found.
"""
def _select_reference_genome(nodes, node_flow):

    if not node_flow:
        return None
    max_flow = max(node_flow.values())

    max_flow_count = Counter()  # genome -> number of highest flow nodes
    total_count = Counter()     # genome -> number of nodes
    for node_id, node in nodes.items():
        # A genome is counted once per node
        genomes = list(dict.fromkeys(node["data"].get("genomes") or []))
        total_count.update(genomes)
        if node_flow[node_id] == max_flow:
            max_flow_count.update(genomes)

    if not max_flow_count:
        return None
    return max(max_flow_count,
               key=lambda genome: (max_flow_count[genome], total_count[genome]))


"""
    Compute a layout aligned on a reference genome.

    Reference nodes are placed on a horizontal line. The other nodes are
    grouped into paths and drawn as arcs above or below it, the paths with
    the highest flow first. All paths of a connected component stay on the
    same side. Nodes with a flow below "main_flow", and their edges, receive
    the "minor-variant" class.

    Parameters
    ----------
    elements : list
        Cytoscape nodes and edges. They are not modified.

    ref_genome : str
        Name of the reference genome.

    genomic_scale : float
        Layout units per genomic unit on the reference line.

    min_gap : float
        Minimum free space between two reference nodes.

    branch_gap : float
        Controls the free space between non-reference nodes.

    flow_key, position_key, size_key : str
        Data attributes holding the flow, genomic position and node size.

    main_flow : float
        Flow from which a path is a main path.

    branch_height : float
        Base height of the arcs.

    max_tries : int
        Number of arc heights tried to avoid overlaps.

    ref_offset : float
        Width of the free corridor on each side of the reference.

    follow_genomes : bool
        Build each path by following the genomes shared with its seed. The
        flow then only breaks ties.

    Returns
    -------
    tuple
        (elements, layout_options): positioned copies of the elements and the
        Cytoscape layout ("preset", or "fcose" without any reference node).
    
    Algorithm
    -------
    
    1. Reference: its nodes are positioned along the x-axis, ordered by `genome_position, 
    with spacing proportional to genomic distance (subject to a minimum spacing). 
    If no reference is provided, the genome most frequently represented among the maximum-flow nodes is selected, 
    with ties broken by choosing the genome that spans the most nodes. 
    If none of the reference nodes have a position, the layout falls back to fcose.

    2. Connected components: union-find is applied to non-reference nodes. 
    These components are only used to ensure that each component stays on the same side.

    3. Seeds: unplaced nodes are sorted by decreasing flow, then by identifier (alphabetical order).
    They are processed in this order, skipping nodes that have already been placed.

    4. Path extension, first downstream and then upstream:
        - At each step, the neighboring node sharing the largest number of genomes with the current path
         is selected, not just with the seed. The set of shared genomes is progressively narrowed down to 
         those still present at each step. If this set becomes empty, it is reset using the genomes present in the new node.
        - Upstream exploration uses the genomes remaining after downstream extension.
        - In case of a tie, the node with the highest flow is selected.
        - The extension stops when it reaches an already placed node (an **anchor**, whether reference or non-reference), **or a dead end**.

    5. Placement, immediately after each path is extended (before moving on to the next seed):
        - When there are two anchors, the path is placed along a circular arc, 
            which may be flattened or nearly closed depending on the path length and the distance between the anchors.
        - With one anchor or no anchors, the path is placed as an open branch.
        - If there are too many overlaps (detected using `_SpatialGrid`), the arc is raised, 
        or the opposite side is tried for the first path in a component.

    6. Final adjustments:
        - Non-reference nodes are offset from the axis (`ref_offset`).
        - Non-reference nodes with a flow below `main_flow`, along with their edges, are assigned the `minor-variant` class.
        - Edges that bypass reference nodes (deletions) are assigned either the `reference-bypass-up` or `reference-bypass-down` class.
        - The resulting layout is a `preset` layout.
"""
def compute_reference_layout(
    elements,
    ref_genome,
    genomic_scale=0.02,
    min_gap=50,
    branch_gap=20,
    flow_key="flow",
    position_key="genome_position",
    size_key="displayed_node_size",
    main_flow=0.5,
    branch_height=80,
    max_tries=7,
    ref_offset=60,
    follow_genomes=True,
):

    elements = [{**e, "data": dict(e.get("data", {}))} for e in elements]

    nodes, edges = {}, []
    for element in elements:
        data = element["data"]
        if "source" in data and "target" in data:
            edges.append(element)
        else:
            nodes[data["id"]] = element

    node_radius, node_flow = {}, {}
    for node_id, node in nodes.items():
        data = node["data"]
        node_radius[node_id] = max(_to_float(data.get(size_key), 20), 1) / 2
        node_flow[node_id] = _to_float(data.get(flow_key), 0.0)

    # Genomes of each node
    node_genomes = {}
    for node_id, node in nodes.items():
        node_genomes[node_id] = set(node["data"].get("genomes") or []) if follow_genomes else set()

    #Select the reference genome is None is selected
    if ref_genome is None:
        ref_genome = _select_reference_genome(nodes, node_flow)
    # ------------------------------------------------------------------
    # 1. Reference nodes on a horizontal line, in genomic order
    # ------------------------------------------------------------------
    reference = []
    for node_id, node in nodes.items():
        data = node["data"]
        if ref_genome not in (data.get("genomes") or []):
            continue
        genome_position = _to_float(
            data.get(position_key, data.get("position")), None)
        if genome_position is not None:
            reference.append((genome_position, node_id))

    if not reference:
        return elements, {"name": "fcose", "quality": "default",
                          "fit": True, "animate": False}

    reference.sort(key=lambda item: item[0])

    positions = {}         # node id -> (x, y)
    reference_rank = {}    # reference node id -> index along the genome
    x, previous = 0.0, None
    for rank, (genome_position, node_id) in enumerate(reference):
        if previous is not None:
            previous_position, previous_id = previous
            x += max((genome_position - previous_position) * genomic_scale,
                     node_radius[previous_id] + node_radius[node_id] + min_gap)
        previous = (genome_position, node_id)
        positions[node_id] = (x, 0.0)
        reference_rank[node_id] = rank

    # ------------------------------------------------------------------
    # 2. Directed adjacency, and curved edges for deletions
    # ------------------------------------------------------------------
    successors = {node_id: [] for node_id in nodes}
    predecessors = {node_id: [] for node_id in nodes}
    bypass_count = 0

    for edge in edges:
        source, target = edge["data"]["source"], edge["data"]["target"]
        if source not in nodes or target not in nodes or source == target:
            continue
        successors[source].append(target)
        predecessors[target].append(source)

        # An edge skipping reference nodes is curved up and down in turn
        if (source in reference_rank and target in reference_rank
                and abs(reference_rank[source] - reference_rank[target]) > 1):
            direction = "up" if bypass_count % 2 == 0 else "down"
            edge["classes"] = (
                f"{edge.get('classes', '')} reference-bypass-{direction}".strip())
            bypass_count += 1

    # ------------------------------------------------------------------
    # 3. Connected components outside the reference (union-find)
    # ------------------------------------------------------------------
    component_parent = {n: n for n in nodes if n not in positions}

    def find_component(node_id):
        """
        Find the representative node of a component.

        Parameters
        ----------
        node_id : hashable
            Non-reference node id.

        Returns
        -------
        hashable
            Id representing the component.
        """
        while component_parent[node_id] != node_id:
            component_parent[node_id] = component_parent[component_parent[node_id]]
            node_id = component_parent[node_id]
        return node_id

    for source in component_parent:
        for target in successors[source]:
            if target in component_parent:
                component_parent[find_component(source)] = find_component(target)

    # ------------------------------------------------------------------
    # 4. Split into paths and place them, highest flow first
    # ------------------------------------------------------------------
    def extend_path(seed, forward, backward, visited, path_genomes):
        """
        Extend a path from a seed, following its genomes, then the flow.

        Parameters
        ----------
        seed : hashable
            Starting node id.

        forward : dict
            Adjacency in the walking direction.

        backward : dict
            Opposite adjacency, used to reach a placed node through an edge
            oriented the other way.

        visited : set
            Nodes of the current path, updated in place.

        path_genomes : set
            Genomes shared by the nodes along the path.

        Returns
        -------
        tuple
            (added nodes, anchor, path_genomes). The anchor is the placed node
            where the path ends, or None for an open path.
        """
        path, current = [], seed
        while True:
            candidates = [n for n in forward[current] if n not in visited]
            if not candidates:
                candidates = [n for n in backward[current]
                              if n in positions and n not in visited]
            if not candidates:
                # The path may come back to the anchor it started from
                closing = [n for n in forward[current] if n in positions]
                return path, (closing[0] if closing else None), path_genomes
            # Most shared genomes first, then highest flow
            best_next = max(candidates, key=lambda n: (
                #bin(path_genomes & node_genomes[n]).count("1"),
                len(path_genomes & node_genomes[n]),
                node_flow[n], n in positions))
            # Keep only the genomes still on the path. If none is left, the
            # path restarts from the genomes of the new node
            path_genomes = (path_genomes & node_genomes[best_next]
                            or node_genomes[best_next])
            if best_next in positions:
                return path, best_next, path_genomes
            path.append(best_next)
            visited.add(best_next)
            current = best_next

    sorted_radii = sorted(node_radius.values())
    large_diameter = 2 * sorted_radii[int(0.95 * (len(sorted_radii) - 1))]
    node_gap = max(branch_gap / 2, 6)
    grid = _SpatialGrid(cell_size=max(large_diameter + node_gap, 30))
    for node_id, (x, y) in positions.items():
        grid.add(x, y, node_radius[node_id])

    arc_center = {}        # node id -> center of the arc it belongs to
    node_side = {}         # node id -> +1 or -1, side of the reference
    component_side = {}    # component -> side shared by all its paths
    next_side = 1

    seeds = sorted((n for n in nodes if n not in positions),
                   key=lambda n: (-node_flow[n], str(n)))

    for seed in seeds:
        if seed in positions:
            continue

        # 4a. Build the path going through the seed
        visited = {seed}
        downstream, end_anchor, path_genomes = extend_path(seed, successors, predecessors, visited, node_genomes[seed])
        # Upstream is searched with the genomes that went downstream
        upstream, start_anchor, _ = extend_path(seed, predecessors, successors, visited, path_genomes)
        path = upstream[::-1] + [seed] + downstream
        path_radii = [node_radius[n] for n in path]
        anchors = [a for a in (start_anchor, end_anchor) if a is not None]
        alternative_anchors = [a for a in anchors if a in node_side]

        # 4b. Side: the one of the component, otherwise try both
        component = find_component(seed)
        if component in component_side:
            sides = [component_side[component]]
        else:
            next_side = -next_side
            sides = [next_side, -next_side]

        height = branch_height if node_flow[seed] >= main_flow else branch_height * 0.5
        height += max(path_radii)

        # 4c. Raise the arc until it overlaps few placed nodes
        best = None    # ((overlap ratio, attempt), side, points, center)
        for attempt in range(max_tries):
            for side in sides:
                bulge_direction = (0.0, float(side))
                if alternative_anchors:
                    # Bulge outward from the parent circle
                    parent = alternative_anchors[0]
                    (parent_x, parent_y) = positions[parent]
                    (center_x, center_y) = arc_center[parent]
                    out_x, out_y = parent_x - center_x, parent_y - center_y
                    out_length = math.hypot(out_x, out_y)
                    if out_length > 1e-6 and out_y * side >= 0:
                        bulge_direction = (out_x / out_length, out_y / out_length)

                if len(anchors) == 2:
                    points, center = _arc_positions(
                        positions[anchors[0]], positions[anchors[1]],
                        bulge_direction, path_radii, height, node_gap)
                else:
                    # Open path or isolated component: hanging branch
                    total_length = sum(2 * r + node_gap for r in path_radii)
                    width = min(total_length, 6 * branch_height)
                    if start_anchor is not None:
                        start = positions[start_anchor]
                        end = (start[0] + width, start[1] + side * height)
                    elif end_anchor is not None:
                        end = positions[end_anchor]
                        start = (end[0] - width, end[1] + side * height)
                    else:
                        middle_x = positions[reference[len(reference) // 2][1]][0]
                        start = (middle_x - width / 2, side * 2 * height)
                        end = (middle_x + width / 2, side * 2 * height)
                    points, center = _arc_positions(
                        start, end, bulge_direction, path_radii,
                        height / 3, node_gap)

                # Move the whole arc back if a part of it crosses the axis
                deficit = max(0.0, max(-side * y for _, y in points))
                if deficit:
                    points = [(x, y + side * deficit) for x, y in points]
                    center = (center[0], center[1] + side * deficit)

                stride = max(1, len(path) // MAX_TESTED_NODES)
                tested = range(0, len(path), stride)
                overlaps = sum(grid.collides(*points[i], path_radii[i])
                               for i in tested)
                score = (overlaps / len(tested), attempt)

                if best is None or score < best[0]:
                    best = (score, side, points, center)

            if best[0][0] <= MAX_OVERLAP_RATIO:
                break
            height += branch_height * 0.6 + max(path_radii)

        # 4d. Record the chosen positions
        _, side, points, center = best
        component_side[component] = side
        for node_id, point in zip(path, points):
            positions[node_id] = point
            arc_center[node_id] = center
            node_side[node_id] = side
            grid.add(*point, node_radius[node_id])

    # ------------------------------------------------------------------
    # 5. Write positions and style classes
    # ------------------------------------------------------------------
    # Free corridor around the reference: each side is shifted as a block
    corridor = ref_offset + max(node_radius[n] for n in reference_rank)
    minor_nodes = set()
    for node_id, node in nodes.items():
        x, y = positions[node_id]
        if node_id not in reference_rank:
            y += node_side[node_id] * (corridor + node_radius[node_id])
        node["position"] = {"x": round(x, 1), "y": round(y, 1)}
        if node_id not in reference_rank and node_flow[node_id] < main_flow:
            minor_nodes.add(node_id)
            node["classes"] = f"{node.get('classes', '')} minor-variant".strip()

    for edge in edges:
        data = edge["data"]
        if data["source"] in minor_nodes or data["target"] in minor_nodes:
            edge["classes"] = f"{edge.get('classes', '')} minor-variant".strip()

    return elements, {"name": "preset", "fit": True, "animate": False}
