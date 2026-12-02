"""
Created on 02/12/2026

@author: fgraziani

This file implements specific layouts used for cytoscape representation.
"""
import math
"""
Determine a deterministic breadth-first traversal order for the
nodes of a connected graph component.

The function first identifies the endpoints of the component,
defined as nodes having at most one neighbor within the component.
If one or more endpoints are found, the traversal starts from the
lexicographically smallest endpoint. Otherwise, it starts from the
lexicographically smallest node in the component.

A breadth-first search (BFS) is then performed from the selected
starting node. At each step, the neighbors belonging to the
component are sorted lexicographically before being added to the
traversal queue. This ensures a deterministic traversal order for
a given graph structure and set of node identifiers.

Any nodes not reached during the BFS are appended in
lexicographical order as a fallback for disconnected substructures
or unusual graph topologies.

Parameters
----------
component : iterable
    Node identifiers belonging to the graph component to be
    traversed.

adjacency : dict
    Dictionary mapping each node identifier to the set of its
    neighboring node identifiers.

Returns
-------
list
    Node identifiers ordered according to the breadth-first
    traversal, starting from a component endpoint when available.
    Neighbors at each traversal level are processed in
    lexicographical order.
"""
def get_component_node_order(component, adjacency):
    component_set = set(component)

    # Find endpoints of the component, i.e. node with maximum one neighbor
    endpoints = [
        node_id
        for node_id in component
        if len(adjacency[node_id] & component_set) <= 1
    ]

    # Start from an endpoint when possible
    if endpoints:
        start = min(endpoints, key=str)
    else:
        start = min(component, key=str)

    ordered_nodes = []
    visited = {start}
    queue = [start]

    while queue:
        current = queue.pop(0)
        ordered_nodes.append(current)

        neighbors = sorted(adjacency[current] & component_set,key=str)

        for neighbor in neighbors:
            if neighbor not in visited:
                visited.add(neighbor)
                queue.append(neighbor)

    # Include any remaining nodes in case the component
    # contains disconnected substructures or unusual topology.
    for node_id in sorted(component, key=str):
        if node_id not in visited:
            ordered_nodes.append(node_id)

    #Returned inversed list
    return ordered_nodes[::-1]

"""
Compute a reference-based graph layout using genomic positions to
organize reference nodes and position alternative graph components.

Nodes belonging to the selected reference genome and having valid
genomic positions are first identified and sorted by genomic
coordinate. These nodes are then arranged along a horizontal line.

Edges connecting non-consecutive reference nodes in genomic order
are identified as bypass edges. Alternating CSS classes are assigned
to these edges to distinguish their curve direction and reduce
visual overlap.

An adjacency structure is built from the graph edges and used to
identify connected components among the alternative nodes, defined
as nodes not belonging to the reference genome or lacking valid
reference positions.

Each alternative component is positioned independently according
to its connections to reference nodes:
    - Components connected to multiple reference nodes are arranged
      along a semicircular arc spanning their reference anchors.
    - Components connected to zero or one reference node are
      arranged in a circular layout around the center of the
      reference line.
    - Components are alternately positioned above and below the
      reference line.
    - Node ordering within each component is determined by
      get_component_node_order(), using a breadth-first traversal
      starting from an endpoint when available.

Node dimensions are taken into account when estimating the spacing
and radius required for alternative components.

Relative placement constraints are added to preserve the vertical
separation between alternative nodes and their nearest reference
anchors. Reference nodes are fixed at their initial genomic
positions through fixed-node constraints.

If no valid reference nodes are found, the function returns the
original graph elements with a default fCoSE layout configuration.

Parameters
----------
elements : list of dict
    Cytoscape graph elements, including node and edge dictionaries.
    Nodes must provide an identifier, genome information and,
    when available, a genomic position through their data attributes.
    Edges must provide source and target node identifiers.

ref_genome : str
    Identifier of the reference genome used to determine the
    reference nodes and their genomic ordering.

genomic_scale : float, default=0.02
    Scaling factor applied to genomic distances when calculating
    the horizontal spacing between consecutive reference nodes.

min_gap : float, default=50
    Minimum visual gap maintained between consecutive reference
    nodes, in addition to the space required by their dimensions.

branch_gap : float, default=120
    Minimum vertical separation between alternative components
    and the reference line. Also used as the minimum radius for
    their circular or semicircular arrangement.

Returns
-------
tuple
    A tuple containing:
    - elements : list of dict
        Updated Cytoscape graph elements with calculated node
        positions and CSS classes assigned to reference bypass edges.
    - layout_options : dict
        fCoSE layout configuration containing the fixed reference
        node constraints and relative placement constraints for
        alternative nodes.
        If no valid reference nodes are found, returns the default
        fCoSE configuration without reference-based constraints.
"""
def compute_reference_layout(
    elements,
    ref_genome,
    genomic_scale=0.02,
    min_gap=50,
    branch_gap=120
):

    # ---------------------------------------------------------
    # 1. Separate nodes and edges
    # ---------------------------------------------------------

    elements = [{**element,"data": element.get("data", {}).copy()} for element in elements]

    nodes = []
    edges = []

    for element in elements:
        data = element.get("data", {})

        if "source" in data and "target" in data:
            edges.append(element)
        else:
            nodes.append(element)

    node_by_id = {node["data"]["id"]: node for node in nodes}

    node_ids = set(node_by_id.keys())

    # ---------------------------------------------------------
    # 2. Identify reference genome nodes
    # ---------------------------------------------------------

    reference_nodes = []

    for node in nodes:
        data = node["data"]

        genomes = data.get("genomes", [])
        position = data.get("position")

        if ref_genome not in genomes or position is None:
            continue

        try:
            position = float(position)
        except (TypeError, ValueError):
            continue

        reference_nodes.append((position, node))

    # Default fCoSE configuration if no valid reference nodes
    # are found.

    layout_options = {
        "name": "fcose",
        "quality": "proof",
        "randomize": False,
        "fit": True,
        # More iterations for complex alternative regions
        "numIter": 100000,
        'maxSimulationTime': 5000,
    }

    if not reference_nodes:
        return elements, layout_options

    # Sort reference nodes by genomic coordinate
    reference_nodes.sort(key=lambda item: item[0])

    reference_ids = set()
    reference_positions = {}

    # ---------------------------------------------------------
    # 3. Arrange reference nodes along a horizontal line
    # ---------------------------------------------------------

    previous_genomic_position = None
    previous_x = 0
    previous_width = 0

    for genomic_position, node in reference_nodes:

        node_id = node["data"]["id"]
        reference_ids.add(node_id)

        try:
            node_width = float(node["data"].get("displayed_node_size", 20))
        except (TypeError, ValueError):
            node_width = 20

        if previous_genomic_position is None:
            x = 0

        else:
            genomic_distance = (genomic_position - previous_genomic_position) * genomic_scale
            visual_distance = (previous_width + node_width) / 2 + min_gap
            x = previous_x + max(genomic_distance,visual_distance)

        node["position"] = {"x": x,"y": 0}

        reference_positions[node_id] = x

        previous_genomic_position = genomic_position
        previous_x = x
        previous_width = node_width

    # ---------------------------------------------------------
    # 3b. Store the genomic order of reference nodes
    # ---------------------------------------------------------

    reference_order = {node["data"]["id"]: index for index, (_, node) in enumerate(reference_nodes)}

    # ---------------------------------------------------------
    # 4. Build the graph adjacency structure
    # ---------------------------------------------------------

    adjacency = {node_id: set() for node_id in node_ids}

    for edge in edges:
        data = edge["data"]

        source = data.get("source")
        target = data.get("target")

        if source not in node_ids or target not in node_ids:
            continue

        adjacency[source].add(target)
        adjacency[target].add(source)

    # ---------------------------------------------------------
    # 4b. Detect edges bypassing reference nodes
    # ---------------------------------------------------------

    bypass_index = 0

    for edge in edges:

        data = edge.get("data", {})
        source = data.get("source")
        target = data.get("target")

        if source not in reference_ids or target not in reference_ids:
            continue

        source_index = reference_order[source]
        target_index = reference_order[target]

        # An edge is a bypass if it connects non-consecutive
        # reference nodes in genomic order.
        if abs(source_index - target_index) > 1:

            # Alternate the curve direction to avoid overlapping arcs
            curve_side = ("reference-bypass-up" if bypass_index % 2 == 0 else "reference-bypass-down")
            existing_classes = edge.get("classes", "")
            edge["classes"] = " ".join(filter(None, [existing_classes, curve_side]))

            bypass_index += 1

    # ---------------------------------------------------------
    # 5. Identify alternative connected components
    # ---------------------------------------------------------

    alternative_ids = node_ids - reference_ids

    visited = set()
    components = []

    for start_id in alternative_ids:
        if start_id in visited:
            continue

        component = []
        queue = [start_id]
        visited.add(start_id)

        while queue:
            current_id = queue.pop(0)
            component.append(current_id)

            for neighbor in adjacency[current_id]:
                if neighbor in alternative_ids and neighbor not in visited:
                    visited.add(neighbor)
                    queue.append(neighbor)

        components.append(component)

    # ---------------------------------------------------------
    # 6. Position alternative components
    # ---------------------------------------------------------

    initial_positions = {}

    for index, component in enumerate(components):

        component_set = set(component)

        # Find reference nodes connected to this component
        anchors = set()

        for node_id in component:
            for neighbor in adjacency[node_id]:

                if neighbor in reference_ids:
                    anchors.add(neighbor)

        # Alternate components above and below the reference line
        # Negative y: above the reference line
        # Positive y: below the reference line
        side = -1 if index % 2 == 0 else 1

        # Calculate the horizontal position of the component
        if anchors:
            anchor_x_positions = [reference_positions[anchor] for anchor in anchors]

            anchor_x_positions.sort()

            if len(anchor_x_positions) >= 2:
                min_x = anchor_x_positions[0]
                max_x = anchor_x_positions[-1]
                center_x = (min_x + max_x) / 2

            else:
                center_x = anchor_x_positions[0]

        else:
            # Components without direct reference anchors are
            # positioned around the center of the reference line.
            reference_x = list(reference_positions.values())
            center_x = (min(reference_x) + max(reference_x)) / 2

        # -----------------------------------------------------
        # Assign initial positions using a circular layout
        # -----------------------------------------------------

        # Order nodes according to graph connectivity
        sorted_component = get_component_node_order(component,adjacency)

        count = len(sorted_component)

        # Estimate the required spacing from node dimensions
        node_widths = []

        for node_id in sorted_component:
            try:
                width = float(node_by_id[node_id]["data"].get("displayed_node_size", 20))
            except (TypeError, ValueError):
                width = 20

            node_widths.append(width)

        max_node_width = max(node_widths, default=20)

        # Minimum distance between consecutive nodes
        spacing = max(60, max_node_width + 40)

        # Radius large enough to prevent nodes from clustering
        radius = max(branch_gap,count * spacing / 3.14)

        # -----------------------------------------------------
        # Case 1: Component connected to multiple reference nodes
        # -----------------------------------------------------

        if len(anchors) >= 2:

            min_x = min(anchor_x_positions)
            max_x = max(anchor_x_positions)

            center_x = (min_x + max_x) / 2

            # Use a semicircular arc between the anchor positions
            for node_index, node_id in enumerate(sorted_component):

                if count == 1:
                    angle = 3.14159 / 2
                else:
                    angle = 3.14159 * node_index / (count - 1)
                x = center_x + radius * (0.5 * 2 * math.cos(angle))
                y = side * (branch_gap + radius * math.sin(angle))
                initial_positions[node_id] = {"x": x,"y": y}

        # -----------------------------------------------------
        # Case 2: Component connected to zero or one anchor
        # -----------------------------------------------------

        else:

            # Position the component as a full circle
            center_y = side * (branch_gap + radius)

            for node_index, node_id in enumerate(sorted_component):
                angle = 2 * 3.14159 * node_index / max(count, 1)

                x = center_x + radius * math.cos(angle)
                y = center_y + side * radius * math.sin(angle)

                initial_positions[node_id] = {"x": x,"y": y}

        # -----------------------------------------------------
        # Apply the calculated positions
        # -----------------------------------------------------

        for node_id, position in initial_positions.items():

            if node_id in component_set:
                node_by_id[node_id]["position"] = position.copy()

        # -----------------------------------------------------
        # 7. Add relative placement constraints
        # -----------------------------------------------------

        # Use connected reference anchors when available.
        # Otherwise, use all reference nodes as possible anchors.
        anchor_candidates = anchors if anchors else reference_ids

        for node_id in component:

            node_x = initial_positions[node_id]["x"]
            node_y = initial_positions[node_id]["y"]

            # Find the closest reference anchor
            nearest_anchor = min(anchor_candidates,key=lambda anchor: abs(reference_positions[anchor] - node_x))

            # Preserve the initial vertical separation from the reference line
            min_vertical_gap = max(branch_gap,abs(node_y))

            if side == -1:
                # Place the alternative node above its anchor
                layout_options.setdefault(
                    "relativePlacementConstraint", []
                ).append({
                    "top": node_id,
                    "bottom": nearest_anchor,
                    "gap": min_vertical_gap
                })

            else:
                # Place the alternative node below its anchor
                layout_options.setdefault(
                    "relativePlacementConstraint", []
                ).append({
                    "bottom": node_id,
                    "top": nearest_anchor,
                    "gap": min_vertical_gap
                })

    # ---------------------------------------------------------
    # 8. Fix reference nodes in their initial positions
    # ---------------------------------------------------------

    layout_options["fixedNodeConstraint"] = [
        {
            "nodeId": node_id,
            "position": {
                "x": reference_positions[node_id],
                "y": 0
            }
        }
        for node_id in reference_ids
    ]

    return elements, layout_options