

from dash import (
    Input,
    Output,
    State,
    html,
    dcc,
    no_update,
    exceptions,
    ctx,
)
from dash import set_props
from dash.exceptions import PreventUpdate
from app import *
from config import *
from sqlite_mapping_requests import *
from database.services.mapping.mapping import find_regions
from database.services.neo4j_requests import *
from cache_manager import *
from concurrent.futures import ThreadPoolExecutor, wait, FIRST_COMPLETED


logger = logging.getLogger("panabyss_logger")


# ============================================================
# Mapping configuration
# ============================================================

MAX_TOTAL_SEQUENCE_LENGTH = 1000000

MAX_THREADS = 5


PROJECT_ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
MAPPING_INDEX_CONFIG = os.path.join(PROJECT_ROOT,"data", "indexes", "kmer.indexes.json")
INDEX_JSON_PATH = os.path.join(PROJECT_ROOT,"data","indexes","kmer.indexes.json")

# ============================================================
# FASTA parsing
# ============================================================

VALID_NUCLEOTIDES = set("ATCGUN")


def parse_mapping_sequences(text):

    if not text or not text.strip():

        raise ValueError(
            "Please provide at least one DNA sequence."
        )

    text = text.strip()

    sequences = []

    # --------------------------------------------------------
    # FASTA / Multi-FASTA
    # --------------------------------------------------------

    if text.startswith(">"):

        current_name = None
        current_sequence = []

        for line in text.splitlines():

            line = line.strip()

            if not line:
                continue

            if line.startswith(">"):

                # Save previous sequence
                if current_name is not None:

                    sequence = "".join(
                        current_sequence
                    ).upper()

                    if not sequence:

                        raise ValueError(
                            f"Sequence '{current_name}' is empty."
                        )

                    sequences.append({
                        "name": current_name,
                        "sequence": sequence
                    })

                current_name = line[1:].strip()

                current_sequence = []

                if not current_name:

                    current_name = None

                continue

            if current_name is None:

                raise ValueError(
                    "Invalid FASTA format: "
                    "sequence found before a FASTA header."
                )

            current_sequence.append(
                "".join(line.split())
            )

        # Save last sequence
        if current_name is not None:

            sequence = "".join(
                current_sequence
            ).upper()

            if not sequence:

                raise ValueError(
                    f"Sequence '{current_name}' is empty."
                )

            sequences.append({
                "name": current_name,
                "sequence": sequence
            })

    # --------------------------------------------------------
    # Simple DNA sequence
    # --------------------------------------------------------

    else:

        sequence = "".join(
            text.split()
        ).upper()

        sequences.append({
            "name": None,
            "sequence": sequence
        })

    if not sequences:

        raise ValueError(
            "No valid sequence found."
        )

    # --------------------------------------------------------
    # Validate nucleotide alphabet
    # --------------------------------------------------------

    total_length = 0

    for i, item in enumerate(sequences, start=1):

        sequence = item["sequence"]

        if not sequence:

            raise ValueError(
                f"Sequence {i} is empty."
            )

        invalid_chars = set(sequence) - VALID_NUCLEOTIDES

        if invalid_chars:

            raise ValueError(
                f"Invalid nucleotide characters in sequence "
                f"{item['name'] or i}: "
                f"{', '.join(sorted(invalid_chars))}"
            )

        total_length += len(sequence)

    # --------------------------------------------------------
    # Total sequence length
    # --------------------------------------------------------

    if total_length > MAX_TOTAL_SEQUENCE_LENGTH:

        raise ValueError(
            f"Total sequence length exceeds the maximum "
            f"allowed length of "
            f"{MAX_TOTAL_SEQUENCE_LENGTH:,} bp. "
            f"Current length: {total_length:,} bp."
        )

    # --------------------------------------------------------
    # Replace U by T
    # --------------------------------------------------------

    for item in sequences:

        item["sequence"] = item["sequence"].replace(
            "U",
            "T"
        )

    # --------------------------------------------------------
    # Internal identifiers and display names
    # --------------------------------------------------------

    for i, item in enumerate(sequences, start=1):

        item["id"] = f"sequence_{i}"

        if not item["name"]:

            item["name"] = str(i)

    return sequences, total_length


# ============================================================
# Default index configuration
# ============================================================

def get_default_mapping_index():

    if not os.path.isfile(INDEX_JSON_PATH):
        raise FileNotFoundError(
            f"Index configuration not found: {INDEX_JSON_PATH}"
        )

    with open(
        INDEX_JSON_PATH,
        "r",
        encoding="utf-8"
    ) as f:
        config = json.load(f)

    indexes = config.get("indexes", [])

    default_indexes = [
        index
        for index in indexes
        if index.get("default") is True
    ]

    if not default_indexes:
        raise ValueError("No default index found.")

    if len(default_indexes) > 1:
        raise ValueError("Multiple default indexes found.")

    index = default_indexes[0]

    k = int(index["kmer_size"])
    canonical = bool(index["canonical"])

    return k, canonical

# ============================================================
# Single sequence mapping
# ============================================================

def run_single_mapping(sequence, k, canonical):

    regions, selected_seeds, all_seeds = find_regions(
        sequence,
        k=k,
        canonical=canonical,
    )

    return regions


#############################
# CALLBACKS
#############################

# ============================================================
# Update reference genome dropdown
# ============================================================

@app.callback(
    Output("mapping-reference-genome", "options"),
    Output("mapping-reference-genome", "value"),

    Input("url", "pathname"),
    Input("shared_storage", "data"),

    State("mapping-reference-genome", "value"),

    prevent_initial_call=True,
)
def update_mapping_genome_list(
    pathname,
    data,
    current_ref_value
):

    if pathname != "/mapping":
        return [], None
    genomes = (
        data.get("genomes")
        if data
        else None
    )

    if not genomes:
        genomes = get_genomes()

    options = [
        {
            "label": genome,
            "value": genome
        }
        for genome in genomes
    ]

    if not genomes:
        return [], None

    if current_ref_value in genomes:
        selected_value = current_ref_value

    else:
        selected_value = genomes[0]

    return options, selected_value


# ============================================================
# Validate input and create mapping job
# ============================================================

@app.callback(
    Output("mapping-job-store", "data"),
    Output("mapping-results-store", "data",allow_duplicate=True),
    Output("mapping-status-message", "children"),
    Output("mapping-query-info", "children"),

    Input("btn-run-mapping", "n_clicks"),

    State("mapping-query-sequence", "value"),
    State("mapping-reference-genome", "value"),

    prevent_initial_call=True,
)
def create_mapping_job_callback(
    n_clicks,
    query_text,
    reference_genome
):

    if not n_clicks:
        raise PreventUpdate

    # --------------------------------------------------------
    # Check reference genome
    # --------------------------------------------------------

    if not reference_genome:

        return (
            no_update,
            no_update,
            html.Span(
                "Please select a reference genome.",
                style={"color": "red"}
            ),
            no_update
        )

    # --------------------------------------------------------
    # Parse and validate sequences
    # --------------------------------------------------------

    try:

        sequences, total_length = parse_mapping_sequences(
            query_text
        )

    except ValueError as e:

        logger.warning(
            f"Invalid mapping input: {e}"
        )

        return (
            no_update,
            no_update,
            html.Span(
                str(e),
                style={"color": "red"}
            ),
            no_update
        )

    except Exception as e:

        logger.exception(
            "Unexpected error while parsing mapping input"
        )

        return (
            no_update,
            no_update,
            html.Span(
                f"Unable to parse input: {e}",
                style={"color": "red"}
            ),
            no_update
        )

    # --------------------------------------------------------
    # Create SQLite job
    # --------------------------------------------------------

    try:

        job_id = create_mapping_job()

    except Exception as e:

        logger.exception(
            "Unable to create mapping job"
        )

        return (
            no_update,
            no_update,
            html.Span(
                f"Unable to start mapping: {e}",
                style={"color": "red"}
            ),
            no_update
        )

    # --------------------------------------------------------
    # Store job information
    # --------------------------------------------------------

    job_data = {

        "job_id": job_id,
        "reference_genome": reference_genome,
        "sequences": sequences,
        "total_length": total_length,

    }

    logger.debug(f"Mapping job {job_id} started with {len(sequences)} sequences ({total_length} bp total)")

    # --------------------------------------------------------
    # User information
    # --------------------------------------------------------

    info = (
        f"{len(sequences)} sequence(s) detected. "
        f"Total length: {total_length:,} bp."
    )

    status = html.Span(
        "Mapping started...",
        style={
            "color": "#2563eb",
            "fontWeight": "600"
        }
    )

    # --------------------------------------------------------
    # New mapping successfully started:
    # overwrite previous results
    # --------------------------------------------------------

    return (
        job_data,
        None,
        status,
        info
    )

# ============================================================
# Cancel mapping job
# ============================================================

@app.callback(

    Output("mapping-cancel-status","children"),

    Input("btn-cancel-mapping","n_clicks"),

    State("mapping-job-store","data"),
    prevent_initial_call=True,

)
def cancel_mapping_callback(
    n_clicks,
    job_data
):

    if not n_clicks:

        raise PreventUpdate

    if not job_data or not job_data.get("job_id"):

        return html.Span(
            "No active mapping job.",
            style={"color": "#64748b"}
        )

    job_id = job_data["job_id"]

    try:

        cancelled = request_mapping_cancellation(
            job_id
        )

        if cancelled:

            return html.Span(
                "Cancellation requested. "
                "Running tasks will finish, "
                "but no new tasks will be started.",
                style={
                    "color": "#dc2626",
                    "fontWeight": "600"
                }
            )

        status = get_mapping_job_status(job_id)

        if status == "OK":

            return html.Span(
                "Mapping already completed.",
                style={"color": "#64748b"}
            )

        if status == "CANCEL":

            return html.Span(
                "Cancellation already requested.",
                style={"color": "#dc2626"}
            )

        return html.Span(
            "Unable to cancel mapping.",
            style={"color": "#dc2626"}
        )

    except Exception as e:

        logger.exception(
            f"Unable to cancel mapping job {job_id}"
        )

        return html.Span(
            f"Cancellation error: {e}",
            style={"color": "red"}
        )


@app.callback(
    Output("mapping-status-message", "children",allow_duplicate=True),
    Input("mapping-results-store", "data"),
    Input("url", "pathname"),
    prevent_initial_call=True
)
def display_mapping_status(results_store, pathname):

    if pathname != "/mapping":
        raise PreventUpdate

    if not results_store:
        raise PreventUpdate

    message = results_store.get("status_message")

    if not message:
        raise PreventUpdate

    status = results_store.get("status", "success")

    if status == "error":
        return html.Span(
            message,
            style={"color": "red"}
        )

    return html.Span(
        message,
        style={"color": "green"}
    )

# ============================================================
# Parallel mapping execution
# ============================================================

@app.callback(
    Output("mapping-results-store", "data"),
    Input("mapping-job-store", "data"),
    State("mapping-reference-genome", "value",allow_optional=True),
    running=[
        (
                Output("spinner-container", "style"),
                {"display": "block", "marginTop": "20px"},
                {"display": "none", "marginTop": "20px"}
        )
    ],

    prevent_initial_call=True,
)
def execute_mapping_job(job_data, reference_genome):
    if not job_data:
        raise PreventUpdate


    if not job_data:
        raise PreventUpdate

    if not job_data:
        raise PreventUpdate

    job_id = job_data["job_id"]
    reference_genome = job_data["reference_genome"]
    sequences = job_data["sequences"]

    # --------------------------------------------------------
    # Check job status
    # --------------------------------------------------------

    if get_mapping_job_status(job_id) != "RUNNING":
        raise PreventUpdate

    logger.info(f"Executing mapping job {job_id}")

    # --------------------------------------------------------
    # Retrieve default index configuration
    # --------------------------------------------------------

    try:
        k, canonical = get_default_mapping_index()
        logger.info(
            f"Mapping index configuration: "
            f"k={k}, canonical={canonical}"
        )


    except Exception as e:
        logger.exception("Unable to retrieve mapping index")
        update_mapping_job_status(job_id,"ERROR")

        return (
            {
                "job_id": job_id,
                "reference_genome": reference_genome,
                "results": {},
                "sequence_names": {
                    item["id"]: item["name"]
                    for item in sequences
                },
                "total_sequences": len(sequences),
                "completed_sequences": 0,
                "status": "ERROR",
                "error": str(e),
                "status_message": f"Mapping failed."
            }
        )

    # --------------------------------------------------------
    # Results
    # --------------------------------------------------------

    mapping_results = {}

    sequence_names = {}

    for item in sequences:

        sequence_names[item["id"]] = item["name"]

    # --------------------------------------------------------
    # Parallel execution
    # --------------------------------------------------------

    next_sequence_index = 0

    futures = {}

    mapping_errors = []

    cancellation_requested = False

    def submit_next_sequence(executor):
        nonlocal next_sequence_index
        if next_sequence_index >= len(sequences):
            return False
        if is_mapping_cancellation_requested(job_id):
            return False

        item = sequences[next_sequence_index]

        future = executor.submit(
            run_single_mapping,
            item["sequence"],
            k,
            canonical
        )

        futures[future] = item["id"]
        logger.debug(f"Submitted mapping for {item['name']}")
        next_sequence_index += 1

        return True

    # --------------------------------------------------------
    # Thread pool
    # --------------------------------------------------------

    executor = ThreadPoolExecutor(max_workers=MAX_THREADS)
    try:

        # ----------------------------------------------------
        # Initial submission
        # ----------------------------------------------------

        for _ in range(min(MAX_THREADS, len(sequences))):
            if not submit_next_sequence(executor):
                break

        # ----------------------------------------------------
        # Process completed tasks
        # ----------------------------------------------------

        while futures:
            done, _ = wait(
                futures.keys(),
                return_when=FIRST_COMPLETED
            )
            for future in done:
                sequence_id = futures.pop(future)
                try:
                    regions = future.result()
                    # ----------------------------------------
                    # Convert regions into table rows
                    # ----------------------------------------
                    regions = future.result()
                    # ----------------------------------------
                    # Convert regions into table rows
                    # ----------------------------------------

                    rows = []

                    for region_id, region in enumerate(regions):
                        haplotype_info = region.get("haplotype_inference", {})
                        best_haplotypes = haplotype_info.get("best_haplotype", [])
                        genome_positions = region.get("genome_positions", {})
                        projection_genome = (
                            best_haplotypes[0]
                            if best_haplotypes
                            else None
                        )
                        positions = genome_positions.get(reference_genome, {})
                        start = positions.get("min")
                        stop = positions.get("max")

                        row = {
                            "region_id": region_id,
                            "chromosome": region.get("chromosome", ""),
                            "start": start,
                            "stop": stop,
                            "annotations": ", ".join(
                                dict.fromkeys(
                                    annotation
                                    for annotation in region.get("annotations", [])
                                    if annotation
                                )
                            ),
                            "size": (
                                stop - start
                                if start is not None and stop is not None
                                else region.get("total_size")
                            ),
                            # Conserver la taille initiale comme valeur de secours.
                            "total_size": region.get("total_size"),
                            "mean_start": region.get("position_min"),
                            "mean_stop": region.get("position_max"),
                            "query_coverage": region.get("query_kmer_coverage"),
                            "score": region.get("score"),
                            "best_haplotypes": ", ".join(best_haplotypes),
                            "genome": reference_genome,
                            "genome_positions": genome_positions,
                            "projection_genome": projection_genome,
                            "ordered_nodes": region.get("ordered_nodes", []),
                        }

                        rows.append(row)

                    mapping_results[sequence_id] = rows
                    mapping_results[sequence_id] = rows
                    logger.debug(
                        f"Mapping completed for {sequence_id}: "
                        f"{len(rows)} regions found"
                    )

                except Exception as e:
                    logger.exception(f"Mapping failed for {sequence_id}")
                    mapping_errors.append(f"{sequence_names[sequence_id]}: {str(e)}")
                    mapping_results[sequence_id] = []

            # ------------------------------------------------
            # Check cancellation
            # ------------------------------------------------

            if is_mapping_cancellation_requested(job_id):

                cancellation_requested = True
                logger.info(f"Cancellation detected for job {job_id}")

                # Cancel tasks that have not started
                for future in list(futures):
                    future.cancel()

                # Keep only tasks already running
                futures = {
                    future: sequence_id
                    for future, sequence_id in futures.items()
                    if not future.cancelled()
                }

                # No more sequences will be submitted
                continue

            # ------------------------------------------------
            # Submit next sequences
            # ------------------------------------------------

            while len(futures) < MAX_THREADS and next_sequence_index < len(sequences):
                if not submit_next_sequence(executor):
                    break

    finally:
        executor.shutdown(
            wait=True,
            cancel_futures=True
        )

    # --------------------------------------------------------
    # Final status
    # --------------------------------------------------------

    if is_mapping_cancellation_requested(job_id):
        cancellation_requested = True

    if cancellation_requested:

        final_status = "CANCEL"
        status_message = html.Span(
            "Mapping cancelled. Results from completed sequences are available.",
            style={
                "color": "#dc2626",
                "fontWeight": "600"
            }
        )

    elif mapping_errors:

        final_status = "ERROR"

        status_message = html.Div([
            html.P(
                "Mapping terminated with errors.",
                style={
                    "color": "#dc2626",
                    "fontWeight": "600"
                }
            ),
            html.Ul([
                html.Li(error)
                for error in mapping_errors
            ])
        ])

    else:

        final_status = "OK"

        total_regions = sum(
            len(rows)
            for rows in mapping_results.values()
        )

        if total_regions > 0:
            message = (
                f"Mapping terminated: "
                f"{total_regions} regions found."
            )
        else:
            message = "Mapping terminated: no region found."

        status_message = html.Span(
            message,
            style={
                "color": "#16a34a",
                "fontWeight": "600"
            }
        )

    update_mapping_job_status(
        job_id,
        final_status
    )

    # --------------------------------------------------------
    # Build sequence dropdown
    # --------------------------------------------------------

    options = []

    for item in sequences:

        sequence_id = item["id"]
        # Cancelled tasks that never started are not included
        if sequence_id not in mapping_results:
            continue

        options.append({
            "label": item["name"],
            "value": sequence_id
        })

    # --------------------------------------------------------
    # Select first available sequence
    # --------------------------------------------------------

    selected_value = (
        options[0]["value"]
        if options
        else None
    )

    # --------------------------------------------------------
    # Store results
    # --------------------------------------------------------

    results_store = {
        "job_id": job_id,
        "reference_genome": reference_genome,
        "results": mapping_results,
        "sequence_names": sequence_names,
        "total_sequences": len(sequences),
        "completed_sequences": len(mapping_results),
        "status_message": "Mapping completed successfully.",
        "status": final_status,
    }

    logger.info(f"Mapping job {job_id} finished with status {final_status}")
    return results_store



# ============================================================
# Update mapping results table
# ============================================================
@app.callback(
    Output("mapping-query-selection", "options"),
    Output("mapping-query-selection", "value"),
    Output("mapping-results-table", "selected_rows"),
    Output("mapping-results-info", "children"),

    Input("url", "pathname"),
    Input("mapping-results-store", "data"),

    State("mapping-query-selection", "value"),

    prevent_initial_call=False
)
def restore_mapping_interface(pathname, results_store, selected_sequence):

    if pathname != "/mapping":
        raise PreventUpdate

    if not results_store:
        return [], None, [], "Aucun résultat disponible."

    results = results_store.get("results") or {}
    sequence_names = results_store.get("sequence_names") or {}

    if not results:
        return [], None, [], "Aucun résultat disponible."

    options = [
        {
            "label": sequence_names.get(sequence_id, str(sequence_id)),
            "value": sequence_id
        }
        for sequence_id in results.keys()
    ]

    available_values = list(results.keys())

    if selected_sequence not in available_values:
        selected_sequence = available_values[0]

    table_data = results.get(selected_sequence, [])

    info = (
        f"Séquence : {selected_sequence} — "
        f"{len(table_data)} résultats"
    )

    return (
        options,
        selected_sequence,
        [],
        info
    )


# ============================================================
# Mapping row selection
# ============================================================

@app.callback(

    Output("mapping-selected-result","children",allow_duplicate=True),
    Output("url","pathname", allow_duplicate=True),
    Output("home-page-store","data", allow_duplicate=True),
    Output("tabs-navigation", "value", allow_duplicate=True),

    Input("mapping-results-table", "derived_virtual_selected_rows"),

    State("mapping-results-table", "derived_virtual_data"),
    State("shared_storage_nodes", "data"),
    State("home-page-store", "data"),
    State("global_parameters", "data"),
    State("mapping-results-store", "data"),
    State("mapping-query-selection", "value"),
    State("mapping-job-store", "data"),

    running=[

        (
            Output("mapping-spinner-container","style"),
            {
                "display": "block",
                "marginTop": "20px"
            },
            {
                "display": "none",
                "marginTop": "20px"
            }
        ),

    ],

    prevent_initial_call=True

)
def handle_mapping_row_selection(
    selected_rows,
    table_data,
    data,
    home_page_data,
    global_parameters,
    results_store,
    selected_sequence,
    job_data
):

    redirect = "/mapping"

    if home_page_data is None:

        home_page_data = {}

    if not selected_rows or not table_data:
        raise PreventUpdate

    # --------------------------------------------------------
    # Parameters
    # --------------------------------------------------------

    max_nodes_from_db = None

    if (
        global_parameters
        and "max_nodes_from_db" in global_parameters
    ):

        max_nodes_from_db = (
            global_parameters["max_nodes_from_db"]
        )

    # --------------------------------------------------------
    # Selected region
    # --------------------------------------------------------
    row = table_data[selected_rows[0]]

    logger.debug(f"Selected mapping region: {row}")

    region_id = row["region_id"]
    logger.debug(f"Mapping: selected region : {region_id}")
    full_rows = (
        results_store.get("results", {}).get(selected_sequence, [])
        if results_store
        else []
    )

    mapping_region = next(
        (
            region
            for region in full_rows
            if region.get("region_id") == region_id
        ),
        None
    )

    if mapping_region is None:
        logger.error(f"Unable to find mapping region with ID {region_id}")
        raise PreventUpdate


    # Check genomic coordinates
    start = row.get("start")
    stop = row.get("stop")

    if start is None or stop is None:
        return (
            html.Div(
                "No coordinates, try another reference genome.",
                style={
                    "color": "#dc2626",
                    "fontWeight": "600",
                    "marginTop": "10px"
                }
            ),
            no_update,
            no_update,
            no_update
        )

    # Convert coordinates
    start = int(start)
    stop = int(stop)

    chromosome = row["chromosome"]

    genome = row["genome"]

    logger.info(
        f"Selected mapping region: "
        f"genome={genome}, "
        f"chromosome={chromosome}, "
        f"start={start}, "
        f"stop={stop}"
    )

    try:

        # ----------------------------------------------------
        # Minimum node size
        # ----------------------------------------------------

        min_node_size = None

        if (
            home_page_data
            and (
                "slider_value" in home_page_data
                or "current_size" in home_page_data
            )
        ):

            if "current_size" in home_page_data:

                min_node_size = home_page_data.get(
                    "current_size",
                    1
                )

            else:

                min_node_size = home_page_data.get(
                    "slider_value",
                    1
                )

        # ----------------------------------------------------
        # Retrieve nodes from Neo4j
        # ----------------------------------------------------

        nodes, return_metadata = get_nodes_by_region(
            genome,
            str(chromosome),
            start,
            stop,
            min_node_size=min_node_size,
            max_nodes_number=max_nodes_from_db,
            use_anchor=False
        )

        # ----------------------------------------------------
        # Retrieve mapping configuration
        # ----------------------------------------------------
        k, canonical = get_default_mapping_index()

        # ----------------------------------------------------
        # Retrieve ordered mapping nodes
        # ----------------------------------------------------

        ordered_nodes = mapping_region.get("ordered_nodes", [])
        # --------------------------------------------------------
        # Calculate total query k-mers
        # --------------------------------------------------------

        query_sequence = next(
            (
                item["sequence"]
                for item in job_data["sequences"]
                if item["id"] == selected_sequence
            ),
            None
        )

        if query_sequence is None:
            raise ValueError(
                f"Unable to retrieve query sequence {selected_sequence}"
            )

        total_query_kmers = max(
            0,
            len(query_sequence) - k + 1
        )

        # ----------------------------------------------------
        # Enrich Neo4j nodes
        # ----------------------------------------------------
        nodes = enrich_nodes_with_mapping(
            nodes,
            ordered_nodes,
            k,
            total_query_kmers
        )
        logger.debug(
            f"Mapping enrichment: "
            f"{sum(1 for node in nodes.values() if node.get('seed'))} "
            f"seed nodes among {len(nodes)} retrieved nodes"
        )

        # ----------------------------------------------------
        # Update cache
        # ----------------------------------------------------

        if not data or not data.get("nodes_cache_id"):
            raise ValueError("Nodes cache identifier is missing.")

        nodes_cache_id = data["nodes_cache_id"]

        cached = get_session_cache(nodes_cache_id)

        if cached is None:
            raise ValueError("Nodes cache has expired or is unavailable.")

        cached["zoom"] = {}
        cached["min_node_size"] = min_node_size
        cached["nodes"] = nodes

        nodes_cache.set(
            nodes_cache_id,
            cached,
            expire=8 * 3600
        )


        # ----------------------------------------------------
        # Update home page state
        # ----------------------------------------------------
        home_page_data["selected_genome"] = genome
        home_page_data["selected_chromosome"] = chromosome
        home_page_data["start"] = start
        home_page_data["end"] = stop
        home_page_data["gene_name"] = ""
        home_page_data["gene_id"] = ""
        home_page_data["feature_value"] = ""
        home_page_data["feature_name"] = ""
        home_page_data["search_return_metadata"] = return_metadata

        # ----------------------------------------------------
        # Redirect
        # ----------------------------------------------------

        redirect = "/"
        return (
            html.Div([
                html.P(f"Found nodes into the region: {len(nodes)}")
            ]),
            redirect,
            home_page_data,
            redirect

        )

    except Exception as e:
        logger.exception("Unable to retrieve selected mapping region")

        return (
            html.Div(
                f"Error: {e}",
                style={"color": "red"}
            ),
            "/mapping",
            home_page_data,
            "/mapping"

        )


@app.callback(
    Output("mapping-projection-cache-store", "data"),
    Input("mapping-results-store", "data"),
    Input("mapping-reference-genome", "value", allow_optional=True),
    Input("mapping-query-selection", "value", allow_optional=True),
    Input("url", "pathname"),
    State("mapping-projection-cache-store", "data"),
    prevent_initial_call=True,
)
def update_mapping_table_coordinates(
    results_store,
    reference_genome,
    selected_sequence,
    pathname,
    projection_cache
):
    if pathname != "/mapping":
        raise PreventUpdate

    if not results_store or not reference_genome:
        raise PreventUpdate

    job_id = results_store.get("job_id")


    if (
        not projection_cache
        or projection_cache.get("job_id") != job_id
    ):

        projection_cache = {
            "job_id": job_id,
            "projections": {}
        }

    projections = projection_cache["projections"]


    if not reference_genome or not selected_sequence:

        return [], projection_cache

    sequence_results = (
        results_store
        .get("results", {})
        .get(selected_sequence, [])
    )

    if not sequence_results:

        return [], projection_cache


    sequence_cache = projections.setdefault(
        selected_sequence,
        {}
    )

    updated_data = []


    for row in sequence_results:

        region_id = row.get("region_id")

        region_key = str(region_id)

        region_cache = sequence_cache.setdefault(
            region_key,
            {}
        )

        genome_positions = row.get(
            "genome_positions",
            {}
        ) or {}


        native_positions = genome_positions.get(
            reference_genome,
            {}
        ) or {}

        start = native_positions.get("min")
        stop = native_positions.get("max")
        is_projected = False

        if start is None or stop is None:
            is_projected = True
            if reference_genome in region_cache:
                cached = region_cache[reference_genome]

                if cached is not None:
                    start = cached.get("min")
                    stop = cached.get("max")

                else:
                    start = None
                    stop = None

                logger.debug(
                    f"Region {region_id}: cached projection "
                    f"for {reference_genome}: {start}-{stop}"
                )

            else:
                projection_genome = row.get("projection_genome")

                projected_start = None
                projected_stop = None

                if projection_genome:

                    source_positions = genome_positions.get(projection_genome,{}) or {}
                    source_start = source_positions.get("min")
                    source_stop = source_positions.get("max")

                    if source_start is not None and source_stop is not None:

                        logger.debug( f"Projecting region {region_id}: {projection_genome} -> {reference_genome}")
                        try:
                            projected = genome_ref_projection(
                                genome_ref=reference_genome,
                                genome=projection_genome,
                                chromosome=str(row.get("chromosome")),
                                start=int(source_start),
                                stop=int(source_stop)
                            )
                            if projected is not None:
                                projected_start, projected_stop = projected

                        except Exception:
                            logger.exception(f"Projection failed for region {region_id} on {reference_genome}")

                region_cache[reference_genome] = {
                    "min": projected_start,
                    "max": projected_stop
                }

                start = projected_start
                stop = projected_stop

        updated_row = {
            key: value
            for key, value in row.items()
            if key not in (
                "genome_positions",
                "ordered_nodes",
                "projection_genome",
                "total_size"
            )
        }

        updated_row.update({
            "region_id": region_id,
            "start": start,
            "stop": stop,
            "size": (
                stop - start
                if start is not None and stop is not None
                else row.get("total_size")
            ),
            "genome": reference_genome,
            "is_projected": (
                "projected"
                if is_projected
                else "native"
            )
        })
        updated_data.append(updated_row)

    set_props(
        "mapping-results-table",
        {"data": updated_data}
    )

    return projection_cache

"""
Add mapping information to Neo4j nodes.

Matching nodes receive:
    seed = True
    coverage = mapped_kmers / total_possible_kmers
"""
def enrich_nodes_with_mapping(nodes, ordered_nodes, k, total_query_kmers):
    mapping_by_name = {
        item["name"]: item
        for item in ordered_nodes
    }

    for node_name, node_value in nodes.items():

        # Initialisation pour tous les nœuds
        node_value["seed"] = False
        node_value["node_coverage"] = 0.0
        node_value["query_coverage"] = 0.0
        node_value["seed_kmers"] = 0
        node_value["mapping_k"] = k

        mapping_info = mapping_by_name.get(node_name)

        if mapping_info is None:
            continue

        mapped_kmers = mapping_info.get("mapped_kmers", 0)
        node_size = node_value.get("size")

        if node_size is None:
            logger.warning(
                f"Node {node_name} has no size, node coverage set to 0"
            )
            continue

        if total_query_kmers is None or total_query_kmers == 0:
            logger.warning(
                f"Query empty, query coverage set to 0"
            )
            continue

        total_possible_kmers = max(0, int(node_size) - k + 1)

        coverage = (
            mapped_kmers / total_possible_kmers
            if total_possible_kmers > 0
            else 0.0
        )
        query_coverage = (
            mapped_kmers / total_query_kmers
            if total_query_kmers > 0
            else 0.0
        )
        node_value["seed"] = True
        node_value["seed_kmers"] = mapped_kmers
        node_value["node_coverage"] = min(coverage, 1.0)
        node_value["query_coverage"] = min(query_coverage, 1.0)

    return nodes