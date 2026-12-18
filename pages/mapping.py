from dash import html, dcc, dash_table
from dash.dash_table.Format import Format, Scheme
import dash_bootstrap_components as dbc


# ============================================================
# Styles
# ============================================================

PARAM_STYLE = {
    "display": "flex",
    "flexDirection": "column",
    "gap": "6px",
    "minWidth": "180px",
    "padding": "10px",
    "border": "1px solid #e5e5e5",
    "borderRadius": "8px",
    "backgroundColor": "white",
    "boxShadow": "0 1px 3px rgba(0,0,0,0.05)",
}


TABLE_COLUMNS = [
    {"name": "Chromosome", "id": "chromosome"},
    {"name": "Start", "id": "start", "type": "numeric"},
    {"name": "Stop", "id": "stop", "type": "numeric"},
    {"name": "Annotations", "id": "annotations"},
    {"name": "Size", "id": "size", "type": "numeric"},
    {"name": "Mean start", "id": "mean_start", "type": "numeric"},
    {"name": "Mean stop", "id": "mean_stop", "type": "numeric"},
    {"name": "Query coverage (%)","id": "query_coverage","type": "numeric","format": Format(precision=2, scheme=Scheme.fixed)},
    {"name": "Score","id": "score","type": "numeric","format": Format(precision=3, scheme=Scheme.fixed)},
    {"name": "Best haplotypes", "id": "best_haplotypes"},
    {"name": "is_projected", "id": "is_projected", "type": "text"},
]


# ============================================================
# Layout
# ============================================================

def layout():

    return html.Div([

        html.H2("Sequence Mapping"),

        # ====================================================
        # Help
        # ====================================================

        html.Details([

            html.Summary("ℹ️ Click here to display help"),

            html.Ul([

                html.Li(
                    "Paste a multi-FASTA file in the query field. "
                    "Each sequence must start with a FASTA header "
                    "beginning with '>'."
                ),

                html.Li(
                    "Each FASTA header identifies a sequence and will "
                    "be available in the sequence selection dropdown."
                ),

                html.Li(
                    "Select the reference genome against which the "
                    "sequences will be mapped."
                ),

                html.Li(
                    "Click on 'Run mapping' to start the search."
                ),

                html.Li(
                    "Select a sequence from the dropdown to display "
                    "its associated mapping results."
                ),

                html.Li(
                    "The results table displays the genomic regions "
                    "matching the selected query sequence, including "
                    "the best associated haplotypes."
                ),

                html.Li(
                    "Click on a row to select a mapping result."
                ),

                html.Li(
                    "Click on a column header to sort the results."
                ),

            ])

        ], style={"marginBottom": "20px"}),

        # ====================================================
        # Query sequences (Multi-FASTA)
        # ====================================================

        html.H3("Query sequences"),

        html.Div([

            html.Label(
                "Multi-FASTA sequences:",
                title="Paste the multi-FASTA sequences you want to map."
            ),

            dcc.Textarea(
                id="mapping-query-sequence",
                placeholder=(
                    "Paste your multi-FASTA sequences here...\n\n"
                    ">sequence_1\n"
                    "ATGCGTACGTAGCTAGCTAGCTAG\n"
                    ">sequence_2\n"
                    "ATGCGTACGTAGCTAGCTAGCTAG\n"
                    ">sequence_3\n"
                    "ATGCGTACGTAGCTAGCTAGCTAG"
                ),
                value="",
                maxLength=5000000,
                style={
                    "width": "100%",
                    "height": "200px",
                    "resize": "vertical",
                    "fontFamily": "monospace",
                    "fontSize": "13px",
                    "padding": "10px",
                    "border": "1px solid #ddd",
                    "borderRadius": "6px",
                    "boxSizing": "border-box",
                }
            ),

            html.Div(
                id="mapping-query-info",
                children="",
                style={
                    "fontSize": "12px",
                    "color": "#64748b",
                    "marginTop": "5px",
                }
            ),

        ], style={
            "padding": "14px",
            "border": "1px solid #ddd",
            "borderRadius": "10px",
            "backgroundColor": "#fafafa",
            "marginBottom": "20px",
        }),

        # ====================================================
        # Reference genome
        # ====================================================

        html.H3("Reference genome"),

        html.Div([

            html.Div([

                html.Label(
                    "Select reference genome:",
                    title="Choose the reference genome used for mapping."
                ),

                dcc.Dropdown(
                    id="mapping-reference-genome",
                    options=[],
                    value=None,
                    placeholder="Select a reference genome...",
                    clearable=False,
                    style={
                        "width": "300px",
                        "minWidth": "200px",
                    }
                ),

            ], style=PARAM_STYLE),

            html.Div([

                html.Label("Action"),

                html.Button(
                    "Run",
                    id="btn-run-mapping",
                    n_clicks=0,
                    style={
                        "padding": "8px 20px",
                        "fontSize": "14px",
                        "height": "40px",
                        "cursor": "pointer",
                    }
                ),

                html.Button(
                    "Cancel",
                    id="btn-cancel-mapping",
                    n_clicks=0,
                    style={
                        "padding": "8px 20px",
                        "fontSize": "14px",
                        "height": "40px",
                        "cursor": "pointer",
                        "backgroundColor": "#fee2e2",
                        "border": "1px solid #fca5a5",
                        "borderRadius": "5px",
                        "color": "#991b1b",
                    }
                ),

            ], style={
                **PARAM_STYLE,
                "justifyContent": "flex-end",
            }),

        ], style={
            "display": "flex",
            "flexWrap": "wrap",
            "alignItems": "flex-end",
            "gap": "14px",
            "padding": "14px",
            "border": "1px solid #ddd",
            "borderRadius": "10px",
            "backgroundColor": "#fafafa",
            "marginBottom": "20px",
        }),

        # ====================================================
        # Mapping status / Spinner
        # ====================================================

        html.Div(
            html.Div(className="custom-spinner"),
            id="spinner-container",
            style={"display": "none", "marginTop": "20px"}
        ),

        html.Div(
            id="mapping-status-message",
            children="",
            style={"marginTop": "10px"}
        ),

        html.Div(
            id="mapping-cancel-status",
            style={
                "fontSize": "13px",
                "marginBottom": "10px",
            }
        ),
        dcc.Loading(
            id="mapping-loading",
            type="circle",
            color="#9d4edd",
            children=html.Div(
                id="mapping-spinner-content",
                style={"minHeight": "0px"}
            )
        ),

        html.Div(
            html.Div(className="custom-spinner"),
            id="mapping-spinner-container",
            style={
                "display": "none",
                "marginTop": "20px",
                "textAlign": "center",
            }
        ),
        # ====================================================
        # Sequence selection
        # ====================================================

        html.H3(
            "Select query sequence",
            style={"marginTop": "25px"}
        ),

        html.Div([

            html.Label(
                "Select a sequence:",
                title=(
                    "Choose the FASTA sequence for which you want "
                    "to display the mapping results."
                )
            ),

            dcc.Dropdown(
                id="mapping-query-selection",
                options=[],
                value=None,
                placeholder="Select a query sequence...",
                clearable=False,
                searchable=True,
                style={
                    "width": "100%",
                    "maxWidth": "600px",
                }
            ),

        ], style={
            "padding": "14px",
            "border": "1px solid #ddd",
            "borderRadius": "10px",
            "backgroundColor": "#fafafa",
            "marginBottom": "20px",
        }),

        # ====================================================
        # Results
        # ====================================================

        html.H3(
            "Mapping results",
            style={"marginTop": "25px"}
        ),

        html.Div(
            id="mapping-results-info",
            style={
                "fontSize": "13px",
                "color": "#64748b",
                "marginBottom": "10px",
            }
        ),

        dash_table.DataTable(

            id="mapping-results-table",

            columns=[
                col for col in TABLE_COLUMNS
                if col["id"] != "is_projected"
            ],
            data=[],

            # Native sorting and filtering
            sort_action="native",
            filter_action="native",

            # Single row selection
            row_selectable="single",
            selected_rows=[],

            # General table configuration
            page_action="native",
            page_size=20,

            cell_selectable=True,

            # Header style
            style_header={
                "whiteSpace": "normal",
                "fontFamily": "Arial, Helvetica, sans-serif",
                "fontWeight": "600",
                "fontSize": "11px",
                "backgroundColor": "#f8fafc",
                "color": "#334155",
                "borderBottom": "1px solid #cbd5e1",
                "borderRight": "1px solid #e2e8f0",
                "borderLeft": "1px solid #e2e8f0",
                "padding": "8px",
                "textAlign": "center",
            },
            # Cell style
            style_cell={
                "fontFamily": "Arial, Helvetica, sans-serif",
                "userSelect": "text",
                "textAlign": "center",
                "height": "auto",
                "lineHeight": "18px",
                "textOverflow": "ellipsis",
                "minWidth": "80px",
                "maxWidth": "250px",
                "fontSize": "13px",
                "whiteSpace": "normal",
                "overflow": "hidden",
                "padding": "7px",
            },

            # Specific column styles
            style_cell_conditional=[

                {
                    "if": {"column_id": "chromosome"},
                    "minWidth": "110px",
                    "maxWidth": "130px",
                },

                {
                    "if": {"column_id": "annotations"},
                    "minWidth": "200px",
                    "maxWidth": "300px",
                    "textAlign": "left",
                },

                {
                    "if": {"column_id": "best_haplotypes"},
                    "minWidth": "150px",
                    "maxWidth": "250px",
                },

            ],

            # Table container
            style_table={
                "overflowX": "auto",
                "width": "100%",
                "maxWidth": "100%",
                "border": "1px solid #e2e8f0",
                "borderRadius": "6px",
            },

            style_data_conditional=[

                # Selected row
                {
                    "if": {"state": "selected"},
                    "backgroundColor": "#ede9fe",
                    "border": "1px solid #c4b5fd",
                },

                # Projected start coordinates
                {
                    "if": {
                        "filter_query": '{is_projected} = "projected"',
                        "column_id": "start"
                    },
                    "fontStyle": "italic",
                    "color": "#64748b"
                },
                {
                    "if": {
                        "filter_query": '{is_projected} = "projected"',
                        "column_id": "stop"
                    },
                    "fontStyle": "italic",
                    "color": "#64748b"
                },

            ],

        ),
        html.Div(
            [
                html.Span(
                    "Italic values: ",
                    style={"fontStyle": "italic", "fontWeight": "600"}
                ),
                html.Span(
                    "Projected coordinates, inferred from mappings to other "
                    "genomes when no direct mapping was found on the reference genome."
                ),
            ],
            style={
                "fontSize": "12px",
                "color": "#64748b",
                "marginTop": "8px",
                "marginBottom": "10px",
            }
        ),

        # ====================================================
        # Selected mapping result
        # ====================================================

        html.Div(
            id="mapping-selected-result",
            style={
                "marginTop": "15px",
            }
        ),

    ], style={"padding": "20px"})
