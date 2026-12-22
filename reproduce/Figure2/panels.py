"""Reconstruct the numerical panels of Figure2 from local source tables."""

from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from plot import render, heat, pd, np, BLUE, RED

# Each item specifies a source, operation, variables and optional stratum.
PANELS = [
    ("2A_fractions", "scatter", "TD share_within_compartment_pct", "state"),
    ("2B_replication", "matrix", "", "paper_code"),
    ("2C_neighbors", "box", "state D_over_T_ratio", ""),
    (
        "2D_section",
        "cells",
        "x_fullres y_fullres TD_spot E10_neighbor_share D2_neighbor_share",
        "",
    ),
    ("2E_front", "pairs", "tumor_TD_interior tumor_TD_front", ""),
    ("2F_metastases", "pairs", "TD_primary TD_metastasis", "cohort"),
    ("2G_composition", "box", "comparison_group E10_pct_of_endothelial", ""),
    ("2G_composition", "box", "comparison_group D2_pct_of_fibroblasts", ""),
    ("2H_contrasts", "grid", "readout column_key signed_minus_log10P", ""),
]

if __name__ == "__main__":
    render("Figure2", PANELS, Path(sys.argv[1]))
