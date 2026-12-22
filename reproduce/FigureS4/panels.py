"""Reconstruct the numerical panels of FigureS4 from local source tables."""

from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from plot import render, heat, pd, np, BLUE, RED

# Each item specifies a source, operation, variables and optional stratum.
PANELS = [
    ("S4A_programs", "scatter", "rho_T rho_D", ""),
    ("S4B_states", "points", "rho_TD", ""),
    (
        "S4C_section_one",
        "cells",
        "x_fullres y_fullres TD E10_neighbor_share D2_neighbor_share",
        "",
    ),
    (
        "S4C_section_two",
        "cells",
        "x_fullres y_fullres TD E10_neighbor_share D2_neighbor_share",
        "",
    ),
    ("S4D_gradient", "line", "bin_center_mm mean_TD", ""),
    ("S4E_single_cell", "box", "comparison_group TD", ""),
]

if __name__ == "__main__":
    render("FigureS4", PANELS, Path(sys.argv[1]))
