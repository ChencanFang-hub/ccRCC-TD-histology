"""Reconstruct the numerical panels of FigureS5 from local source tables."""

from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from plot import render, heat, pd, np, BLUE, RED

# Each item specifies a source, operation, variables and optional stratum.
PANELS = [
    ("S5A_fractions", "points", "rho", "major"),
    ("S5B_residuals", "scatter", "TD_rank_residual E10_rank_residual", "cohort"),
    ("S5B_residuals", "scatter", "TD_rank_residual D2_rank_residual", "cohort"),
    ("S5C_replication", "matrix", "", "state"),
    ("S5D_validation", "scatter", "TD state_fraction", "state"),
]

if __name__ == "__main__":
    render("FigureS5", PANELS, Path(sys.argv[1]))
