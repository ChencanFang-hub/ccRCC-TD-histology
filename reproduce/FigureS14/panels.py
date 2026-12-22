"""Reconstruct the numerical panels of FigureS14 from local source tables."""

from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from plot import render, heat, pd, np, BLUE, RED

# Each item specifies a source, operation, variables and optional stratum.
PANELS = [
    ("S14A_groups", "points", "risk_24m lower_95 upper_95", "keynote564"),
    ("S14B_area", "points", "risk_24m lower_95 upper_95", "keynote564"),
    ("S14C_calibration", "line", "mean_predicted km_observed baseline", "cohort"),
    ("S14D_decision", "line", "threshold nb_with_HE_TD baseline", "cohort"),
]

if __name__ == "__main__":
    render("FigureS14", PANELS, Path(sys.argv[1]))
