"""Reconstruct the numerical panels of FigureS12 from local source tables."""

from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from plot import render, heat, pd, np, BLUE, RED

# Each item specifies a source, operation, variables and optional stratum.
PANELS = [
    ("S12A_cutoffs", "line", "cutpoint HR cohort", "adjusted"),
    ("S12B_sites", "points", "HR CI_low CI_high", ""),
    ("S12C_matched", "points", "HE_only_HR HE_only_lower_95 HE_only_upper_95", ""),
    (
        "S12D_interactions",
        "points",
        "vessel_high_HR vessel_high_CI_low vessel_high_CI_high",
        "period",
    ),
    (
        "S12D_interactions",
        "points",
        "vessel_low_HR vessel_low_CI_low vessel_low_CI_high",
        "period",
    ),
    ("S12E_increments", "points", "delta_C CI_low CI_high", "horizon"),
    ("S12F_layers", "points", "HR CI_low CI_high", "layer"),
    ("S12G_survival", "km", "", "cohort"),
]

if __name__ == "__main__":
    render("FigureS12", PANELS, Path(sys.argv[1]))
