"""Reconstruct the numerical panels of FigureS17 from local source tables."""

from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from plot import render, heat, pd, np, BLUE, RED

# Each item specifies a source, operation, variables and optional stratum.
PANELS = [
    ("S17A_morphology", "points", "rho", "cohort"),
    ("S17B_residuals", "points", "rho", "cohort"),
    ("S17B_models", "points", "HE_aug_HR", "period"),
    ("S17C_variance", "points", "standalone_r2", "cohort"),
]

if __name__ == "__main__":
    render("FigureS17", PANELS, Path(sys.argv[1]))
