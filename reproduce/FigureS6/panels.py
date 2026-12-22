"""Reconstruct the numerical panels of FigureS6 from local source tables."""

from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from plot import render, heat, pd, np, BLUE, RED

# Each item specifies a source, operation, variables and optional stratum.
PANELS = [
    ("S6A_spots", "cells", "x_fullres y_fullres TD", ""),
    ("S6A_sections", "pairs", "TD_q25 TD_q75", ""),
    ("S6B_distance", "line", "bin_mid_mm mean readout", "dataset"),
]

if __name__ == "__main__":
    render("FigureS6", PANELS, Path(sys.argv[1]))
