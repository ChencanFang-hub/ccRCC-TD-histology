"""Reconstruct the numerical panels of FigureS15 from local source tables."""

from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from plot import render, heat, pd, np, BLUE, RED

# Each item specifies a source, operation, variables and optional stratum.
PANELS = [
    ("S15A_tiles", "points", "tile_HE_TD", ""),
    ("S15B_composition", "points", "EOS_minus_CLEAR", ""),
    ("S15C_composition", "points", "EOS_minus_CLEAR", ""),
    ("S15D_spatial", "points", "rho", "target"),
]

if __name__ == "__main__":
    render("FigureS15", PANELS, Path(sys.argv[1]))
