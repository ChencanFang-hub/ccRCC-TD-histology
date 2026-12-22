"""Reconstruct the numerical panels of FigureS7 from local source tables."""

from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from plot import render, heat, pd, np, BLUE, RED

# Each item specifies a source, operation, variables and optional stratum.
PANELS = [
    ("S7A_motif", "pairs", "T_fifth1 T_fifth5", "family"),
    ("S7B_genes", "matrix", "HNF4A HNF4G HNF1B", "gene"),
    ("S7C_coverage", "line", "relative_start_bp mean_CPM GSM", "locus"),
    ("S7D_estimates", "points", "rho", ""),
]

if __name__ == "__main__":
    render("FigureS7", PANELS, Path(sys.argv[1]))
