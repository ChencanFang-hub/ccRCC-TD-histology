"""Reconstruct the numerical panels of FigureS2 from local source tables."""

from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from plot import render, heat, pd, np, BLUE, RED

# Each item specifies a source, operation, variables and optional stratum.
PANELS = [
    ("S2A_rank", "line", "k silhouette", ""),
    ("S2A_rank", "line", "k prediction_error", ""),
    ("S2B_hallmark", "grid", "set_id program hypergeometric_enrichment_p", ""),
    ("S2C_usage", "matrix", "P01 T P03 P04 P05 P06 D TD", "sample_index"),
    ("S2D_pseudobulk", "scatter", "bulk_TD sc_TD", ""),
    ("S2E=S2C_usage", "corr", "P01 T P03 P04 P05 P06 D TD", ""),
    ("S2F_agreement", "points", "rho", "cohort"),
    ("S2G_survival", "grid", "readout context_key HR", ""),
]

if __name__ == "__main__":
    render("FigureS2", PANELS, Path(sys.argv[1]))
