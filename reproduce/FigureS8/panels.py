"""Reconstruct the numerical panels of FigureS8 from local source tables."""

from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from plot import render, heat, pd, np, BLUE, RED

# Each item specifies a source, operation, variables and optional stratum.
PANELS = [
    ("S8A_pathways", "points", "rho", "target"),
    ("S8B_families", "grid", "pathway study_family effect_family_mean", ""),
    ("S8C_transcription", "points", "median_effect", ""),
    ("S8D_matched", "points", "real_family_mean", ""),
    ("S8E_partial", "grid", "pathway target rho", ""),
    ("S8F_response", "box", "source_RNA_group model_z_T", ""),
    ("S8F_response", "box", "source_RNA_group model_z_D", ""),
    ("S8F_response", "box", "source_RNA_group model_TD", ""),
    ("S8G_cells", "points", "median_rho q1 q3", ""),
    ("S8G_patients", "points", "rho CI95_low CI95_high", ""),
    ("S8G_cohorts", "points", "rho CI95_low CI95_high", ""),
]

if __name__ == "__main__":
    render("FigureS8", PANELS, Path(sys.argv[1]))
