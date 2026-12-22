"""Reconstruct the numerical panels of Figure3 from local source tables."""

from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from plot import render, heat, pd, np, BLUE, RED

# Each item specifies a source, operation, variables and optional stratum.
PANELS = [
    ("3A_drivers", "grid", "feature readout beta", "cohort"),
    ("3B_factors", "points", "mean_percentile_four_layers", ""),
    ("3C_contrasts", "matrix", "delta_native_T delta_native_D", "contrast_id"),
    ("3D_amount", "box", "fifth pseudobulk_CP10k", "gene"),
    ("3D_activity", "box", "quintile value", "gene"),
    ("3E_ligands", "points", "pearson", ""),
    ("3F_tissue", "points", "rho CI95_low CI95_high", ""),
    ("3G_loss", "box", "group value", "readout"),
    ("3H_receptor", "box", "quintile TGFBR2_detected_fraction", "program"),
    ("3I_response", "scatter", "T TGFb_noLR", ""),
    ("3J_residuals", "scatter", "rank_exposure_residual rank_response_residual", ""),
    ("3K_spots", "cells", "x_fullres y_fullres T PROGENy_TGFb", ""),
    ("3L_sections", "points", "rho", "cohort"),
    ("3M_treatment", "matrix", "HNF1B_dependent_ULM delta_T delta_D", "study_family"),
]

if __name__ == "__main__":
    render("Figure3", PANELS, Path(sys.argv[1]))
