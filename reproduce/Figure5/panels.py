"""Reconstruct the numerical panels of Figure5 from local source tables."""

from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from plot import render, heat, pd, np, BLUE, RED

# Each item specifies a source, operation, variables and optional stratum.
PANELS = [
    ("5A_survival", "km", "", "cohort"),
    ("5B_estimates", "points", "HR lo hi", ""),
    ("5C_increment", "points", "delta_C", ""),
    ("5D_subtypes", "box", "CC34 TD", ""),
    (
        "5E_signal",
        "grid",
        "cell_type gene_set gene_set_signal_fraction_raw_counts",
        "label_scope",
    ),
    ("5F_survival", "km", "", "cohort"),
    ("5G_selection", "points", "Spearman_rho", "program"),
    ("5H_out_of_fold", "scatter", "RNA_TD OOF_panel_score_median", ""),
    ("5I_survival", "km", "", "cohort"),
    ("5J_risk", "points", "HR CI_low CI_high", ""),
    ("5J_concordance", "points", "delta_C", ""),
    ("5K_risk", "points", "HR CI_low CI_high", ""),
    ("5K_concordance", "points", "delta_C", ""),
]

if __name__ == "__main__":
    render("Figure5", PANELS, Path(sys.argv[1]))
