"""Reconstruct the numerical panels of FigureS11 from local source tables."""

from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from plot import render, heat, pd, np, BLUE, RED

# Each item specifies a source, operation, variables and optional stratum.
PANELS = [
    ("S11A_paired", "scatter", "raw_encoded_TD official_TD", ""),
    ("S11B_folds", "points", "spearman_rho ci95_low ci95_high", "target"),
    ("S11C_performance", "points", "Spearman_rho", ""),
    ("S11D=6C_platform", "scatter", "protein_TD HE_TD", "platform"),
    ("S11E_within", "points", "spearman_rho spearman95_lo spearman95_hi", ""),
    (
        "S11F_chromophobe",
        "scatter",
        "RNA_TD_percentile_vs_TCGA518 HE_TD_percentile_vs_TCGA495_OOF",
        "",
    ),
]

if __name__ == "__main__":
    render("FigureS11", PANELS, Path(sys.argv[1]))
