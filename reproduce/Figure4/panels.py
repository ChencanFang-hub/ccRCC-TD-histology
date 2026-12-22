"""Reconstruct the numerical panels of Figure4 from local source tables."""

from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from plot import render, heat, pd, np, BLUE, RED


def custom(k, d, page, save, report):
    f, ax = page(k, "Checkpoint associations")
    z = d.set_index("gene").apply(
        lambda s: pd.to_numeric(s.str.split(" ").str[0], errors="coerce")
    )
    heat(ax, z, "Spearman ρ")
    save(f)


# Each item specifies a source, operation, variables and optional stratum.
PANELS = [
    ("4G_protein", "points", "rho", ""),
    ("4A_survival", "km", "", "cohort"),
    ("4B_survival", "km", "", "cohort"),
    ("4C_composition", "scatter", "TD y", "panel"),
    ("4D_states", "grid", "program layer rho", ""),
    ("4E_response", "scatter", "TGFb_restricted cytotoxicity", ""),
    ("4E_response", "residuals", "tumor_resid cd8_resid", ""),
    ("4F_checkpoints", "custom", "", ""),
    ("4G_rna", "scatter", "TD_mean pseudobulk_log1pCP10k", "compartment"),
]

if __name__ == "__main__":
    render("Figure4", PANELS, Path(sys.argv[1]), custom)
