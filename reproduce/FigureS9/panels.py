"""Reconstruct the numerical panels of FigureS9 from local source tables."""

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
    ("S9A_interaction", "points", "TD_joint_HR", "cohort"),
    ("S9B_readouts", "points", "CM025_OS__attenuation_percent", ""),
    ("S9C_contrasts", "points", "HR CI95_low CI95_high", "trial"),
    ("S9D_phenotype", "points", "rho CI95_low CI95_high", ""),
    ("S9E_checkpoint", "custom", "", ""),
]

if __name__ == "__main__":
    render("FigureS9", PANELS, Path(sys.argv[1]), custom)
