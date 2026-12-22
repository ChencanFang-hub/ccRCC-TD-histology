"""Reconstruct the numerical panels of Figure7 from local source tables."""

from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from plot import render, heat, pd, np, BLUE, RED


def custom(k, d, page, save, report):
    if k == "7B":
        for cohort, a in d.groupby("cohort"):
            fractions = a.filter(regex="_fraction$")
            z = fractions.loc[:, fractions.nunique() > 1].corrwith(
                a.RNA_TD, method="spearman"
            )
            report.extend(
                (k, cohort, label, "Spearman_rho", len(a), v) for label, v in z.items()
            )
            f, ax = page(k, cohort)
            z.plot.barh(ax=ax, color=BLUE)
            ax.set_xlabel("Spearman ρ with RNA TD")
            save(f)
    else:
        f, ax = page(k, "Slide scores and thresholds")
        r = d.iloc[0]
        ax.scatter([r.TD, r.Angio26], [1, 0], label="Observed", color=BLUE)
        ax.scatter(
            [r.cut, r.Angio26_median],
            [1, 0],
            marker="|",
            s=200,
            color=RED,
            label="Threshold",
        )
        ax.set_yticks([0, 1], ["H&E Angio26", "H&E TD"])
        ax.set_ylim(-0.6, 1.6)
        ax.legend(frameon=False)
        save(f)


# Each item specifies a source, operation, variables and optional stratum.
PANELS = [
    ("7A_fields", "points", "center_tile_TD", ""),
    ("7B_composition", "custom", "", ""),
    ("7C_nuclei", "points", "rho", "cohort"),
    ("7D_windows", "points", "vessel_area_pct_tumor_compartment", ""),
    ("7E_vessels", "points", "rho", "cohort"),
    ("7F_borders", "points", "rho", "cohort"),
    ("7G_mechanisms", "points", "rho CI95_low CI95_high", "cohort"),
    ("7H_example", "custom", "", ""),
]

if __name__ == "__main__":
    render("Figure7", PANELS, Path(sys.argv[1]), custom)
