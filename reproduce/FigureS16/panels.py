"""Reconstruct the numerical panels of FigureS16 from local source tables."""

from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from plot import render, heat, pd, np, BLUE, RED
from Figure7.panels import mechanism_plot


def custom(k, d, page, save, report):
    if k == "S16D":
        mechanism_plot(k, d, page, save)
    elif k == "7B":
        for cohort, a in d.groupby("cohort"):
            z = a.filter(regex="_fraction$").corrwith(a.RNA_TD, method="spearman")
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
    ("S16C_pairs", "scatter", "HE_density CD105_density", ""),
    ("S16A_vessels", "points", "rho", "cohort"),
    ("S16B_fields", "scatter", "window_HE_per_mm2 window_CD105_per_mm2", ""),
    ("S16C_staining", "points", "rho CI95_low CI95_high", ""),
    ("S16D_mechanisms", "custom", "", ""),
    ("S16E_example", "custom", "", ""),
]

if __name__ == "__main__":
    render("FigureS16", PANELS, Path(sys.argv[1]), custom)
