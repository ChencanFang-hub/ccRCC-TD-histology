"""Reconstruct the numerical panels of FigureS13 from local source tables."""

from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from plot import render, heat, pd, np, BLUE, RED


def custom(k, d, page, save, report):
    if k == "S13G":
        full = d[d.design == "full_apparent"]
        for name, subset in d[d.design == "held_out"].groupby("cohort"):
            for metric, title in [
                ("agree_full", "Agreement with weighted whole-cohort TD (%)"),
                ("HR_24_high_point", "24-month relapse HR, high vs. low TD"),
            ]:
                f, ax = page(k, name)
                scale = 100 if metric == "agree_full" else 1
                for offset, m, label in [
                    (-1, "shift", "Mean shift"),
                    (0, "plain", "Unweighted CORAL"),
                    (1, "weighted", "Weighted CORAL"),
                ]:
                    grouped = subset[subset.method == m].groupby("k")[metric]
                    med = grouped.median() * scale
                    limits = [med - grouped.quantile(.025) * scale,
                              grouped.quantile(.975) * scale - med]
                    ax.errorbar(med.index + offset, med, yerr=limits,
                                fmt="o-", capsize=3, label=label)
                    for size, value in med.items():
                        report.append((k, name, m, f"{metric}_k_{size}",
                                       grouped.count().loc[size], value))
                if metric.startswith("HR"):
                    ax.axhline(1, ls="--", lw=.8, color="0.35")
                    ref = full.loc[(full.cohort == name) & (full.method == "weighted"), metric]
                    if len(ref) == 1:
                        ax.axhline(ref.iloc[0], ls=":", lw=1, color="0.35", label="Weighted whole cohort")
                ax.set(ylabel=title, xlabel="Reference patients", xticks=[20, 30, 50])
                ax.legend(frameon=False)
                save(f)
        return
    f, ax = page(k, "Original and aligned estimates")
    f.set_layout_engine(None)
    ax.axis("off")
    t = ax.table(cellText=d.values, colLabels=d.columns, loc="center")
    t.auto_set_font_size(False)
    t.set_fontsize(7)
    t.auto_set_column_width(list(range(len(d.columns))))
    save(f)


# Each item specifies a source, operation, variables and optional stratum.
PANELS = [
    ("S13A_distribution", "line", "left density cohort", ""),
    ("S13B_readings", "custom", "", ""),
    (
        "S13C_groups",
        "matrix",
        "all_original all_Zeiss_CORAL primary_Scotland_CORAL",
        "row",
    ),
    ("S13D_increment", "points", "delta_C CI_low CI_high", "horizon"),
    ("S13E_risks", "points", "risk_24_std std_lower std_upper", "layer"),
    ("S13F_concordance", "points", "C lo hi", "window"),
    ("S13G_repetitions", "custom", "", ""),
]

if __name__ == "__main__":
    render("FigureS13", PANELS, Path(sys.argv[1]), custom)
