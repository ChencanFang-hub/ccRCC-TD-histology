"""Reconstruct the numerical panels of FigureS10 from local source tables."""

from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from plot import render, heat, pd, np, BLUE, RED

def panel_size(k, data, page, save, report):
    for metric, title in (("Spearman_rho", "Spearman ρ"), ("AUC_high_third", "AUC")):
        f, ax = page(k, title + " across 30 cross-validation repeats")
        for mode, color, label in [
            ("standard", "#878787", "All candidates"),
            ("HPA_detectable", "#202020", "Antibody filter"),
        ]:
            rows = data[(data.candidate_set == mode) & (data.k_each > 0)]
            grouped = rows.groupby("k_each")[metric]
            assert (grouped.size() == 30).all()
            x = np.array(sorted(rows.k_each.unique()))
            median = grouped.median()
            ax.plot(x, median, color=color, label=label)
            ax.fill_between(x, grouped.quantile(.025), grouped.quantile(.975),
                            color=color, alpha=.14, linewidth=0)
            for size, value in median.items():
                report.append((k, mode, metric, f"median_k_{size}", 30, value))
            if mode == "HPA_detectable":
                ax.scatter(6, median.loc[6], color=RED, zorder=4, s=35)
        baseline = data.loc[data.candidate_set == "full51_upper", metric]
        assert len(baseline) == 30
        ax.axhline(baseline.median(), ls="--", color=BLUE, label="All 51 proteins")
        ax.set(xlabel="Proteins per program", ylabel=title, xticks=x)
        ax.legend(frameon=False)
        save(f)


# Each item specifies a source, operation, variables and optional stratum.
PANELS = [
    ("S10A_survival", "points", "HR CI_low CI_high", "endpoint"),
    ("S10B_ranking", "points", "C", "cohort"),
    ("S10C_joint", "points", "TD_HR TD_CI_low TD_CI_high", ""),
    ("S10D_repeats", "custom", "", ""),
]

if __name__ == "__main__":
    render("FigureS10", PANELS, Path(sys.argv[1]), panel_size)
