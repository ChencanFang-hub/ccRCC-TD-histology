"""Reconstruct the numerical panels of Figure3 from local source tables."""

from functools import partial
from pathlib import Path
import sys

from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from plot import render, np

COLORS = {
    "HNF4G": "#9AA5B1",
    "HNF1B": "#C0862B",
    "HNF1A": "#7FA6D6",
    "HNF4A": "#3D6DB3",
    "TGFBR2": "#6A4C93",
}


def summarize(values, receptor, rng):
    if receptor:
        mean = values.mean()
        se = values.std(ddof=1) / np.sqrt(len(values))
        return mean, mean - 1.96 * se, mean + 1.96 * se
    samples = rng.choice(values, size=(2000, len(values)), replace=True)
    low, high = np.percentile(np.median(samples, axis=1), [2.5, 97.5])
    return np.median(values), low, high


def quintiles(k, d, page, save, report, *, rng):
    """Pair within each table only. Keep source order for seeded resampling."""
    receptor = k == "3H"
    amount = "pseudobulk_CP10k" in d
    if receptor:
        readout, value = "TGFBR2 expression", "TGFBR2_mean_CP10k"
        genes = ["TGFBR2"]
        ylabel = "Patient-centered log₂ expression"
    elif amount:
        readout, value = "mRNA", "pseudobulk_CP10k"
        genes = ["HNF4G", "HNF1B", "HNF1A", "HNF4A"]
        ylabel = "log₂ expression relative to the patient mean"
    else:
        readout, value = "Target activity", "value"
        genes = ["HNF1B", "HNF4G", "HNF4A"]
        ylabel = "Patient-centered target-gene activity"

    band = "Mean ± 1.96 SE" if receptor else "Median and 95% bootstrap CI"
    f, ax = page(k, f"{readout}    ·    {band}")
    x = np.arange(1, 6)
    direction = "Q1 > Q5" if receptor else "Q5 > Q1"
    labels = (
        ("mean", "mean_minus_1.96_SE", "mean_plus_1.96_SE")
        if receptor
        else ("median", "bootstrap_CI_low", "bootstrap_CI_high")
    )
    for gene in genes:
        group = d if receptor else d[d.gene == gene]
        wide = group.pivot(
            index="pair", columns="fifth" if amount else "quintile", values=value
        ).loc[group.pair.unique(), x]
        # The paired test precedes centering and includes all complete Q1–Q5
        # pairs, even when fewer than four mRNA quintiles can be plotted.
        diff = (wide[1] - wide[5] if receptor else wide[5] - wide[1]).dropna()
        p = stats.wilcoxon(
            diff, alternative="two-sided", correction=not receptor
        ).pvalue
        higher = int((diff > 0).sum())
        name = gene if receptor else f"{gene} {readout}"
        report.append((k, name, direction, "higher_count", len(diff), higher))
        report.append((k, name, "Q1 vs Q5", "signed_rank_p", len(diff), p))

        # mRNA uses a ratio before log transformation. Receptor expression
        # is log transformed first, then centered across available quintiles.
        if amount:
            a = wide.dropna(thresh=4) + 0.01
            centered = np.log2(a.div(a.mean(axis=1), axis=0))
        else:
            a = np.log2(wide + 0.01) if receptor else wide
            centered = a.sub(a.mean(axis=1), axis=0)

        stats_by_q = []
        for q in x:
            values = centered[q].dropna().to_numpy()
            triplet = summarize(values, receptor, rng)
            stats_by_q.append(triplet)
            for label, estimate in zip(labels, triplet):
                report.append((k, name, f"Q{q}", label, len(values), estimate))

        center, low, high = np.asarray(stats_by_q).T
        counts = ", ".join(map(str, centered.count()))
        label = f"{gene}    {higher}/{len(diff)}    $p$ = {p:.3g}\nn by quintile    {counts}"
        ax.fill_between(x, low, high, color=COLORS[gene], alpha=0.18, lw=0)
        ax.plot(x, center, "o-", color=COLORS[gene], mec="white", label=label)
    ax.axhline(0, color="#91999b", lw=0.8, ls="--", zorder=0)
    ax.set_xticks(x, ["Q1 (low)", "Q2", "Q3", "Q4", "Q5 (high)"])
    ax.set(xlabel="T program usage within patient", ylabel=ylabel)
    ax.legend(
        title=f"Two-sided Wilcoxon signed-rank test\nPatients with {direction}",
        frameon=False,
        loc="center left",
        bbox_to_anchor=(1, 0.5),
        labelspacing=1.6,
    )
    save(f)


# Each item specifies a source, operation, variables and optional stratum.
PANELS = [
    ("3A_drivers", "grid", "feature readout beta", "cohort"),
    ("3B_factors", "points", "mean_percentile_four_layers", ""),
    ("3C_contrasts", "matrix", "delta_native_T delta_native_D", "contrast_id"),
    ("3D_amount", "custom", "fifth pseudobulk_CP10k", "gene"),
    ("3D_activity", "custom", "quintile value", "gene"),
    ("3E_ligands", "points", "pearson", ""),
    ("3F_tissue", "points", "rho CI95_low CI95_high", ""),
    ("3G_loss", "box", "group value", "readout"),
    ("3H_receptor", "custom", "quintile TGFBR2_mean_CP10k", "program"),
    ("3I_response", "scatter", "T TGFb_noLR", ""),
    ("3J_residuals", "residuals", "rank_exposure_residual rank_response_residual", ""),
    ("3K_spots", "cells", "x_fullres y_fullres T PROGENy_TGFb", ""),
    ("3L_sections", "points", "rho", "cohort"),
    ("3M_treatment", "matrix", "HNF1B_dependent_ULM delta_T delta_D", "study_family"),
]

if __name__ == "__main__":
    # A single bootstrap stream follows the plotted gene order across both 3D pages.
    draw = partial(quintiles, rng=np.random.default_rng(5))
    render("Figure3", PANELS, Path(sys.argv[1]), draw)
