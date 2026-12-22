"""Reconstruct the numerical panels of FigureS2 from local source tables."""

from pathlib import Path
import sys

from scipy import stats
from matplotlib.colors import LinearSegmentedColormap

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from plot import render, pd, np, plt


PROGRAMS = ["P01", "T", "P03", "P04", "P05", "P06", "D"]
Q = "BH_all_program_x_50_Hallmark_q"
DATASETS = {
    "GSE159115": "#F28E2B",
    "GSE178481": "#E15759",
    "GSE202374": "#76B7B2",
    "GSE207493": "#59A14F",
    "GSE210038": "#EDC948",
    "PRJNA705464": "#9C755F",
}


def pathway_name(set_id):
    label = set_id.removeprefix("HALLMARK_").replace("_", " ").capitalize()
    for token, display in [
        ("Tnfa signaling via nfkb", "TNF-α signaling via NF-κB"),
        ("P53", "p53"), ("Uv ", "UV "), ("Mtorc1", "mTORC1"),
        ("Il2 stat5", "IL2–STAT5"), ("Kras", "KRAS"),
        ("Interferon gamma", "Interferon-γ"), ("Interferon alpha", "Interferon-α"),
        ("Epithelial mesenchymal", "Epithelial–mesenchymal"),
    ]:
        label = label.replace(token, display)
    return label


def hallmark(d, page, save, report):
    # The source retains significant hits from all 7 x 50 tests. Use the
    # original adjusted values, without repeating BH on this subset.
    hits = d.loc[d[Q] < 0.05].copy()
    # The source's "p" column contains the short program label.
    hits["column"] = pd.Categorical(hits["p"], PROGRAMS, ordered=True).codes
    if (hits["column"] < 0).any() or (hits[Q] <= 0).any():
        raise ValueError("Invalid Hallmark program or adjusted probability")
    # Group pathways by the program with the smallest q, then by that q.
    best = hits.loc[hits.groupby("set_id")[Q].idxmin()]
    sets = best.sort_values(["column", Q]).set_id.to_list()
    rows = pd.Categorical(hits.set_id, categories=sets).codes

    f, ax = page("S2B", "Hallmark enrichment by program (BH q < 0.05)")
    cmap = LinearSegmentedColormap.from_list(
        "enrichment", ["#F4F6F9", "#CFDCEA", "#93B4D4", "#5786B6", "#2E5C8F", "#173B63"]
    )
    dots = ax.scatter(
        hits["column"], rows, s=4 + 3.2 * hits.overlap_n,
        c=-np.log10(hits[Q]), cmap=cmap, vmin=0, vmax=12,
        edgecolors="#3C3C3C", linewidths=0.3,
    )
    labels = [pathway_name(s) for s in sets]
    ax.set_yticks(range(len(sets)), labels, fontsize=7)
    ax.set_xticks(range(len(PROGRAMS)), PROGRAMS)
    ax.set(xlim=(-0.6, len(PROGRAMS) - 0.4), ylim=(len(sets) - 0.5, -0.5))
    ax.xaxis.tick_top()
    ax.set_axisbelow(True)
    ax.grid(axis="y", color="#E6E9EC", lw=0.5)
    ax.spines[:].set_visible(False)
    ax.tick_params(length=0)
    f.colorbar(
        dots, ax=ax, label=r"$-\log_{10}$(BH $q$)", ticks=[0, 6, 12],
        shrink=0.6, extend="max",
    )
    sizes = [3, 8, 16]
    handles = [ax.scatter([], [], s=4 + 3.2 * n, color=cmap(0.65)) for n in sizes]
    ax.legend(handles, list(map(str, sizes)), title="Overlapping genes",
              loc="upper center", bbox_to_anchor=(0.5, 0), ncol=3, frameon=False)
    fields = ["p", "set_id", Q, "overlap_n", "top50_n"]
    for program, pathway, q, count, n in hits[fields].itertuples(index=False, name=None):
        report.append(("S2B", program, pathway, "overlap_n", n, count))
        report.append(("S2B", program, pathway, "BH_q", n, q))
        report.append(("S2B", program, pathway, "minus_log10_BH_q", n, -np.log10(q)))
    save(f)


def adjusted_spearman(x, y, dataset):
    """Residualize both sets of pooled ranks on dataset indicators."""
    ranks = pd.DataFrame({"x": x, "y": y}).rank()
    residuals = ranks - ranks.groupby(dataset).transform("mean")
    rho = residuals.x.corr(residuals.y)
    df = len(ranks) - 2 - (dataset.nunique() - 1)
    t = rho * np.sqrt(df / (1 - rho**2))
    return rho, 2 * stats.t.sf(abs(t), df)


def pseudobulk(d, save, report):
    pairs = [
        ("T", "sc_T_usage", "bulk_T_z"),
        ("D", "sc_D_usage", "bulk_D_z"),
        ("TD", "sc_TD", "bulk_TD"),
    ]
    # patient_index links replicate libraries only within this panel.
    # Each library contributes equally to its patient's mean.
    scores = [name for _, x, y in pairs for name in (x, y)]
    patients = d.groupby(["dataset", "patient_index"], as_index=False)[scores].mean()
    if (len(d) != 68 or len(patients) != 52 or d.patient_index.nunique() != 52
            or d[["dataset", "patient_index", *scores]].isna().any().any()):
        raise ValueError("Expected 68 complete libraries from 52 patients")

    f, axes = plt.subplots(1, 3, figsize=(9, 3.8), layout="constrained")
    f.suptitle(f"S2D    Single-cell and pseudobulk scores ({len(patients)} patients)",
               fontsize=11)
    for ax, (label, x, y) in zip(axes, pairs):
        for dataset, group in patients.groupby("dataset"):
            ax.scatter(group[x], group[y], s=24, color=DATASETS[dataset],
                       label=dataset, edgecolors="white", linewidths=0.3)
        pooled = stats.spearmanr(patients[x], patients[y])
        adjusted = adjusted_spearman(patients[x], patients[y], patients.dataset)
        lines = []
        for method, (rho, p) in [("All", pooled), ("Dataset-adjusted", adjusted)]:
            lines.append(f"{method}: ρ = {rho:.2f}, p = {p:.2g}")
            report.append(("S2D", method, label, "Spearman_rho", len(patients), rho))
            report.append(("S2D", method, label, "two_sided_p", len(patients), p))
        ax.set_title("\n".join(lines), loc="left", fontsize=8, linespacing=1.4)
        ax.set(xlabel=f"{label}, single-cell", ylabel=f"{label}, pseudobulk")
    f.legend(*axes[0].get_legend_handles_labels(), loc="outside lower center",
             ncol=len(DATASETS), frameon=False)
    save(f)


def custom(k, d, page, save, report):
    if k == "S2B":
        hallmark(d, page, save, report)
    elif k == "S2D":
        pseudobulk(d, save, report)


# Each item specifies a source, operation, variables and optional stratum.
PANELS = [
    ("S2A_rank", "line", "k silhouette", ""),
    ("S2A_rank", "line", "k prediction_error", ""),
    ("S2B_hallmark", "custom", "set_id p overlap_n BH_all_program_x_50_Hallmark_q", ""),
    ("S2C_usage", "matrix", "P01 T P03 P04 P05 P06 D TD", "sample_index"),
    ("S2D_pseudobulk", "custom", "sc_T_usage bulk_T_z sc_D_usage bulk_D_z sc_TD bulk_TD", "patient_index"),
    ("S2E=S2C_usage", "corr", "P01 T P03 P04 P05 P06 D TD", ""),
    ("S2F_agreement", "points", "rho", "cohort"),
    ("S2G_survival", "grid", "readout context_key HR", ""),
]

if __name__ == "__main__":
    render("FigureS2", PANELS, Path(sys.argv[1]), custom)
