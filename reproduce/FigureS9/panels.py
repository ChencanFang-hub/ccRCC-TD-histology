"""Reconstruct the numerical panels of FigureS9 from local source tables."""

from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from plot import render, heat, pd, np


FAMILY_COLORS = {
    "Tumor programs and signatures": "#D05FA2",
    "Microenvironment states and signatures": "#1A9E77",
    "T-cell readouts": "#3A68AE",
    "Inflammation genes": "#E57F2A",
    "Checkpoint genes": "#6B4C9A",
    "Genomic features": "#8C8C8C",
}
COMMON = {
    "Hallmark G2M checkpoint": "Hallmark G2M checkpoint",
    "JAVELIN_Angio26 (primary)": "JAVELIN Angio",
    "Quantity|CD8_R3plusR5_theta_absolute": "CD8⁺ T abundance",
}
TRIALS = [
    ("CM025_OS", "CheckMate 025 · OS", 151, {
        **COMMON, "TDO2": "TDO2", "LGALS3": "LGALS3", "LGALS9": "LGALS9",
        "Tumor TGF-beta response (restricted)": "Tumor TGF-β response",
    }),
    ("JAVELIN_PFS", "JAVELIN Renal 101 · PFS", 141, {
        **COMMON, "MYH11⁺ vSMC-like CAF (within)": "D1 MYH11⁺ vSMC-like CAF",
        "CD274": "CD274",
    }),
]


def attenuation(d, page, save, report):
    # Omit the individual TD components and signatures from GSE87508.
    exclude = d.display_name.isin(["T", "D"]) | d.display_name.str.contains("GSE87508")
    candidates = d.loc[~exclude].copy()
    # Distinguish absolute and within-lineage estimates, alternative signatures,
    # and the restricted TGF-β response from the full and legacy scores.
    duplicate = candidates.display_name.duplicated(keep=False)
    variant = np.select(
        [candidates[c].eq(1) for c in ("is_absolute", "is_within", "is_legacy", "is_primary")],
        ["absolute", "within", "legacy", "primary"], default="restricted",
    )
    candidates["label"] = candidates.display_name
    candidates.loc[duplicate, "label"] += [f" ({v})" for v in variant[duplicate]]
    if not candidates.label.is_unique or not candidates.family.isin(FAMILY_COLORS).all():
        raise ValueError("Check S9B labels and readout families")

    for endpoint, title, expected, annotations in TRIALS:
        prefix = endpoint + "__"
        pct = prefix + "attenuation_percent"
        ranked = candidates.dropna(subset=[pct]).sort_values(pct, ascending=False).copy()
        calculated = 100 * (1 - ranked[prefix + "TD_joint_beta"] / ranked[prefix + "TD_base_beta"])
        if len(ranked) != expected or not np.allclose(calculated, ranked[pct], rtol=0, atol=1e-9):
            raise ValueError(f"Inconsistent attenuation estimates for {endpoint}")
        # As in the plotted series, positions are consecutive, including ties.
        ranked["position"] = np.arange(1, len(ranked) + 1)
        f, ax = page("S9B", f"{title}    ·    {len(ranked)} readouts")
        ax.axhline(0, color=".65", linewidth=0.7, zorder=0)
        for family, color in FAMILY_COLORS.items():
            group = ranked[ranked.family == family]
            if not group.empty:
                ax.scatter(group.position, group[pct], label=family, color=color,
                           s=22, edgecolors="white", linewidths=0.35)
        if not set(annotations).issubset(ranked.label):
            raise ValueError(f"Missing highlighted readout for {endpoint}")
        positive = 0
        for label, rank, value in ranked[["label", "position", pct]].itertuples(index=False):
            report.append(("S9B", title, label, "attenuation_percent", len(ranked), value))
            report.append(("S9B", title, label, "plot_position", len(ranked), rank))
            if label in annotations:
                if value >= 0:
                    xytext = (max(26, rank + 16), 88 - positive * 15)
                    positive += 1
                else:
                    xytext = (rank - 30, value + 6)
                ax.annotate(annotations[label], xy=(rank, value), xytext=xytext,
                            ha="left" if value >= 0 else "right", va="center",
                            arrowprops=dict(arrowstyle="-", color=".35", lw=0.6,
                                            relpos=(0 if value >= 0 else 1, 0.5)))
        ax.set(xlim=(-3, len(ranked) + 4), ylim=(-155, 95),
               xlabel="Rank", ylabel="Attenuation of TD × treatment interaction (%)")
        ax.legend(loc="lower left", frameon=False)
        save(f)


def custom(k, d, page, save, report):
    if k == "S9B":
        return attenuation(d, page, save, report)
    f, ax = page(k, "Checkpoint associations")
    z = d.set_index("gene").apply(
        lambda s: pd.to_numeric(s.str.split(" ").str[0], errors="coerce")
    )
    heat(ax, z, "Spearman ρ")
    save(f)


# Each item specifies a source, operation, variables and optional stratum.
PANELS = [
    ("S9A_interaction", "points", "TD_joint_HR", "cohort"),
    ("S9B_readouts", "custom", "CM025_OS__attenuation_percent JAVELIN_PFS__attenuation_percent", ""),
    ("S9C_contrasts", "points", "HR CI95_low CI95_high", "trial"),
    ("S9D_phenotype", "points", "rho CI95_low CI95_high", ""),
    ("S9E_checkpoint", "custom", "", ""),
]

if __name__ == "__main__":
    render("FigureS9", PANELS, Path(sys.argv[1]), custom)
