"""Reconstruct the numerical panels of Figure7 from local source tables."""

from pathlib import Path
import sys
from matplotlib.colors import LinearSegmentedColormap

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from plot import render, heat, pd, np, BLUE, RED

# Dictionary order is the manuscript row order. The two panels share 13 features.
FEATURES = {
    "PBRM1_mut_observed": r"$\mathit{PBRM1}$ mutation",
    "9p_loss_vs_unchanged": "9p loss",
    "CDKN2A_any_loss": r"$\mathit{CDKN2A}$ loss",
    "TGFB1_log2TPMplus1": "TGF-β1 ligand",
    "PROGENy_TGFb": "TGF-β response",
    "PROGENy_MAPK": "MAPK response",
    "CollecTRI_SNAI1": "SNAI1 activity",
    "CollecTRI_SNAI2": "SNAI2 activity",
    "CollecTRI_ZEB2": "ZEB2 activity",
    "CollecTRI_HNF1A": "HNF1A activity",
    "CollecTRI_HNF1B": "HNF1B activity",
    "PERT_HNF1B_GSE297988__minusTTop30": "HNF1B-dependent",
    "PERT_HNF4A_GSE226439__minusTTop30": "HNF4A-dependent",
    "PERT_HNF4G_GSE226439__minusTTop30": "HNF4G-dependent",
    "PERT_HNF4A_HNF4G_GSE226439__minusTTop30": "HNF4A/G-dependent",
    "HIF2A_dependency_ULM": "HIF-2α-dependent genes",
    "VHL_rescue_dependency_ULM": "HIF-2α-dependent, VHL rescue",
    "RNA_E10_theta": "E10 tip-like EC",
    "RNA_D2_theta": r"D2 $\mathit{VCAN}^{+}$ CAF",
}


def mechanism_plot(k, d, page, save):
    """Display the panel-specific BH results without recomputing from rounded p values."""
    main = k == "7G"
    protein = (
        [("protein_TD_platform_merged_z", "Protein TD")]
        if main
        else [
            ("protein_TD_TMT_discovery98", "Protein TD\nTMT"),
            ("protein_TD_DIA_added109", "Protein TD\nDIA"),
        ]
    )
    columns = [
        ("TCGA", "RNA_TD", "RNA TD"),
        ("TCGA", "HE_TD", "H&E TD"),
        ("CPTAC", "RNA_TD", "RNA TD"),
        *(("CPTAC", key, label) for key, label in protein),
        ("CPTAC", "HE_TD", "H&E TD"),
    ]
    observed = set(d.mechanism)
    names = [name for name in FEATURES if name in observed]
    values = d.set_index(["cohort", "readout", "mechanism"], verify_integrity=True)
    expected = {(c, r, m) for c, r, _ in columns for m in names}
    if not main:
        expected.remove(("CPTAC", "protein_TD_DIA_added109", "9p_loss_vs_unchanged"))
    if len(names) != (13 if main else 19) or set(values.index) != expected:
        raise ValueError(f"Unexpected feature or missing result in {k}")

    title = "Genomic, regulatory and niche features"
    f, ax = page(k, title)
    f.set_layout_engine("none")
    width, pitch = 595, 20
    height = len(names) * pitch + 168
    f.set_size_inches(width / 72, height / 72)
    ax.set_position(
        [175 / width, 93 / height, 399 / width, len(names) * pitch / height]
    )
    ax.set_title("", loc="left")
    ink = "#243849"
    f.text(0.032, 1 - 21 / height, f"{k}   {title}", color=ink, size=12, weight="bold")
    ax.set(xlim=(-0.5, len(columns) - 0.5), ylim=(len(names) - 0.5, -0.5))
    ax.spines[:].set_visible(False)
    ax.set_yticks(range(len(names)), [FEATURES[v] for v in names])
    ax.set_xticks(range(len(columns)), [label for _, _, label in columns])
    ax.tick_params(length=0, pad=7, colors=ink, labelsize=9)
    ax.xaxis.tick_top()
    for start, end, cohort in [(0, 2, "TCGA-KIRC"), (2, len(columns), "CPTAC")]:
        ax.text(
            (start + end - 1) / 2,
            -2.4,
            cohort,
            ha="center",
            va="center",
            fontsize=9,
            color=ink,
            weight="bold",
        )
        ax.plot(
            [start - 0.43, end - 0.57],
            [-2.05, -2.05],
            lw=0.7,
            color="#8195a5",
            clip_on=False,
        )
    ax.axvline(1.5, lw=0.8, color="#b0bfca")
    palette = LinearSegmentedColormap.from_list(
        "rho", ["#1f4e8c", "#4f7db8", "#9da3ab", "#c9705a", "#9e2b22"]
    )
    fdr = "FDR_BH_global_main" if main else "FDR_panel"

    def radius(logp):
        # Circle radius in points, capped at the manuscript scale.
        return pitch * (0.12 + 0.03 * min(logp, 10))

    x, y, size, rho = [], [], [], []
    for i, name in enumerate(names):
        if i % 2 == 0:
            ax.axhspan(i - 0.5, i + 0.5, color="#f3f6f8", lw=0, zorder=0)
        for j, (cohort, readout, _) in enumerate(columns):
            key = cohort, readout, name
            if key not in values.index:
                ax.text(j, i, "n.d.", ha="center", va="center", color="#647786")
                continue
            row = values.loc[key]
            r = radius(-np.log10(row.P))
            x.append(j)
            y.append(i)
            size.append((2 * r) ** 2)
            rho.append(row.rho)
            stars = "*" * sum(row[fdr] < q for q in (0.05, 0.01, 0.001))
            ax.annotate(
                stars,
                (j, i),
                xytext=(r + 1.5, -1.5),
                textcoords="offset points",
                color=ink,
                fontsize=8,
                va="center",
            )
    dots = ax.scatter(x, y, s=size, c=rho, cmap=palette, vmin=-0.6, vmax=0.6, lw=0)
    bar = f.add_axes([175 / width, 59 / height, 137 / width, 7 / height])
    f.colorbar(
        dots, cax=bar, orientation="horizontal", ticks=[-0.6, 0, 0.6], extend="both"
    )
    f.text(0.21, 62 / height, r"Spearman $\rho$", ha="right", va="center", color=ink)
    keys = [
        ax.scatter([], [], s=(2 * radius(v)) ** 2, c="#87929e", lw=0, label=label)
        for v, label in [(2, "2"), (5, "5"), (10, "≥10")]
    ]
    f.legend(
        handles=keys,
        loc="center right",
        bbox_to_anchor=(0.965, 58 / height),
        title=r"$-\log_{10} p$",
        ncol=3,
        frameon=False,
        handletextpad=0.3,
    )
    f.text(
        0.032,
        22 / height,
        f"BH FDR across {len(d)} tests     * < 0.05     ** < 0.01     *** < 0.001",
        color=ink,
    )
    f.text(
        0.032,
        9 / height,
        r"RNA TD excludes $\mathit{TGFB1}$ for the TGF-β1 ligand comparison."
        + ("" if main else "    n.d. = not determined."),
        color=ink,
    )
    save(f)


def custom(k, d, page, save, report):
    if k == "7G":
        mechanism_plot(k, d, page, save)
    elif k == "7B":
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
    ("7G_mechanisms", "custom", "", ""),
    ("7H_example", "custom", "", ""),
]

if __name__ == "__main__":
    render("Figure7", PANELS, Path(sys.argv[1]), custom)
