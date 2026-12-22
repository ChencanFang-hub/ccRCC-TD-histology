"""Reconstruct the numerical panels of Figure1 from local source tables."""

from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from plot import render, heat, pd, np, BLUE, RED

def potency(k, d, page, save, report):
    from scipy.stats import wilcoxon

    a = d.dropna(subset=["pair"]).pivot(index="pair", columns="reference_group",
                                        values="patient_mean_potency")
    a = a[["T_high_tumor", "D_high_tumor"]]
    proximal = d.loc[d.reference_group == "normal_proximal_tubule", "patient_mean_potency"]
    assert a.shape == (60, 2) and len(proximal) == 53
    f, ax = page(k, "Mean CytoTRACE 2 potency per patient")
    ax.plot([1, 2], a.T, color=".75", linewidth=.6, alpha=.75)
    for i, values in enumerate([proximal, a.iloc[:, 0], a.iloc[:, 1]]):
        ax.scatter(np.full(len(values), i), values, color=BLUE, alpha=.6, s=12)
        ax.hlines(values.median(), i-.14, i+.14, color=RED, lw=2)
    ax.set_xticks([0, 1, 2], ["Proximal tubule", "T-high tumor", "D-high tumor"])
    ax.set_ylabel("Patient mean potency")
    diff = a.iloc[:, 1] - a.iloc[:, 0]
    report.append((k, "tumor", "D-high minus T-high", "signed_rank_p", len(a),
                   wilcoxon(diff, alternative="two-sided").pvalue))
    save(f)


# Each item specifies a source, operation, variables and optional stratum.
PANELS = [
    ("1B_atlas", "cells", "UMAP_1 UMAP_2 cell_type", ""),
    ("1C_epithelial", "cells", "UMAP_compartment_1 UMAP_compartment_2 group", ""),
    (
        "1D_genes",
        "matrix",
        "P01_spectra_score T_spectra_score P03_spectra_score P04_spectra_score P05_spectra_score P06_spectra_score D_spectra_score",
        "gene",
    ),
    (
        "1D_usage",
        "cells",
        "UMAP_compartment_1 UMAP_compartment_2 P01_usage T_usage P03_usage P04_usage P05_usage P06_usage D_usage",
        "",
    ),
    ("1E_outcomes", "grid", "readout context_key HR", ""),
    ("1F_potency", "custom", "", ""),
    ("1G_tumor", "cells", "UMAP_compartment_1 UMAP_compartment_2 TD_cell", ""),
    ("1H_balance", "scatter", "T_usage_mean D_usage_mean", ""),
]

if __name__ == "__main__":
    render("Figure1", PANELS, Path(sys.argv[1]), potency)
