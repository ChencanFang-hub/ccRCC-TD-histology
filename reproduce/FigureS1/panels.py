"""Reconstruct the numerical panels of FigureS1 from local source tables."""

from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from plot import render, heat, pd, np, BLUE, RED


def custom(k, d, page, save, report):
    excluded = ["Unresolved", "Doublet-like", "Doublet-like (transfer-derived)", "Low quality"]
    if k in ("S1B", "S1D", "S1E"):
        from plot import map_cells
        keep = d[~d.level1_display.isin(excluded)]
        assert len(keep) == 593372
        if k == "S1D":
            keep = keep[keep.tissue != "unknown"]
            assert len(keep) == 589322
        label = {"S1B": "cohort", "S1D": "tissue", "S1E": "treatment"}[k]
        f, ax = page(k, label)
        map_cells(ax, keep, "UMAP_1", "UMAP_2", label)
        report.append((k, label, "cells", "displayed", len(keep), len(keep)))
        save(f)
        return
    if k == "S1F":
        a = d.pivot(index="category", columns="gene", values="mean_log_expression")
        z = (a - a.min()) / (a.max() - a.min())
        size = d.pivot(index="category", columns="gene", values="pct_expressing")
        assert z.shape == (10, 30)
        f, ax = page(k, "Canonical markers")
        y, x = np.indices(z.shape)
        sc = ax.scatter(x, y, s=size.to_numpy()*70, c=z.to_numpy(), cmap="viridis")
        ax.set_xticks(range(len(z.columns)), z.columns, rotation=90)
        ax.set_yticks(range(len(z)), z.index)
        f.colorbar(sc, ax=ax, label="Scaled mean log expression")
        save(f)
        return
    if k == "S1H":
        a = d[(~d.level1.isin(excluded)) & (d.tissue_group != "unknown")]
        a = a.pivot_table(index="level1", columns="sample_index", values="n",
                          aggfunc="sum", fill_value=0)
        assert a.shape == (10, 117) and a.to_numpy().sum() == 589322
        f, ax = page(k, "Cell composition by sample")
        (a / a.sum()).T.plot.bar(stacked=True, width=1, ax=ax, colormap="tab20")
        ax.set(xticks=[], xlabel="Sample", ylabel="Cell fraction")
        ax.legend(frameon=False, bbox_to_anchor=(1,1), fontsize=6)
        save(f)
        return
    f, ax = page(k, "Chromosome arms")
    heat(ax, d.drop(columns=["cohort", "n_malignant_cells"]), "Copy-number estimate")
    save(f)


# Each item specifies a source, operation, variables and optional stratum.
PANELS = [
    ("S1A_libraries", "scatter", "recalled_cells n_kept", ""),
    ("S1B_atlas", "custom", "", ""),
    ("S1C_integration", "points", "iLISI_median iLISI_q25 iLISI_q75", ""),
    ("S1C_integration", "points", "cLISI_median cLISI_q25 cLISI_q75", ""),
    ("S1D=S1B_atlas", "custom", "", ""),
    ("S1E=S1B_atlas", "custom", "", ""),
    ("S1F_markers", "custom", "", ""),
    ("S1G_arms", "custom", "", ""),
    ("S1H_counts", "custom", "", ""),
]

if __name__ == "__main__":
    render("FigureS1", PANELS, Path(sys.argv[1]), custom)
