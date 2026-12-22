"""Reconstruct the numerical panels of Figure6 from local source tables."""

from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from plot import render, heat, pd, np, BLUE, RED


def custom(k, d, page, save, report):
    from scipy.ndimage import gaussian_filter

    for j, a in d.groupby("section"):
        f, ax = page(k, f"Section {j} · RNA TD {a.RNA_TD.iloc[0]:.2f}")
        w = int(np.ceil((a.x_preview + a.width_preview).max())) + 1
        h = int(np.ceil((a.y_preview + a.height_preview).max())) + 1
        canvas = np.full((h, w), np.nan)
        occupied = np.zeros((h, w), bool)
        for r in a.itertuples(index=False):
            x, y = r.x_preview, r.y_preview
            region = np.s_[
                round(y) : round(y + r.height_preview) + 1,
                round(x) : round(x + r.width_preview) + 1,
            ]
            occupied[region] = True
            if r.scored:
                canvas[region] = r.tile_TD
        y, x = np.where(occupied)
        sig = 0.012 * max(np.ptp(x), np.ptp(y))
        mask = np.isfinite(canvas)
        sm = gaussian_filter(np.nan_to_num(canvas), sig) / np.maximum(
            gaussian_filter(mask.astype(float), sig), 1e-6
        )
        ax.imshow(occupied, cmap="Greys", vmin=0, vmax=5)
        pts = ax.imshow(
            np.where(mask, sm, np.nan),
            cmap="RdBu_r",
            vmin=d.tile_TD.quantile(0.02),
            vmax=d.tile_TD.quantile(0.98),
        )
        ax.set_axis_off()
        f.colorbar(pts, ax=ax, label="Local TD", shrink=0.6)
        save(f)


# Each item specifies a source, operation, variables and optional stratum.
PANELS = [
    ("6A_tissue", "box", "pool_group n_sampled_tiles", ""),
    ("6B_maps", "custom", "", ""),
    ("6C_platform", "corr", "RNA_TD HE_TD protein_z", ""),
    ("6D_training", "scatter", "RNA_TD HE_TD_UNI_OOF", ""),
    ("6D_external", "scatter", "RNA_TD HE_TD", ""),
    ("6E_survival", "km", "", "cohort"),
    ("6F_transfer", "line", "k SORCE", ""),
    ("6G_periods", "points", "HR CI_low CI_high", "window"),
    ("6G_independent", "points", "HR lo hi", ""),
    ("6H_increments", "points", "delta_C CI_low CI_high", "horizon"),
    ("6I_groups", "points", "risk_24m lower_95 upper_95", "keynote564"),
    ("6I_increment", "points", "delta_C", ""),
]

if __name__ == "__main__":
    render("Figure6", PANELS, Path(sys.argv[1]), custom)
