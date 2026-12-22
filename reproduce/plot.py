"""Numerical panel reconstruction from the public figure inputs."""

import sys
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages

ROOT = Path(__file__).resolve().parent
plt.rcParams.update(
    {
        "font.size": 8,
        "axes.spines.right": False,
        "axes.spines.top": False,
        "pdf.fonttype": 42,
        "axes.linewidth": 0.6,
        "axes.prop_cycle": plt.cycler(
            color=["#236d88", "#b83b2c", "#729470", "#975182", "#bb842e"]
        ),
    }
)
BLUE, RED = "#236d88", "#b83b2c"


def load(key):
    folder = ROOT / ("Figure" + key.split("_")[0][:-1]) / "source"
    hits = list(folder.glob(key + ".tsv*"))
    if len(hits) != 1:
        raise ValueError(key)
    return pd.read_csv(hits[0], sep="\t", low_memory=False)


def heat(ax, frame, label):
    z = frame.apply(pd.to_numeric, errors="coerce").astype(float)
    image = ax.imshow(z, aspect="auto", cmap="RdBu_r", interpolation="nearest")
    if z.min().min() < 0 < z.max().max():
        bound = z.abs().max().max()
        image.set_clim(-bound, bound)
    if len(z) <= 45:
        ax.set_yticks(range(len(z)), [str(a)[:42] for a in z.index], fontsize=6)
    ax.set_xticks(
        range(z.shape[1]),
        [str(a)[:34] for a in z.columns],
        rotation=70,
        ha="right",
        fontsize=6,
    )
    ax.figure.colorbar(image, ax=ax, label=label, shrink=0.65)


def map_cells(ax, d, x, y, z):
    keys = d[z]
    if pd.api.types.is_numeric_dtype(keys):
        pts = ax.scatter(
            d[x], d[y], c=keys, cmap="RdBu_r", s=0.45, linewidths=0, rasterized=True
        )
        ax.figure.colorbar(pts, ax=ax, label=z, shrink=0.65)
    else:
        for i, (name, group) in enumerate(d.groupby(z)):
            ax.scatter(
                group[x],
                group[y],
                color=plt.cm.tab20((i % 20) / 19),
                s=0.38,
                label=str(name)[:40],
                linewidths=0,
                rasterized=True,
            )
        if keys.nunique() <= 25:
            ax.legend(
                loc="center left",
                bbox_to_anchor=(1, 0.5),
                markerscale=7,
                frameon=False,
                fontsize=6,
            )
    ax.set_aspect("equal")
    if x == "x_fullres":
        ax.invert_yaxis()
    ax.set_axis_off()


def render(fig, requests, out, panel_fn=None):
    out.mkdir(exist_ok=True, parents=True)
    report = []
    with PdfPages(out / (fig + ".pdf")) as pdf:

        def page(k, title):
            f, ax = plt.subplots(figsize=(8, 5.8), layout="constrained")
            ax.set_title(f"{k}    {title}", loc="left", fontsize=11, pad=12)
            return f, ax

        def save(f):
            pdf.savefig(f, dpi=220)
            plt.close(f)

        for key, mode, cols, group in requests:
            k = key.split("_")[0]
            actual = key
            if "=" in key:
                k, actual = key.split("=")
            d = load(actual)
            if k == "4G" and "compartment" in d:
                d = d[d.compartment == "Tumor"]
            if k == "2A":
                d = d[d.eligible == True]
            if k == "2G":
                d = d[d[cols.split()[1].split("_")[0] + "_plotted"] == True]
            if k == "S13G":
                d = d[~d["clip"]]
            if k == "S2C":
                d["sample_index"] = np.arange(1, len(d) + 1)
            if k == "S8F":
                d = d[d.use_in_primary == True]
            cols = cols.split()
            title = actual.split("_", 1)[1].replace("_", " ")
            if mode == "custom":
                panel_fn(k, d, page, save, report)
                continue
            if k == "S6A" and mode == "cells":
                for label, v in d.groupby("section"):
                    f, ax = page(k, label)
                    map_cells(ax, v, *cols)
                    save(f)
                continue
            if mode == "cells":
                for col in cols[2:]:
                    f, ax = page(k, col)
                    map_cells(ax, d, *cols[:2], col)
                    save(f)
                continue
            if mode == "corr":
                f, ax = page(k, "Spearman correlations")
                heat(ax, d[cols].corr(method="spearman"), "Spearman ρ")
                save(f)
                continue
            if mode == "matrix":
                f, ax = page(k, title)
                if not cols:
                    cols = [c for c in d if c.endswith("_rho")]
                heat(ax, d.set_index(group)[cols], title)
                save(f)
                continue
            groups = d.groupby(group, sort=False, dropna=False) if group else [("", d)]
            for name, a in groups:
                f, ax = page(k, f"{title}   {name}")
                if mode == "km":
                    for label, b in a.groupby("group"):
                        b = b.sort_values("month")
                        ax.step(
                            np.r_[0, b.month],
                            np.r_[1, b.survival],
                            where="post",
                            label=label,
                        )
                        if "total" in b:
                            est = np.cumprod(1 - b.events / b.at_risk)
                            if not np.allclose(est, b.survival):
                                raise ValueError(k)
                        report.append(
                            (
                                k,
                                name,
                                label,
                                "survival_at_last_event",
                                len(b),
                                b.survival.iloc[-1],
                            )
                        )
                    ax.set(
                        xlabel="Months", ylabel="Survival probability", ylim=(0, 1.02)
                    )
                    ax.legend(frameon=False)
                elif mode == "scatter":
                    a = a[cols].dropna()
                    x, y = cols
                    ax.scatter(
                        a[x], a[y], s=8, alpha=0.6, edgecolors="none", rasterized=True
                    )
                    if len(a) > 2 and min(a.nunique()) > 1:
                        r = stats.spearmanr(a[x], a[y]).statistic
                        ax.text(
                            0.03,
                            0.98,
                            f"Spearman ρ = {r:.3f}   n = {len(a)}",
                            va="top",
                            transform=ax.transAxes,
                        )
                        report.append((k, name, y, "Spearman_rho", len(a), r))
                    ax.set(xlabel=x, ylabel=y)
                elif mode == "pairs":
                    a = a[cols].dropna()
                    ax.plot([0, 1], a.T, color="#91999b", lw=0.6, alpha=0.55)
                    ax.plot([0, 1], a.median(), color=RED, lw=2, marker="o")
                    ax.set_xticks([0, 1], cols)
                    diff = a.iloc[:, 1] - a.iloc[:, 0]
                    report.append(
                        (k, name, "paired", "median_change", len(diff), diff.median())
                    )
                    if (
                        len(diff)
                        and diff.ne(0).all()
                        and not diff.abs().duplicated().any()
                    ):
                        report.append(
                            (
                                k,
                                name,
                                "paired",
                                "signed_rank_p",
                                len(diff),
                                stats.wilcoxon(diff, method="exact").pvalue,
                            )
                        )
                elif mode == "grid":
                    rows, columns, value = cols
                    z = a.pivot_table(
                        index=rows, columns=columns, values=value, aggfunc="median"
                    )
                    heat(ax, z, value)
                elif mode == "box":
                    x, y = cols
                    bins = [
                        (n, g[y].dropna())
                        for n, g in a.groupby(x)
                        if g[y].notna().any()
                    ]
                    ax.boxplot(
                        [v for _, v in bins],
                        tick_labels=[str(n) for n, _ in bins],
                        showfliers=False,
                    )
                    for i, (n, v) in enumerate(bins, 1):
                        ax.scatter(
                            i + np.linspace(-0.12, 0.12, len(v)),
                            v,
                            color=BLUE,
                            s=3,
                            alpha=0.45,
                        )
                        report.append((k, name, n, "median", len(v), v.median()))
                    ax.tick_params(axis="x", labelrotation=40)
                    ax.set(xlabel=x, ylabel=y)
                elif mode == "line":
                    x, y, *labels = cols
                    for n, b in (a.groupby(labels[0]) if labels else [("", a)]):
                        s = b.groupby(x)[y].median()
                        ax.plot(
                            s.index, s, marker="." if len(s) < 50 else None, label=n
                        )
                    if labels:
                        ax.legend(frameon=False, fontsize=6)
                    ax.set(xlabel=x, ylabel=y)
                else:
                    # One estimate per source row. Retain the input order to preserve stratification.
                    point, *limits = cols
                    shown = a.copy()
                    for field in cols:
                        shown[field] = pd.to_numeric(a[field], errors="coerce")
                    shown = shown.dropna(subset=[point])
                    y = np.arange(len(shown))
                    if limits:
                        ax.hlines(
                            y, shown[limits[0]], shown[limits[1]], lw=0.7, color=BLUE
                        )
                    ax.scatter(shown[point], y, s=10, color=BLUE)
                    if "HR" in point and (shown[point] > 0).all():
                        ax.set_xscale("log")
                        ax.axvline(1, c=".6", lw=0.6)
                    elif "rho" in point or "delta" in point:
                        ax.axvline(0, c=".6", lw=0.6)
                    labels = [
                        c
                        for c in [
                            "cohort",
                            "scope",
                            "stratum",
                            "term",
                            "readout",
                            "model",
                            "window",
                            "layer",
                            "period",
                            "target",
                            "keynote564",
                            "vessel_half",
                            "TD_group",
                            "gene",
                            "feature",
                            "label",
                            "state",
                            "pathway",
                            "metric",
                            "TF",
                            "ligand",
                            "effect",
                            "context",
                            "mode",
                            "comparison",
                            "arm",
                            "cell",
                            "adjustment",
                            "HE_readout",
                            "condition",
                            "quadrant",
                        ]
                        if c in shown and c != group and shown[c].nunique() > 1
                    ]
                    if 0 < len(y) <= 35 and labels:
                        names = shown[labels[:4]].astype(str).agg(" · ".join, axis=1)
                        ax.set_yticks(y, [s[:48] for s in names], fontsize=6)
                    else:
                        ax.set_ylabel("Source row")
                    ax.set_xlabel(point)
                    ax.invert_yaxis()
                save(f)
    if report:
        pd.DataFrame(
            report, columns=["panel", "stratum", "variable", "statistic", "n", "value"]
        ).to_csv(out / (fig + "_statistics.tsv"), sep="\t", index=False)
