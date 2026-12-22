"""Figure 6F from the held-out transfer analysis in Table S4."""

import sys, os
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

plt.rcParams.update(
    {
        "axes.spines.right": False,
        "axes.spines.top": False,
        "font.size": 6,
        "axes.linewidth": 0.5,
    }
)
MM, INK = 1 / 25.4, "#272727"
FS = {"tiny": 5, "small": 6}
OUT = sys.argv[1]
runs = pd.read_csv(Path(OUT) / "transfer.tsv", sep="\t")
agC = (
    runs.groupby("k")[["SORCE", "Korea", "Scotland"]]
    .median()
    .reset_index()
    .melt(id_vars="k", var_name="cohort", value_name="agree4")
)
draws = runs.rename(columns={"local_RD": "RD_lim", "full_RD": "RD_full"})
primary = runs.primary.iloc[0]
summ = (
    draws.groupby("k")
    .agg(
        lim_median=("RD_lim", "median"),
        lim_p025=("RD_lim", lambda x: x.quantile(0.025)),
        lim_p975=("RD_lim", lambda x: x.quantile(0.975)),
        full_median=("RD_full", "median"),
    )
    .reset_index()
)

RED = "#b83b2c"
RED_LT = "#E9B3A6"
KS = [20, 30, 50]
COH = [
    ("SORCE", "SORCE", "o", "#2B2B2B"),
    ("Korea", "Korean", "s", "#5E5E5E"),
    ("Scotland", "Scottish", "^", "#8A8A8A"),
]
end = {
    ck: float(agC[(agC.cohort == ck) & (agC.k == 50)].agree4.iloc[0]) * 100
    for ck, _, _, _ in COH
}
ny = {
    "SORCE": end["SORCE"],
    "Korea": end["Korea"] + 0.9,
    "Scotland": end["Scotland"] - 0.9,
}
W, H, Lm, Rm = 45.0, 48.0, 10.6, 7.4
pw = W - Lm - Rm

fig = plt.figure(figsize=(W * MM, H * MM))
axT = fig.add_axes([Lm / W, 31.0 / H, pw / W, 13.0 / H])
axB = fig.add_axes([Lm / W, 12.0 / H, pw / W, 15.0 / H])
for ck, cl, mk, col in COH:
    v = [float(agC[(agC.cohort == ck) & (agC.k == k)].agree4.iloc[0]) * 100 for k in KS]
    axT.plot(range(3), v, color=col, lw=0.7, zorder=2)
    axT.plot(range(3), v, mk, ms=2.4, mfc=col, mec=col, mew=0, zorder=3)
    axT.text(
        2.16,
        ny[ck],
        cl,
        ha="left",
        va="center",
        fontsize=FS["tiny"],
        color=col if col != "#8A8A8A" else "#6B6B6B",
    )
axT.set_xlim(-0.35, 2.35)
axT.set_ylim(85, 96)
axT.set_yticks([85, 90, 95])
axT.set_xticks(range(3))
axT.set_xticklabels([])
axT.set_ylabel("Four-group\nagreement (%)", fontsize=FS["tiny"], linespacing=1.05)
axT.text(
    -0.35,
    97.0,
    "Against whole-cohort alignment",
    ha="left",
    va="bottom",
    fontsize=FS["tiny"],
)
rng = np.random.default_rng(7)
for i, k in enumerate(KS):
    d = draws[draws.k == k]
    y = d.RD_lim.values * 100
    x = i + rng.uniform(-0.15, 0.15, len(y))
    s = summ[summ.k == k].iloc[0]
    axB.plot(
        [i, i],
        [s.lim_p025 * 100, s.lim_p975 * 100],
        color=RED,
        lw=0.5,
        zorder=1,
        solid_capstyle="butt",
    )
    axB.scatter(x, y, s=1.6, color=RED_LT, lw=0, zorder=2)
    axB.plot(
        [i - 0.2, i + 0.2],
        [s.lim_median * 100] * 2,
        color=RED,
        lw=1.3,
        solid_capstyle="butt",
        zorder=3,
    )
    axB.plot(
        [i + 0.36],
        [s.full_median * 100],
        "D",
        ms=2.3,
        mfc="white",
        mec=INK,
        mew=0.6,
        zorder=4,
    )
axB.axhline(primary * 100, color="#9A9A9A", lw=0.55, ls=(0, (2.5, 1.8)), zorder=0)
axB.set_xlim(-0.35, 2.55)
axB.set_ylim(0, 35)
axB.set_yticks([0, 10, 20, 30])
axB.set_xticks(range(3))
axB.set_xticklabels([str(k) for k in KS])
axB.set_xlabel("Reference patients per center", fontsize=FS["small"])
axB.set_ylabel(
    "2-year relapse risk\ndifference (pp)", fontsize=FS["tiny"], linespacing=1.05
)
axB.text(
    -0.35,
    36.0,
    "Eligible, low H&E Angio26",
    ha="left",
    va="bottom",
    fontsize=FS["tiny"],
)
axB.text(
    2.6,
    primary * 100,
    "Primary\n(403)",
    ha="left",
    va="center",
    fontsize=FS["tiny"],
    color="#6B6B6B",
    linespacing=1.0,
)
hs = [
    Line2D([], [], color=RED, lw=1.3, label="Local reference, median"),
    Line2D(
        [],
        [],
        marker="D",
        ls="none",
        ms=2.3,
        mfc="white",
        mec=INK,
        mew=0.6,
        label="Whole-cohort alignment",
    ),
]
fig.legend(
    handles=hs,
    loc="lower left",
    bbox_to_anchor=(0.2 / W, 0.0),
    ncol=1,
    fontsize=FS["tiny"],
    handlelength=1.2,
    handletextpad=0.4,
    labelspacing=0.25,
)
for ax in (axT, axB):
    ax.tick_params(labelsize=FS["tiny"])
fig.savefig(
    os.path.join(OUT, "f_two_score_transfer_simulation.pdf"),
    dpi=600,
    bbox_inches="tight",
    pad_inches=0.03,
    transparent=True,
)
