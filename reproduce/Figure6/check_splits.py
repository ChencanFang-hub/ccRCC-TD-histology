"""Reconstruct local Angio26 medians and compare all split-level four-group assignments."""

from pathlib import Path
import numpy as np
import pandas as pd

root = Path(__file__).resolve().parent
x = pd.read_csv(
    root.parent / "TableS4/independent.tsv", sep="\t", float_precision="round_trip"
)
z = pd.read_csv(root / "heldout.tsv", sep="\t", float_precision="round_trip")
cut = 0.1600802241730675
local = 1 - 129 / 393
target = pd.read_csv(root / "source/6F_transfer.tsv", sep="\t").set_index(["k", "rep"])
s13 = pd.read_csv(root.parent / "FigureS13/source/S13G_repetitions.tsv", sep="\t")
s13 = s13[(~s13["clip"]) & (s13.design == "held_out")].set_index(
    ["k", "rep", "cohort", "method"]
)
checks = []
for (k, rep), rows in z.groupby(["k", "rep"]):
    holdout = x.iloc[rows.row.values - 1].copy()
    refs = x.drop(holdout.index)
    assert len(refs) == k * 3 and len(holdout) == 799 - 3 * k
    for name, center in holdout.groupby("cohort"):
        r = refs.loc[refs.cohort == name]
        full = x.loc[x.cohort == name]
        assert len(r) == k
        a = center.Angio26.to_numpy()
        vascular = (a > r.Angio26.median()) == (a > full.Angio26.median())
        calls = rows.loc[holdout.cohort.values == name]
        native = center.TD_native.values
        stable = (native > r.TD_native.quantile(local)) == (
            native > full.TD_native.quantile(local)
        )
        checks.append((k, rep, name, "quantile", np.mean(stable & vascular)))
        for method in ("plain", "weighted"):
            high = calls[method].values > cut
            agree = high == calls[method + "_full_high"].values
            value = np.mean(agree & vascular)
            checks.append((k, rep, name, method, value))
            if method == "plain":
                assert abs(value - target.loc[(k, rep), name]) < 1.0e-10
            prior = s13.loc[(k, rep, name, method)]
            assert abs(high.mean() - prior.prop_high) < 1.0e-10
            # The original single-score comparator uses whole-cohort weighted alignment.
            same = high == calls.weighted_full_high.values
            assert abs(same.mean() - prior.agree_full) < 1.0e-10
assert len(checks) == 1350
print(
    pd.DataFrame(checks, columns=["k", "rep", "cohort", "method", "agreement"])
    .groupby(["k", "cohort", "method"])
    .agreement.median()
)
