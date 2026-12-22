from pathlib import Path
import pandas as pd
import numpy as np
import sys

r = Path("results")
t = Path("reproduce/TableS4/source")
for i, title, cols in [
    ("A", "relapse", [1, 2, 7, 8, 9, 10]),
    ("B", "concordance", list(range(2, 9))),
    ("C", "joint_risks", list(range(3, 8))),
    ("D", "transfer", list(range(11))),
]:
    a = pd.read_csv(r / ("S4" + i + ".tsv"), sep="\t")
    ref = pd.read_csv(t / (i.lower() + "_" + title + ".tsv"), sep="\t")
    if i == "A":
        a = a.iloc[::-1]
        assert (a.iloc[0, 3:5].values == ref.iloc[0, 3:5].to_numpy(int)).all()
        assert a.iloc[0, 1] - a.iloc[0, 3] == int(ref.iloc[0, 5]) and a.iloc[
            0, 2
        ] - a.iloc[0, 4] == int(ref.iloc[0, 6])
        a = a.iloc[:, [1, 2, 5, 6, 7, 8]]
    elif i == "B":
        a = a.iloc[:, 1:]
    elif i == "C":
        a = a.iloc[:, 3:]
    v = ref.iloc[:, cols].to_numpy(float)
    assert np.allclose(a.to_numpy(float), v, rtol=1e-10, atol=1e-15)
    print(i, v.shape, "maximum absolute error", np.abs(v - a.to_numpy(float)).max())
