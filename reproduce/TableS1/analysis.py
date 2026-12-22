"""Validate the data inventory against cell counts in the released atlas."""

import sys
from pathlib import Path
import pandas as pd

root = Path(__file__).resolve().parent
out = Path(sys.argv[1])
out.mkdir(exist_ok=True, parents=True)
inventory = {
    f.stem: pd.read_csv(f, sep="\t") for f in sorted((root / "source").glob("*.tsv"))
}
assert len(inventory) == 6 and sum(map(len, inventory.values())) == 104
data = pd.read_csv(
    root.parent / "Figure1/source/1B_atlas.tsv.gz",
    sep="\t",
    usecols=["cohort", "cell_type"],
)
data["tumor"] = data.cell_type.str.contains("ccRCC", na=False)
a = data.groupby("cohort").agg(cells=("tumor", "size"), tumor=("tumor", "sum"))
sc = inventory["single_cell"]
sc = sc.loc[sc.Series == "Atlas"].copy()
sc.index = sc["Accession or release"].str.split().str[0]
sc = sc.loc[a.index]
assert (a.cells == sc["Cells (n)"].astype(int)).all()
a["samples"] = sc["Samples (n)"].astype(int)
assert list(a.sum()) == [593372, 82434, 118]
a.to_csv(out / "S1_atlas.tsv", sep="\t")
print(a)
