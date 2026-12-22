"""Verify the licensed input and compare both scores with the frozen outputs."""

from pathlib import Path
import csv
import hashlib
import math
import sys

root = Path(__file__).resolve().parent
slide = root / "C3L-00004-21.h5"
expected_hash = "0077366ad25bfd9ad9d395e64ee6a45fa9f10adda85dff3feb326f84b656ce9a"
if hashlib.sha256(slide.read_bytes()).hexdigest() != expected_hash:
    raise ValueError(
        "Unexpected slide feature file. Check the official archive and member."
    )


def row(path):
    with path.open() as f:
        [result] = csv.DictReader(f, delimiter="\t")
    return result


observed = row(Path(sys.argv[1]))
expected = row(root / "expected.tsv")
if observed["patient_id"] != expected["patient_id"]:
    raise ValueError("Unexpected patient")
for key in ["HE_TD", "HE_Angio26"]:
    delta = abs(float(observed[key]) - float(expected[key]))
    print(key, observed[key], "absolute error", delta)
    if not math.isfinite(delta) or delta > 1e-6:
        raise ValueError(key)
