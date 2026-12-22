"""Rebuild the transfer cache when licensed features are available (Figures 6F and S13G)."""

from collections import Counter
from csv import DictReader, writer
from pathlib import Path
import argparse
import sys

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scoring"))
import slides

SEEDS = {"Scotland": 20261216, "SORCE": 20262216, "Korea": 20263216}


def strata(path):
    with path.open(newline="") as f:
        rows = list(DictReader(f, delimiter="\t"))
    return {r["patient_id"]: (int(r["pT"] or 0), int(r["grade"] or 0)) for r in rows}


def reference_groups(tcga, cells, raw):
    """Collapse patient moments within pathology cells. Never export individual embeddings."""
    groups = {}
    for key, images in tcga.items():
        cell = cells[key]
        n, first, second, total = groups.get(cell, (0, 0, 0, 0))
        m, s = slides.moments(images)
        groups[cell] = n + 1, first + m, second + s, total + raw[key]
    return groups


def weighted(reference, local_counts):
    shared = {c: n for c, n in local_counts.items() if all(c) and c in reference}
    mass = sum(shared.values())
    if not mass:
        raise ValueError("No common pathology strata")
    center, lower, shift = 0, 0, 0
    for c, count in shared.items():
        n, m, s, total = reference[c]
        factor = count / n / mass
        center += factor * m
        lower += factor * s
        shift += factor * total
    cov = lower + np.tril(lower, -1).T - np.outer(center, center)
    return {"center": center, "root": slides.square_root(cov, 0.5)}, shift


def splits(keys, center):
    keys = sorted(keys)
    yield 0, len(keys), keys, keys
    for rep in range(1, 51):
        order = np.random.default_rng(SEEDS[center] + rep).permutation(len(keys))
        for k in [20, 30, 50]:
            yield rep, k, [keys[i] for i in order[:k]], [
                keys[i] for i in sorted(order[k:])
            ]


def run(site, local, local_cells, tcga_groups, output):
    model = slides.Reader()
    reference = slides.arrays(slides.RES / "reference.npz")
    scores = {i: model.score(v) for i, v in local.items()}
    with output.open("x", newline="") as f:
        write = writer(f, delimiter="\t")
        write.writerow(
            [
                "patient_id",
                "rep",
                "k",
                "shift",
                "plain",
                "weighted",
                "Angio26",
                "reference_median",
                "local_quantile",
                "TD_native",
            ]
        )
        for rep, k, fit, test in splits(local, site):
            target, expectation = weighted(
                tcga_groups, Counter(local_cells[i] for i in fit)
            )
            first, second = 0, 0
            for i in fit:
                m, s = slides.moments(local[i])
                first += m
                second += s
            transforms = [
                slides.transform(first / k, second / k, ref)
                for ref in (reference, target)
            ]
            td, angio = np.array([scores[i] for i in fit]).T
            delta = expectation - td.mean()
            cutoff = np.quantile(td, slides.REG["local_quantile"], method="linear")
            for i in test:
                aligned = [model.score(local[i], t)[0] for t in transforms]
                write.writerow(
                    [
                        i,
                        rep,
                        k,
                        scores[i][0] + delta,
                        *aligned,
                        scores[i][1],
                        np.median(angio),
                        cutoff,
                        scores[i][0],
                    ]
                )
            f.flush()


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("site", choices=SEEDS)
    for name in ("local", "tcga", "output"):
        p.add_argument(name, type=Path)
    a = p.parse_args()
    with a.tcga.open() as f:
        oof = {
            r["patient_id"]: float(r["OOF_TD"]) for r in DictReader(f, delimiter="\t")
        }
    if len(oof) != 495:
        p.error("TCGA requires 495 patients")
    groups = reference_groups(slides.manifest(a.tcga), strata(a.tcga), oof)
    run(a.site, slides.manifest(a.local), strata(a.local), groups, a.output)
