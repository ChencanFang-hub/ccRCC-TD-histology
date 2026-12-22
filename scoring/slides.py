"""Score one or more slides per patient from native UNI2-h embeddings."""

import argparse
import csv
import hashlib
import json
from pathlib import Path

import h5py
import numpy as np
from scipy.linalg import eigh
from scipy.linalg.blas import dsyrk

RES = Path(__file__).resolve().parents[1] / "resources"
REG = json.loads((RES / "array_registry.json").read_text())
SCOPE = {"V0": 5, "V1": 4, "V2": 1, "V3": 2, "V4": 3}
ORDER = ["V2", "V3", "V4", "V1", "V0"]


def arrays(path, digest=None):
    if digest and hashlib.sha256(path.read_bytes()).hexdigest() != digest:
        raise ValueError(f"Unexpected checksum for {path.name}")
    with np.load(path, allow_pickle=False) as z:
        return dict(z)


def manifest(path):
    patients, slides = {}, set()
    with path.open(newline="", encoding="utf-8-sig") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            key, slide = row["patient_id"], row["slide_id"]
            if not key or not slide or slide in slides or not row["features"]:
                raise ValueError("Missing input or duplicate slide")
            slides.add(slide)
            patients.setdefault(key, []).append((slide, path.parent / row["features"]))
    if not patients:
        raise ValueError("Empty manifest")
    return patients


def read_slide(path):
    with h5py.File(path) as f:
        x = f["features"][:].astype(np.float32, copy=False)
    if x.ndim == 3 and x.shape[0] == 1:
        x = x[0]
    if x.ndim != 2 or x.shape[1] != 1536 or not len(x) or not np.isfinite(x).all():
        raise ValueError("Expected finite tile features of shape N by 1536")
    return x


def square_root(cov, power):
    w, u = eigh(cov, driver="evd")
    if w[-1] <= 0:
        raise ValueError("Degenerate reference covariance")
    return (u * np.maximum(w, w[-1] * 1e-9) ** power) @ u.T


def moments(slides):
    # All tiles from a patient share a total weight of one.
    n, first, second = 0, 0, 0
    for _, path in slides:
        x = read_slide(path)
        n += len(x)
        first += x.sum(0, dtype=np.float64)
        second += dsyrk(1.0, x.T, lower=1)
    return first / n, second / n


def transform(mu, lower, target):
    cov = lower + np.tril(lower, -1).T - np.outer(mu, mu)
    return dict(
        source=mu,
        target=target["center"],
        matrix=square_root(cov, -0.5) @ target["root"],
    )


def project(x, fit):
    return (x - fit["source"].astype("f")) @ fit["matrix"].astype("f") + fit[
        "target"
    ].astype("f")


class Reader:
    def __init__(self):
        self.cl = arrays(
            RES / "models/tissue_classifier_arrays_v1.npz",
            REG["classifier_array_SHA256"],
        )
        self.heads = [
            (m, arrays(RES / m["path"], m["array_SHA256"])) for m in REG["models"]
        ]
        if len({(m["fold"], m["seed"]) for m, _ in self.heads}) != 15:
            raise ValueError("Expected 15 distinct ridge models")

    def tissue(self, x):
        c = self.cl
        centers = c["centers"]
        labs = []
        for start in range(0, len(x), 8192):
            a = x[start : start + 8192]
            norm = np.linalg.norm(a, axis=1, keepdims=True)
            z = (a / np.where(norm > 0, norm, 1) - c["pca_mean"]) @ c[
                "pca_components"
            ].T
            idx = np.argmin((centers**2).sum(1) - 2 * z @ centers.T, axis=1)
            labs.append(c["mapping"][idx])
        return np.concatenate(labs).astype(int)

    def summarize(self, x, slide):
        labels = self.tissue(x)
        groups = self.cl["groups"][labels]
        seed = 20261105 + int(hashlib.sha256(slide.encode()).hexdigest()[:8], 16)
        rng = np.random.default_rng(seed)
        record = {"counts": np.bincount(labels, minlength=24)}
        for key, limit in SCOPE.items():
            a = x[groups < limit]
            record[key + "_n"] = len(a)
            if len(a):
                sample = a[rng.choice(len(a), min(len(a), 512), replace=False)]
                record[key] = np.vstack(
                    [
                        a.mean(0, dtype="d"),
                        a.std(0, dtype="d"),
                        np.quantile(sample, [0.1, 0.5, 0.9], axis=0),
                    ]
                ).astype("f")
        return record

    def predict(self, parts):
        counts = sum(p["counts"] for p in parts)
        fractions = counts / counts.sum()
        comp = np.r_[
            fractions,
            np.bincount(self.cl["groups"].astype(int), weights=fractions, minlength=5),
        ].astype("f")
        pooled = {}
        for k in ORDER:
            use = next(
                t
                for t in ORDER[ORDER.index(k) :]
                if t == "V0" or sum(p[t + "_n"] for p in parts) >= 200
            )
            pooled[k] = np.mean([p[use] for p in parts if use in p], axis=0)
        folds = {}
        for m, z in self.heads:
            stats = pooled[m["scope"]]
            x = (stats[0] if m["pooling"] == "mean" else stats.ravel()).copy()
            if m["composition"]:
                x = np.r_[x, comp]
            x -= z["x_mean"]
            x /= z["x_scale"]
            pred = (x[None, :] @ z["coef"].T + z["intercept"])[0]
            folds.setdefault(m["fold"], []).append(pred * z["y_scale"] + z["y_mean"])
        return np.median([np.median(v, axis=0) for v in folds.values()], axis=0)

    def score(self, slides, fit=None):
        raw, aligned = [], []
        for name, path in slides:
            x = read_slide(path)
            raw.append(self.summarize(x, name))
            if fit is not None and "matrix" in fit:
                aligned.append(self.summarize(project(x, fit), name))
        y = self.predict(raw)
        td = self.predict(aligned)[0] if aligned else y[0]
        return td, y[3]


def calibrate(reader, patients, method):
    if len(patients) < 2:
        raise ValueError("Need multiple distinct reference patients")
    raw = np.array([reader.score(v) for v in patients.values()])
    params = dict(
        angio_cut=np.median(raw[:, 1]),
        n=len(raw),
        method=method,
        td_cut=REG["td_cutoff"],
    )
    if method == "quantile":
        params["td_cut"] = np.quantile(
            raw[:, 0], REG["local_quantile"], method="linear"
        )
    else:
        first, second = 0, 0
        for slides in patients.values():
            m, v = moments(slides)
            first += m
            second += v
        params.update(
            transform(
                first / len(raw), second / len(raw), arrays(RES / "reference.npz")
            )
        )
    return params


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    sub = ap.add_subparsers(dest="action", required=True)
    fit = sub.add_parser("fit")
    fit.add_argument("--method", choices=["coral", "quantile"], default="coral")
    fit.add_argument("--n", type=int, default=50)
    score = sub.add_parser("score")
    score.add_argument("--calibration", type=Path)
    for parser in [fit, score]:
        parser.add_argument("manifest", type=Path)
        parser.add_argument("output", type=Path)
    args = ap.parse_args()
    patients = manifest(args.manifest)
    reader = Reader()
    if args.action == "fit":
        if len(patients) != args.n:
            ap.error(f"Expected {args.n} reference patients, found {len(patients)}")
        pars = calibrate(reader, patients, args.method)
        with args.output.open("xb") as f:
            np.savez_compressed(f, **pars)
        return
    pars = arrays(args.calibration) if args.calibration else None
    with args.output.open("x", newline="") as f:
        out = csv.writer(f, delimiter="\t", lineterminator="\n")
        out.writerow(
            ["patient_id", "HE_TD", "HE_Angio26"] + (["group"] if pars else [])
        )
        for key, slides in patients.items():
            td, angio = reader.score(slides, pars)
            row = [key, td, angio]
            if pars:
                t = "high" if td > pars["td_cut"] else "low"
                a = "high" if angio > pars["angio_cut"] else "low"
                row.append(f"TD-{t}/Angio26-{a}")
            out.writerow(row)


if __name__ == "__main__":
    main()
