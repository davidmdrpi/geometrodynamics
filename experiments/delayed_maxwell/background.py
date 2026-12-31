"""Optical histories for both wave experiments."""
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import argparse
import json

import numpy as np

from experiments.finite_width.experiment import prepare, equal_stress, Capture, WEAK, STEPS

CASES = {"plus": (100, 1), "minus": (100, -1), "raised": (101, 1), "lower": (99, 1)}
GRIDS = (384, 512)


def gates(r):
    x, s = CASES[r["case"]]
    tr = np.asarray(r["trace"])
    return bool(r["equal"] and r["sign"] == s and r["X"] == x
                and r["n"] in GRIDS and 0 < r["reserve"] <= 1
                and abs(r["energy"]/(x*WEAK)-1) < 1e-8 and 0 <= r["flux"] < 1e-10
                and tr.shape == (1601, 6) and np.isfinite(tr).all()
                and np.allclose(tr[:, 0], np.arange(1601)/200, atol=1e-11, rtol=0)
                and 0 <= tr[:, 3:].min() and tr[:, 3:].max() < 1e-6)


def generate(root, case, n):
    x, s = CASES[case]
    a = prepare(x)
    m = Capture(a, n, damping=20)
    m.trace, m.full, m.equator = [], None, (-1.)**np.arange(n)
    m.optical = np.empty((8001, 2, n))
    m.evolve(s, np.arange(8001)/1000, STEPS[n])
    record = dict(case=case, n=n, sign=s, X=x, equal=equal_stress(m),
                  energy=a.energy, reserve=a.min_fraction, flux=abs(a.residual), trace=m.trace)
    if not gates(record):
        raise ArithmeticError(f"failed background {case} {n}")
    dest = root/f"{case}_{n}"
    np.save(dest, m.optical)
    dest.with_suffix(".json").write_text(json.dumps(record, allow_nan=False))
    print(case, n, np.max(np.array(m.trace)[:, 3:], axis=0), flush=True)


def load(root, case, n):
    path = root/f"{case}_{n}"
    row = json.loads(path.with_suffix(".json").read_text())
    data = np.load(path.with_suffix(".npy"), mmap_mode="r")
    if ((case, n) != (row["case"], row["n"]) or not gates(row)
            or data.shape != (8001, 2, n) or not np.isfinite(data).all()):
        raise ValueError("wrong or failed history")
    return row, data


def checks(root):
    out = {}
    for name in CASES:
        rows = [load(root, name, n)[0] for n in GRIDS]
        a, b = [np.array(r.pop("trace")) for r in rows]
        err = np.max(abs(a[:, 1:3]-b[:, 1:3]))
        if err >= .001:
            raise ArithmeticError("radii disagree")
        out[name] = dict(log_difference=float(err), grids=[
            dict(r, maxima=t[:, 3:].max(axis=0).tolist()) for r, t in zip(rows, (a, b))])
    return out


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("root", type=Path)
    parser.add_argument("--workers", type=int, default=2)
    args = parser.parse_args()
    args.root.mkdir(parents=True)
    with ProcessPoolExecutor(args.workers) as pool:
        jobs = [pool.submit(generate, args.root, case, n)
                for n in reversed(GRIDS) for case in CASES]
        for j in jobs:
            j.result()
    print(checks(args.root))
