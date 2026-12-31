"""Exploratory local refinement around the isolated first-passage switch."""
import argparse
import json
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

from .probe import STEPS, bg, direct, fan, history, read

Q = np.arange(999010, 999111)/1e6


def follow(root, n, s):
    modes = read(root, "matched", n, s)[1]
    rays = fan.trace(modes, 1 if n == min(STEPS) else 2, q=Q)
    check = None
    if n == max(STEPS):
        pair, path = direct(modes, .99906, .30, -s)
        check = dict(exit=pair, path=path)
    return rays, check


def classify(runs):
    side, t, cross, _, _, err = np.moveaxis(np.asarray(runs), -1, 0)
    if (side.shape != (2, 2, len(Q)) or not np.isfinite(runs).all()
            or np.min(err) < 0 or np.max(err) >= 1e-5):
        raise ValueError("bad refined fan")
    ok = ((side[:, 0] == -1) & (side[:, 1] == 1)
          & (cross[:, 0] > 0) & (cross[:, 0] <= t[:, 0]) & (cross[:, 1] == -1))
    good = ok.all(axis=0) & ((t > 0) & (t <= 5.995)).all(axis=(0, 1))
    good &= (abs(t[0]-t[1]) <= .002).all(axis=0)
    return good & (abs(cross[0, 0]-cross[1, 0]) <= .002)


def measure(root):
    if not history(root)["valid"]:
        raise ValueError("require complete histories")
    with ProcessPoolExecutor(4) as pool:
        tasks = [[pool.submit(follow, root, n, s) for s in bg.SIGNS] for n in STEPS]
        runs = np.array([[j.result()[0] for j in pair] for pair in tasks])
        checks = [j.result()[1] for j in tasks[-1]]
    good = classify(runs)
    i = 50
    if not good[i] or any(abs(c["exit"][0]-r[1]) >= .0001
                          for c, r in zip(checks, runs[1, :, i])):
        raise ValueError("unconfirmed central switch")
    lo, hi = i, i
    while lo and good[lo-1]:
        lo -= 1
    while hi+1 < len(Q) and good[hi+1]:
        hi += 1
    return dict(q=Q.tolist(), center=Q[i], checks=checks,
                sampled_run=[Q[lo], Q[hi], hi-lo+1], access=good.tolist(),
                peak_balance=runs[..., 5].max(), events=runs[..., :3].tolist())


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("directory", type=Path)
    root = parser.parse_args().directory
    (root/"access.json").write_text(json.dumps(measure(root), indent=2, allow_nan=False)+"\n")
