"""Delay scan with the #463 ports and a fixed-age comparison."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import json
from pathlib import Path

import numpy as np

from experiments.finite_width import experiment as ex
from . import background as bg
from .kernel import evolve

STARTS = np.arange(25)/10
RATE = 128*129


def optical(root, name, n, x):
    p, coord = ex.space()
    f = p["fields"](coord.ell(coord.speed*x))
    base = np.log(f["N"]/f["R"])
    if name == "static":
        values = np.zeros((8001, 2, len(x)))
    else:
        _, modes = bg.load(root, name, n)
        basis = np.cos(2*coord.speed*np.outer(np.arange(n), x))
        values = (modes.reshape(-1, n)@basis).reshape(8001, 2, len(x))
    values[:, 0] += base
    return values


def drive(frames, steps, starts=STARTS):
    t = np.arange(2*frames*steps+1)*(.0005/steps)
    result = np.zeros((len(t), 56))
    wave = ex.Pulse(128)
    scale = ex.reference()[2]/ex.Q
    for j, start in enumerate(starts):
        result[:, 2*j:2*j+2] = wave.incoming(t-start, scale)
    return result


def run(root, name, grid):
    n, cells, steps = grid
    line = ex.mesh(cells)
    mid = cells*4
    values = optical(root, name, n, line[0][mid:])
    record = evolve(line, values, abs(np.arange(len(line[0]))-mid), steps,
                    drive=drive(8000, steps))[:, :5, :len(STARTS)]
    peak = np.abs(record[:, 1]+record[:, 2]+record[:, 4]-record[:, 3]-record[:, 0]).max(axis=0)
    j = np.arange(len(STARTS))
    row = dict(name=name, n=n, peak=peak.tolist(), deadline=record[-1].T.tolist(),
               age=record[5000+100*j, :, j].tolist(), original=record[6000, :, 0].tolist())
    (root/f"ports_{name}_{n}.json").write_text(json.dumps(row, allow_nan=False))
    print(name, n, "peak", peak.max(), "first", row["original"], flush=True)


def launch(root, workers, fn=run, names=(*bg.CASES, "static")):
    with ProcessPoolExecutor(workers) as pool:
        jobs = [pool.submit(fn, root, name, grid) for grid in reversed(ex.GRIDS) for name in names]
        for j in jobs:
            j.result()


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("root", type=Path)
    parser.add_argument("--workers", type=int, default=2)
    args = parser.parse_args()
    bg.checks(args.root)
    launch(args.root, args.workers)
