"""Reconstruct the optical histories on uniform quarters and run both launches."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import json
from pathlib import Path
import time

import numpy as np
from scipy.fft import dct

from . import history, solver

GRIDS = {384: (6144, 8), 512: (8192, 16)}
PERIOD = 2*np.pi/solver.ring.ex.space()[1].speed


def potential(modes, n):
    p, coord = solver.ring.ex.space()
    x = np.arange(n//4+1)*(PERIOD/n)
    f = p["fields"](coord.ell(x*coord.speed))
    base = solver.ring.RATE*(f["N"]/f["R"])**2
    out = np.empty((len(modes), 2, len(x)))
    for j in range(0, len(modes), 256):
        slab = modes[j:j+256]
        a = out[j:j+len(slab)]
        a[:] = .5*(dct(slab, type=1, n=len(x))+slab[:, :, :1])
        a[:, 0] = base*np.exp(2*a[:, 0])
        a[:, 1] *= 2*a[:, 0]
    return out


def run(root, name, m):
    n, order = GRIDS[m]
    src = root/f"{name}_{m}"
    row = json.loads(src.with_suffix(".json").read_text())
    modes = np.load(src.with_suffix(".npy"), mmap_mode="r")
    if modes.shape != (row["last"]+1, 2, m) or np.any(modes[0, 0]):
        raise ValueError("bad history")
    start = time.monotonic()
    v = potential(modes, n)
    init = solver.launch(PERIOD, n, v[0, 0])
    rec = solver.evolve(PERIOD, v, init, order)
    np.save(root/f"flux_{name}_{m}", rec)
    print(name, m, rec.shape, time.monotonic()-start, flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("root", type=Path)
    parser.add_argument("--workers", type=int, default=3)
    parser.add_argument("--refine", action="store_true", help="run just the refined phase pair")
    args = parser.parse_args()
    names = ("plus", "minus") if args.refine else history.bg.CASES
    with ProcessPoolExecutor(args.workers) as pool:
        jobs = [pool.submit(run, args.root, name, n) for name in names for n in GRIDS]
        for job in jobs:
            job.result()
