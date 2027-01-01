"""Run both placements on the registered grid, including negative outcomes."""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.integrate import cumulative_simpson

from geometrodynamics.bulk.closed_pulse import Grid, Launch


def evolve(launch, n, end=1.65):
    grid = Grid(n)
    y = launch.initial(grid)
    steps = int(np.ceil(4*end/grid.dx))
    dt = end/steps
    records = []
    for j in range(steps+1):
        d = grid.diagnostics(y)
        if not np.all(np.isfinite(list(d.values()))) or min(d["margin"], d["slice_margin"]) <= 0:
            raise ArithmeticError("lost regular branch")
        records.append(d)
        if d["minimum"] < -.005 or j == steps:
            break
        y = grid.step(y, dt)
    series = {k: np.array([r[k] for r in records]) for k in records[0]}
    series["time"] = dt*np.arange(len(records))
    return series


def measure(launch, n, end=1.65):
    a = evolve(launch, n, end)
    t, value, b = a["time"], a["minimum"], a["budget"]
    zeros = np.flatnonzero(value <= 0)
    first = None
    if zeros.size:
        i = zeros[0]
        first = float(np.interp(0., value[i-1:i+1][::-1], t[i-1:i+1][::-1]))
    residual = b-b[0]-cumulative_simpson(a["source"], x=t, initial=0.)
    return dict(n=n, end=float(t[-1]), first=first, minimum=float(value.min()),
                min_equator=float(a["equator"].min()), margin=float(a["margin"].min()),
                slice_margin=float(a["slice_margin"].min()),
                axis=float(a["axis"].max()), h=float(a["h"].max()),
                momentum=float(a["momentum"].max()), budget=float(abs(residual).max()),
                drift=float(abs(a["charge"]-launch.area*launch.mean).max()),
                flow=[float(f(a["flow"])) for f in (min, max)],
                convexity=float(a["convexity"].min()))


def cases():
    for m in (.8, 1.05, 1.25):
        for d in (.65, .95, 1.2):
            for sign in (1, -1):
                yield Launch(m, sign*d)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    rows = []
    for launch in cases():
        runs = [measure(launch, n) for n in (128, 256, 512)]
        print(launch, runs[-1], flush=True)
        rows.append(dict(mean=launch.mean, amplitude=launch.amplitude, runs=runs))
    args.output.write_text(json.dumps(rows, indent=2, allow_nan=False)+"\n")
