"""Paired backgrounds and finite-width scattering. Run with one BLAS thread."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import json
from pathlib import Path

import numpy as np

from experiments.incoming_neck.launch import Launch, space
from experiments.neck_transmission.background import Capture, STEPS, WEAK
from experiments.neck_transmission.fan import reference
from .maxwell import Pulse, mesh, solve

Q = .99350
GRIDS = ((384, 80, 16), (512, 120, 24))
CASES = {"static": (0, 1), "plus": (100, 1), "minus": (100, -1), "raised": (101, 1)}


def prepare(x):
    return Launch(.004*np.sqrt(x*WEAK/Launch().energy))


def equal_stress(solver):
    p, m = solver.initial(1), solver.initial(-1)
    return bool(np.array_equal(p[0], m[0]) and not p[0, 7].any()
                and np.array_equal(p[1, :7], m[1, :7]) and p[1, 7].any()
                and np.array_equal(p[1, 7], -m[1, 7])
                and np.array_equal(solver.rhs(p)[1, :6], solver.rhs(m)[1, :6]))


def background(name, n, nodes):
    x, sign = CASES[name]
    curve, _, peak = reference()
    base = curve(abs(nodes))
    if not x:
        optical = np.zeros((6001, 2, len(nodes)))
        optical[:, 0] = base
        return optical, np.zeros((1201, 2)), dict(n=n, static=True)
    a = prepare(x)
    m = Capture(a, n, damping=20)
    m.trace, m.full, m.equator = [], None, (-1.)**np.arange(n)
    m.optical = np.empty((6001, 2, n))
    matched = equal_stress(m)
    if (not matched or not 0 < a.min_fraction <= 1 or abs(a.residual) >= 1e-10
            or abs(a.energy/(WEAK*x)-1) >= 1e-8):
        raise ValueError("invalid launch")
    m.evolve(sign, np.arange(6001)/1000, STEPS[n])
    tr = np.array(m.trace)
    if (tr.shape != (1201, 6) or not np.isfinite(tr).all() or tr[:, 3:].max() >= 1e-6
            or not np.allclose(tr[:, 0], np.arange(1201)/200, rtol=0, atol=1e-12)):
        raise ValueError("unresolved background")
    basis = np.cos(2*space()[1].speed*np.outer(np.arange(n), nodes))
    optical = m.optical.reshape(-1, n)@basis
    optical = optical.reshape(6001, 2, len(nodes))
    optical[:, 0] += base
    return optical, tr[:, 1:3], dict(n=n, X=x, sign=sign, matched=matched, energy=a.energy,
                                   reserve=a.min_fraction, flux=abs(a.residual),
                                   errors=tr[:, 3:].max(axis=0).tolist())


def pulses():
    curve, _, peak = reference()
    load = np.sqrt(1-(Q*np.exp(curve(.30))/peak)**2)
    return [Pulse(8), Pulse(32), Pulse(128), Pulse(128, .8), Pulse(128, .4, load)]


def run(name, grid):
    n, cells, steps = grid
    line = mesh(cells)
    optical, radii, meta = background(name, n, line[0])
    print(name, grid, "background", meta, flush=True)
    waves = solve(line, optical, pulses(), reference()[2]/Q, steps)
    return radii, dict(background=meta, cells=cells, substeps=steps, waves=waves)


def free():
    line = mesh(20)
    return solve(line, np.zeros((1201, 2, len(line[0]))), [Pulse(0)], 0., 4)[0]


def measure(name):
    with ProcessPoolExecutor(2) as pool:
        jobs = [pool.submit(run, name, grid) for grid in GRIDS]
        (a, coarse), (b, fine) = [j.result() for j in jobs]
    return dict(case=name, log_difference=float(abs(a-b).max()), coarse=coarse, fine=fine)


def emit(data):
    return json.dumps(data, allow_nan=False, separators=(",", ":"))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("case", choices=CASES)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    data = measure(args.case)
    if args.case == "static":
        data["free"] = free()
    if args.output:
        args.output.write_text(emit(data)+"\n")
    print("MEASURED", emit(data))
