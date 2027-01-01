"""Evolve original packet neighborhoods on receding Chebyshev grids."""
import argparse
import json
from pathlib import Path

import numpy as np

from geometrodynamics.bulk.vortex_receiver import Receiver
from geometrodynamics.waves.vortex_packet import Packet
from experiments.vortex_visibility.run import emission_history, retarded
from .history import opening, GRIDS
from .mesh import Grid

HERE = Path(__file__).parent
DISTANCES = [.05, .10, .20, .40, .50, .55, .60, .75, 1.]
# Polynomial degree, initial half-width in local area clocks, steps per factor 100
CONFIG = {"base": (16, 1.25, 400), "fine": (24, 1.25, 800), "wide": (24, 1.50, 800)}


def lobatto(n):
    x = -np.cos(np.pi*np.arange(n+1)/n)
    x[n//2] = 0.
    weights = (-1.)**np.arange(n+1)
    weights[[0, -1]] *= .5
    d = (weights[None, :]/weights[:, None])/(x[:, None]-x[None, :]+np.eye(n+1))
    d -= np.diag(d.sum(axis=1))
    return x, d


class Cones:
    """Use log loss of central orbit area as the time within each patch."""

    def __init__(self, grid, model, seed, centers, variant, alpha=1.):
        self.alpha = alpha
        n, width, self.steps = CONFIG[variant]
        self.mid = n//2
        self.z, self.D = lobatto(n)
        self.eq = Receiver(model.p, 40, .48)
        self.centers = centers
        v = grid.sample(model, seed, centers)[1]
        self.h0 = -width/(v[1]+3*v[2])
        if min(self.h0) <= 0:
            raise ValueError("expected contraction")
        x = centers[:, None]+self.h0[:, None]*self.z
        self.initial = grid.sample(model, seed, x.ravel()).reshape(3, 8, *x.shape)
        self.initial[1:] *= self.h0[:, None]

    def stage(self, loss, state, monitor=False):
        y, v, d = state
        h = self.h0[:, None]*np.exp(-loss*self.alpha)
        speed = -(v[1, :, self.mid]+3*v[2, :, self.mid])
        if self.alpha*np.min(speed) < 1 or not np.isfinite(speed).all():
            raise ArithmeticError(("boundary", loss, speed))
        vx, dx = state[1:]@self.D.T
        if monitor:
            sel = slice(self.mid-1, self.mid+2)
            residual = self.eq.constraints(y, v/h, d/h, dx/h**2, vx/h**2)*h**2
            scale = (h/self.eq.p["b"])**2+v[0]**2+v[1]**2+3*v[2]**2
            errors = abs(residual/scale)[:, :, sel].max(axis=2)
            gradient = abs(y@self.D.T-d)
            gradient[4] = 0.  # potential coordinate omitted
            return self.alpha*speed, np.vstack((errors, gradient[:, :, sel].max(axis=(0, 2))))
        c = speed[:, None]
        forcing = h**2*self.eq.sources(y, v/h, d/h)
        a = self.alpha
        out = np.array([v/c-a*self.z*d, (dx+forcing)/c-a*(v+self.z*vx), vx/c-a*(d+self.z*dx)])
        out[0, 4] = 0.
        dt = h[:, 0]/speed
        return out, np.array([dt, dt*np.exp(y[0, :, self.mid])])

    def advance(self, loss, state, step):
        a, A = self.stage(loss, state)
        b, B = self.stage(loss+step/2, state+step*a/2)
        c, C = self.stage(loss+step/2, state+step*b/2)
        d, D = self.stage(loss+step, state+step*c)
        return state+step/6*(a+2*b+2*c+d), step/6*(A+2*B+2*C+D)


def measure(grid, model, seed, variant, deep=False):
    if not opening.accurate(seed["err"]):
        raise ArithmeticError("parent constraints")
    centers = np.array(([] if deep else DISTANCES)+[grid.end])
    solver = Cones(grid, model, seed, centers, variant, .88 if deep else 1.)
    start, period, turn = (float(seed[k]) for k in ("t", "period", "turn"))
    history = emission_history(model.n)
    minimum = np.full(len(centers), np.inf)
    peaks = np.zeros((3, len(centers)))
    clocks = np.zeros((2, len(centers)))
    state = solver.initial
    rows = []
    step = np.log(100.)/solver.steps
    for i in range((6 if deep else 3)*solver.steps+1):
        loss = i*step
        speed, errors = solver.stage(loss, state, True)
        minimum = np.minimum(minimum, speed)
        peaks = np.maximum(peaks, errors)
        if not np.isfinite(peaks).all() or peaks.max() >= .0001:
            raise ArithmeticError((model.n, variant, i, loss, np.unravel_index(peaks.argmax(), peaks.shape),
                                   peaks.max()))
        if i % solver.steps == 0:
            for k, x in enumerate(centers):
                y, v, d = state[:, :, k, solver.mid]
                t = start+clocks[0, k]
                lapse = np.exp(y[0])
                result = retarded(history, (t-x)/period, lapse)
                rows.append(dict(x=x, power=2*(i//solver.steps), dt=clocks[0, k],
                                 proper=clocks[1, k], lag=t-x-turn, lapse=lapse,
                                 R=np.exp(y[2]), W=np.exp(y[1]), rates=(solver.alpha*v[:3]/speed[k]).tolist(),
                                 max_errors=peaks[:, k].tolist(), min_speed=minimum[k], **result))
        if i < (6 if deep else 3)*solver.steps:
            state, advance = solver.advance(loss, state, step)
            clocks += advance
    return dict(n=model.n, variant=variant, start=start, period=period, turn=turn,
                incoming=seed["err"].tolist(), rows=rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("root", type=Path)
    parser.add_argument("--grids", type=int, nargs="+", default=GRIDS)
    parser.add_argument("--deep-only", action="store_true")
    args = parser.parse_args()
    p, modes = opening.setup()
    grid = Grid(p)
    for n in args.grids:
        m = Packet(p, n)
        with np.load(args.root/f"run{n}.npz") as data:
            seed = {k: data[k] for k in ("y", "v", "t", "turn", "period", "err")}
        for variant in (["base"] if n in (80, 112) else ["fine", "wide"]):
            for deep in ((True,) if args.deep_only else (False, True)):
                suffix = "deep" if deep else "map"
                dest = args.root/f"{suffix}_{variant}_{n}.json"
                dest.unlink(missing_ok=True)
                row = measure(grid, m, seed, variant, deep)
                dest.write_text(json.dumps(row, allow_nan=False))
                print(dest.name, row["rows"][-1], flush=True)
