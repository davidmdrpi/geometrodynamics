"""Replay the strong pulses. Save temporary modes for interpolation along the rays."""
import json
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
from scipy.integrate import cumulative_simpson
from scipy.interpolate import CubicSpline

from experiments.induced_null.incoming import Inward, Screen
from experiments.incoming_neck.launch import Launch
from experiments.incoming_neck.evolve import Waves
from geometrodynamics.waves.vortex_energy import change

ENERGIES = (172, 174, 175, 176, 178)
GRIDS = ((384, 4), (512, 5))
SIGNS = (1, -1)


def peak(clock, values, end=.8):
    """Maximum and total positive duration including partial edge intervals."""
    if clock[0] != 0 or clock[-1] < end:
        raise ValueError("incomplete encounter")
    f = CubicSpline(clock, values, extrapolate=False)

    def cuts(g):
        roots = g.roots(extrapolate=False)
        return np.r_[0., roots[(roots > 0) & (roots < end)], end]

    times = cuts(f.derivative())
    when = times[np.argmax(f(times))]
    edges = cuts(f)
    width = np.sum(np.diff(edges)[f((edges[:-1]+edges[1:])/2) > 0])
    return dict(peak=float(f(when)), when=float(when), duration=float(width))


def initial(X, sign):
    name = "pair+" if sign == 1 else "pair-"
    target = Launch().energy*X
    ratio = target/Inward(name, .004).energy
    return Inward(name, .004*np.sqrt(ratio)), target


class Record(Screen):
    def observe(self, state, t):
        if self.keep and t <= .9:
            self.modes.append(state.copy())
        q, v = change(state, -1)
        acc = change(self.rhs(state)[1], -1).sum(1)
        y = q.sum(1)
        c, h, _, stress = self.axis.read(y, v.sum(1), acc, -(self.k2*q).sum(1))
        errors = self.observe_constraints(state, t)
        return (np.exp(y[0]), c, h, y[2], q[1]@self.alternating, *errors, abs(h-stress))

    def observe_constraints(self, state, t):
        if round(t*1000) % 5:
            return (0., 0., 0.)
        return Waves.observe(self, state, t)[-3:]


def simulate(folder, X, sign, n, steps, dense=False):
    launch, target = initial(X, sign)
    model = Record(launch, n, False)
    model.keep, model.modes = X == 175, []
    model.alternating = (-1.)**np.arange(n)
    t = np.arange(1801)/2000 if dense else np.arange(1501 if model.keep else 901)/1000
    data = model.evolve(sign, t, steps)
    if not np.isfinite(data).all():
        raise ValueError("nonfinite evolution")
    clock = cumulative_simpson(data[:, 0], x=t, initial=0.)
    summary = peak(clock, data[:, 1])
    stop = np.searchsorted(clock, .8)+1
    if model.keep:
        np.save(folder/f"{n}_{sign}.npy", model.modes)
    row = dict(X=X, sign=sign, n=n, steps=steps, amplitude=launch.amplitude, target=target,
               energy=launch.energy, reserve=launch.min_fraction, flux_error=abs(launch.residual),
               errors=data[:stop, 5:].max(0).tolist(), all_errors=data[:, 5:].max(0).tolist(),
               H_min=float(data[:stop, 2].min()), **summary)
    if model.keep and not dense:
        row.update(tip=float(np.exp(data[-1, 3])), circle=float(data[-1, 4]-data[0, 4]),
                   history=data[::50, 3:5].tolist())
    key = folder/f"{X}_{n}_{sign}"
    np.savez(key.with_suffix(".npz"), t=t, clock=clock, C=data[:, 1], H=data[:, 2])
    key.with_suffix(".json").write_text(json.dumps(row, allow_nan=False))
    return row


def dense_pair(folder):
    """Extra sampling check. Keep RK4 dt at .00025 but halve the output spacing."""
    folder = Path(folder)
    folder.mkdir(exist_ok=True, parents=True)
    for sign in SIGNS:
        simulate(folder, 175, sign, 384, 2, dense=True)


def run(folder, workers):
    folder = Path(folder)
    folder.mkdir(exist_ok=True, parents=True)
    with ProcessPoolExecutor(workers) as pool:
        futures = [pool.submit(simulate, folder, X, sign, n, steps)
                   for X in (175, 172, 178, 174, 176) for n, steps in GRIDS for sign in SIGNS]
        for f in futures:
            row = f.result()
            print(row["X"], row["n"], row["sign"], row["peak"], row["errors"], flush=True)
