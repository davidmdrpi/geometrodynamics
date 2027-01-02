"""Evolve past first trapping. Compare clocks in Einstein-frame proper time."""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.integrate import cumulative_simpson
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq

from geometrodynamics.bulk.causal_release import Meridian, Placement

PEAKS = (1.54, 1.62, 1.70, 1.78)
SIZES = (384, 768, 1536)


def integral(t, v):
    return cumulative_simpson(v, x=t, initial=0.)


def evolve(launch, n, end=1.65, *, stepper=None, observer=None):
    grid = Meridian(n)
    y, data = launch.initial(grid)
    steps = int(np.ceil(end/(.375*grid.dx)))
    dt = end/steps
    # Fixed world tube bounding the common band, cubic interpolation.
    location = (np.pi/2-data["edge"])/grid.dx
    ids = int(location)+np.arange(-1, 3)
    coeff = np.array([np.prod([(location-j)/(i-j) for j in ids if i != j]) for i in ids])
    rows = []
    for i in range(steps+1):
        d = grid.flow(y, check=True)
        W, N, fx, dual = (d.pop(k) for k in ("W", "N", "grad", "dual"))
        for key, field in (("charge", y[7]), ("flux", dual)):
            dens = W*field
            d[key] = abs(grid.dx*(dens.sum()-.5*dens[-1])-data[key])
        # Outward from the band points to smaller x on the north side.
        d["outward"] = coeff@(W[ids]*y[7, ids]*fx[ids]/N[ids])
        d["lapse"] = N[-1]
        if observer is not None:
            observer(grid, data, y, W, N, fx, d)
        rows.append(d)
        if i < steps:
            y = grid.step(y, dt) if stepper is None else stepper(grid, y, dt)
    a = {k: np.array([d[k] for d in rows]) for k in rows[0]}
    if not all(np.isfinite(v).all() for v in a.values()):
        raise ArithmeticError("lost regularity")
    t = a["t"] = np.linspace(0, end, steps+1)
    tau = a["tau"] = integral(t, a["lapse"])
    a["export"] = integral(t, a["outward"])
    a["cost"] = integral(tau, a["scalar"])
    source = a["V"]-a["scalar"]-a["plane"]-a["sphere"]-a["Y"]**2
    a["budget"] = abs(a["Y"]-launch.expansion-integral(tau, source))
    return data, a


def crossings(t, y):
    spline = CubicSpline(t, y)
    return [float(brentq(spline, t[i], t[i+1]))
            for i in np.flatnonzero(np.diff(np.signbit(y)))]


def summarize(data, a):
    maxima = {k: float(max(a[k])) for k in ("h", "momentum", "axis", "charge", "flux",
                                            "budget", "excursion", "spread", "electric")}
    return dict(initial=data, errors=maxima, minimum=float(min(a["minimum"])),
                eq_min=float(min(a["theta"])), final=float(a["theta"][-1]),
                end=float(a["t"][-1]), zeros=crossings(a["t"], a["minimum"]),
                eq_zeros=crossings(a["t"], a["theta"]))


def pair(peak, n):
    dn, near = evolve(Placement(peak, True), n)
    dl, late = evolve(Placement(peak, False), n)
    row = dict(n=n, near=summarize(dn, near), late=summarize(dl, late))
    common = float(CubicSpline(near["t"], near["tau"])(dn["arrival"]))
    times = np.linspace(0., common, 151)
    def sample(a, key, tau):
        if np.max(tau) > a["tau"][-1]:
            raise ArithmeticError("time outside evolution")
        return CubicSpline(a["tau"], a[key])(tau)
    row["before"] = float(max(abs(sample(near, "theta", times)-sample(late, "theta", times))))
    if row["late"]["eq_zeros"]:
        t0 = row["late"]["eq_zeros"][0]
        tau = float(CubicSpline(late["t"], late["tau"])(t0))
        row["comparison"] = dict(tau=tau, contact=common,
                                 export=float(sample(near, "export", tau)),
                                 relief=float(sample(late, "cost", tau)-sample(near, "cost", tau)),
                                 retained=float(sample(near, "Y", tau)))
    return row


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("peak", type=float, choices=PEAKS)
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    runs = []
    for size in SIZES:
        runs.append(pair(args.peak, size))
        print(json.dumps(runs[-1], allow_nan=False), flush=True)
        args.out.write_text(json.dumps(dict(peak=args.peak, runs=runs), indent=2, allow_nan=False)+"\n")
