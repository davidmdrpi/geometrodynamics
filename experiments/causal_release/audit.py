"""Exploratory 8th order time replay and local energy conservation."""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.integrate import DOP853
from scipy.interpolate import CubicSpline

from .run import Placement, evolve, integral, summarize


def step8(grid, y, dt):
    """Explicit DOP853 main formula on the same fixed time grid."""
    slopes = [grid.flow(y)]
    for i in range(1, DOP853.n_stages):
        slopes.append(grid.flow(y+dt*sum(c*k for c, k in zip(DOP853.A[i, :i], slopes) if c)))
    return y+dt*sum(c*k for c, k in zip(DOP853.B, slopes) if c)


def observe(grid, data, y, W, N, fx, d):
    # Integrate proper energy over one half of the equatorial band.
    count = int(np.ceil(data["edge"]/grid.dx))+4
    last = slice(-count, None)
    sx = grid.derivatives(y[1:2])[0][0]
    u, v, p = y[5:8]
    energy = .5*W*(p*p+fx*fx)/N
    work = .5*W*u*(fx*fx-p*p)/N+sx*W*p*fx/N-v*energy
    z = grid.x[last]
    values = np.array([energy[last], work[last]])
    d["energy"], d["work"] = CubicSpline(z, values.T).integrate(z[-1]-data["edge"], z[-1])


def audit(peak, n):
    row = dict(peak=peak, n=n)
    for name in ("late", "near"):
        data, a = evolve(Placement(peak, name == "near"), n, stepper=step8, observer=observe)
        out = row[name] = summarize(data, a)
        t = a["t"]
        balance = a["energy"]-a["energy"][0]+a["export"]-integral(t, a["work"])
        out["balance"] = float(max(abs(balance)))
        out["h_time"] = float(t[np.argmax(a["h"])])
        out["initial_energy"] = float(a["energy"][0])
        if name == "late" and out["eq_zeros"]:
            tau = float(CubicSpline(t, a["tau"])(out["eq_zeros"][0]))
        elif not row["late"]["eq_zeros"]:
            continue
        out["at_control_zero"] = {k: float(CubicSpline(a["tau"], x)(tau)) for k, x in
                                  [("energy", a["energy"]), ("work", integral(t, a["work"])),
                                   ("export", a["export"]), ("cost", a["cost"]), ("Y", a["Y"])]}
    return row


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("peak", type=float)
    parser.add_argument("out", type=Path)
    parser.add_argument("--n", type=int, default=1536)
    args = parser.parse_args()
    args.out.write_text(json.dumps(audit(args.peak, args.n), indent=2, allow_nan=False)+"\n")
