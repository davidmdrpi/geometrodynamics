"""Exploratory follow-up. Locate the first vanishing coefficient along either axis."""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp

from geometrodynamics.bulk.lovelock_core import angular, Core, LABELS
from .gravity import cases, LIMIT, opening

NAMES = ("plane kinetic (angular)", *LABELS[1:], "sphere gradient (angular)",
         "trace gradient (angular)")


def coefficients(model, state):
    radial, _, _, _, u, v = model.geometry(state)
    other = angular(*model.planes(state), u, v, model.alpha)
    return np.r_[radial, other[-2:]]


def locate(model, z, fine):
    def stop(t, state):
        return min(coefficients(model, state))

    stop.terminal = True
    sol = solve_ivp(model.rhs, (0., LIMIT), z, method="DOP853", events=stop,
                    rtol=1e-11 if fine else 1e-9, atol=1e-24, max_step=.01 if fine else .04)
    if sol.status != 1:
        raise ValueError("no boundary")
    t, y = sol.t[-1], sol.y[:, -1]
    factors = coefficients(model, y)
    i = factors.argmin()
    direction = model.rhs(t, y)
    slope = (coefficients(model, y+1e-6*direction)[i]
             -coefficients(model, y-1e-6*direction)[i])/2e-6
    _, curve, null, error, u, v = model.geometry(y)
    return dict(event=NAMES[i], clock=t, radius=np.exp(y[1]), rate=y[3],
                acceleration=v, strength=abs(model.alpha)*np.sqrt(curve),
                factors=factors.tolist(), slope=slope, null=null, error=abs(error))


def measure():
    p, _ = opening.setup()
    rows = []
    for d, alpha in cases():
        if alpha:
            model, z = Core.project(p, d, alpha)
            rows.append(dict(grid=d["grid"], alpha=alpha,
                             base=locate(model, z, False), fine=locate(model, z, True)))
    return rows


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    args.out.write_text(json.dumps(measure(), indent=2, allow_nan=False)+"\n")
