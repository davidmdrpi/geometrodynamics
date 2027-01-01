"""Reproduce the registered sample. No integration across a metric-map fold."""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

from experiments.core_screen.gravity import cases, opening, LIMIT
from geometrodynamics.bulk.palatini_core import Palatini

HERE = Path(__file__).resolve().parent
FLOORS = (.01, .001, .0001)
LABELS = ("density", "plane", "sphere", "hessian")
TURNS = ("plane", "sphere", "area")


def margins(model, y):
    d, m, _, _ = model.algebra(y)
    # Two negative and three positive eigenvalues on the weak branch.
    values = np.linalg.eigvalsh(m)
    return np.r_[d, min(-values[1], values[2])]


def measure(model, y, fine):
    def stop(t, z):
        return min(margins(model, z))-FLOORS[-1]

    stop.terminal = True
    sol = solve_ivp(model.rhs, (0., LIMIT), y, method="DOP853",
                    events=stop, rtol=2e-11 if fine else 2e-9, atol=1e-33,
                    max_step=.025 if fine else .06, dense_output=True)
    if not sol.success:
        raise ValueError(sol.message)

    def record(t):
        return dict(clock=t, **model.diagnostics(sol.sol(t)))

    stops = []
    for floor in FLOORS:
        if not sol.status:
            stops.append(dict(cause="volume", **record(LIMIT)))
            break
        # Bracket the first crossing in the accepted mesh.
        j = next(i for i, z in enumerate(sol.y.T) if min(margins(model, z)) <= floor+1e-12)
        t = sol.t[-1] if floor == FLOORS[-1] else brentq(
            lambda x: min(margins(model, sol.sol(x)))-floor,
            sol.t[j-1], sol.t[min(j+1, len(sol.t)-1)], xtol=1e-14)
        e = record(t)
        flag = LABELS[np.argmin(margins(model, sol.sol(t)))]
        stops.append(dict(cause=flag, **e))

    rows = [model.diagnostics(z) for z in sol.y.T]
    rates = np.array([r["rates"] for r in rows])
    turns = []
    for i, name in enumerate(TURNS):
        for j in np.flatnonzero(np.diff(np.signbit(rates[:, i]))):
            t = brentq(lambda s: record(s)["rates"][i], sol.t[j], sol.t[j+1], xtol=1e-14)
            turns.append(dict(field=name, minimum=bool(rates[j, i] < 0), **record(t)))
    checks = rows+stops+turns
    if min(min(r[k] for r in checks) for k in ("kinetic", "gradient", "det_rate")) <= 0:
        raise ValueError("loss of invertibility or matter positivity")
    if max(r["error"] for r in checks) >= 1e-6:
        raise ValueError("Hamiltonian failure")
    primary = [r for r, t in zip(rows, sol.t) if t < stops[0]["clock"]]+[stops[0]]
    return dict(initial=rows[0], scalar_rate=y[7], steps=len(rows)-1, stops=stops, turns=turns,
                max_error=max(r["error"] for r in checks),
                max_area_rate=max(r["rates"][3] for r in checks),
                primary_min_gravity=min(max(r["gravity"]) for r in primary),
                max_gravity=max(max(r["gravity"]) for r in checks),
                max_matter=max(max(abs(v) for v in r["waves"]) for r in checks),
                min_kinetic=min(r["kinetic"] for r in checks),
                min_gradient=min(r["gradient"] for r in checks),
                min_rate_det=min(r["det_rate"] for r in checks))


def run(root):
    p, _ = opening.setup()
    root.mkdir(exist_ok=True, parents=True)
    for i, (entry, eps) in enumerate(cases()):
        model, y = Palatini.project(p, entry, eps)
        data = dict(grid=entry["grid"], eps=eps, length=model.matter.length)
        for level in ("base", "fine"):
            a = data[level] = measure(model, y, level == "fine")
            print(i, level, eps, a["max_error"], [(r["cause"], r["radius"], r["d"]) for r in a["stops"]],
                  [(t["field"], t["radius"]) for t in a["turns"]], flush=True)
        (root/f"run{i}.json").write_text(json.dumps(data, allow_nan=False)+"\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("root", type=Path)
    run(parser.parse_args().root)
