"""Radial characteristic screening of two projected axis entries."""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp

from experiments.turnaround.history import opening
from geometrodynamics.bulk.lovelock_core import Core, LABELS

HERE = Path(__file__).resolve().parent
SOURCE = HERE.parent/"closure_ledger/runs/20261227_vortex_continuation_probe/probe.json"
LIMIT = np.log(1e8)
FLOOR = .01


def cases():
    data = [row["data"] for row in json.loads(SOURCE.read_text())["local"]]
    lengths = [float(d["T"])*float(d["positions"][0][0]) for d in data]
    for d, length in zip(data, lengths, strict=True):
        small = 1e-6*(min(lengths)/length)**2
        for coupling in dict.fromkeys((0., 1e-4, -1e-4, 1e-6, -1e-6, small, -small)):
            yield d, coupling


def run(model, initial, fine):
    def stop(t, state):
        return min(min(model.geometry(state)[0])-FLOOR, -state[3])

    stop.terminal = True
    if stop(0, initial) <= 0:
        raise ValueError("invalid start")
    result = solve_ivp(model.rhs, (0., LIMIT), initial, method="DOP853",
                       events=stop, rtol=1e-11 if fine else 1e-9, atol=1e-24,
                       max_step=.02 if fine else .05)
    if not result.success:
        raise ValueError(result.message)
    geom = [model.geometry(z) for z in result.y.T]
    factors = np.array([g[0] for g in geom])
    curve, null, defect, u, v = np.array([g[1:] for g in geom]).T
    speeds = factors[:, 4:]/factors[:, 1:4]
    w, r, a, b = result.y[:4]
    if (not np.all(np.isfinite(speeds)) or factors.min() < FLOOR-1e-7
            or max(abs(defect)) >= 1e-6 or max(abs(result.t+2*w+3*r)) > 1e-7):
        raise ValueError("invalid history")
    event = "volume"
    if result.status:
        event = "turn" if abs(b[-1]) < 1e-8 else LABELS[factors[-1].argmin()]
    return dict(stop=event, steps=len(r)-1, clock=result.t[-1], radius=np.exp(r[-1]),
                scalar_rate=initial[7], rate=b[-1], acceleration=v[-1],
                min_null=min(null), last_null=null[-1], curvature=curve[-1],
                strength=abs(model.alpha)*np.sqrt(curve[-1]), max_error=max(abs(defect)),
                min_factors=factors.min(axis=0).tolist(), last_factors=factors[-1].tolist(),
                min_c2=speeds.min(axis=0).tolist(), max_c2=speeds.max(axis=0).tolist(),
                last_c2=speeds[-1].tolist())


def measure():
    p, _ = opening.setup()
    rows = []
    for entry, alpha in cases():
        model, z = Core.project(p, entry, alpha)
        row = dict(grid=entry["grid"], alpha=alpha, length=model.length,
                   base=run(model, z, False), fine=run(model, z, True))
        rows.append(row)
        print(row["grid"], alpha, row["fine"], flush=True)
    return rows


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    args.out.write_text(json.dumps(measure(), indent=2, allow_nan=False)+"\n")
