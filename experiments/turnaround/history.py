"""Rebuild the original launches and retain a short interval around reversal."""
import argparse
import json
from pathlib import Path

import numpy as np

from experiments.closure_ledger import vortex_focus_probe as focus
from geometrodynamics.waves.vortex_packet import K

opening = focus.opening
GRIDS = (80, 96, 112, 128)


def turn_time(n, period):
    runs = json.loads((focus.PARENT/"probe.json").read_text())["runs"]
    r = next(r for r in runs if r["n"] == n and r["replay"])
    return period*next(e["cross"][0] for e in r["events"] if e["name"] == "turn")


def capture(p, modes, n):
    trial, parent, _, (y, v), t, dt, incoming, _, _ = opening.incoming_solution(p, modes, n, True)
    m = trial.model
    scale = 2*K*modes.circle*parent["energy"]
    target = turn_time(n, modes.time)
    times, states = [], []
    for _ in range(30000):
        incoming = np.maximum(incoming, np.abs(opening.monitor(trial, y, v, scale)[2]))
        if not opening.accurate(incoming):
            raise ArithmeticError(f"failed parent {n}")
        if t >= target-.27:
            times.append(t-target)
            states.append(np.array([y, v]))
        if np.exp(m.tip[0]@y[2]) < 6 and m.tip[0]@v[2] < -5:
            return dict(times=np.array(times), states=np.array(states), turn=target,
                        t=t, y=y, v=v, err=incoming, period=modes.time, n=n)
        h = min(dt, .0025/max(.1, np.max(abs(v[:3]))))
        y, v = opening.rk4(m, y, v, h)
        t += h
    raise ArithmeticError("missing handoff")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("root", type=Path)
    args = parser.parse_args()
    args.root.mkdir(parents=True, exist_ok=True)
    p, modes = opening.setup()
    for n in GRIDS:
        data = capture(p, modes, n)
        np.savez(args.root/f"run{n}.npz", **data)
        print(n, len(data["times"]), data["t"], data["err"], flush=True)
