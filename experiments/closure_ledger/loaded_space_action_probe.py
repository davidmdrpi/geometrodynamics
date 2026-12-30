"""Exploratory: how much of the action stays in the packet's two swings? Nothing here was registered.

The registered tests of docs/loaded_space.md call a packet kept if the circle of the space changes by less than 0.2 in
its logarithm for 100 exchange times. That is a statement about the space. Here I follow all 20 cases again and read
the actions of the two swings that the packet started with, in units of J0, the action of the packet at rest. I also
read the vibration of the space that the packet drives most, as in loaded_space_limits_probe.py. It counts twice,
because it takes one unit from each swing, or two from one of them, for each unit of its own. This is an estimate of
the lowest order, with the shape and the frequency at rest. So its sum with the two swings need not be 1.

The two swings are those of the space at rest with the packet. If their sum falls, the action is somewhere else. This
does not say that it can never come back.

For the detector I also read which part it gets of what the packet has at that time.

It takes about 30 minutes on four cores.

    OPENBLAS_NUM_THREADS=1 python -m experiments.closure_ledger.loaded_space_action_probe
"""

from __future__ import annotations

import json
import math
import os
import re
from concurrent.futures import ProcessPoolExecutor
from datetime import datetime, timezone

import numpy as np

from experiments.closure_ledger import loaded_space_probe as first, loaded_space_vibrations_probe as second
from experiments.closure_ledger.loaded_space_limits_probe import Meter
from experiments.closure_ledger.loaded_space_long_probe import PHASES
from geometrodynamics.waves.loaded_space import Loaded, Stepper

SPAN = 2.2                                 # exchange times, as for the full detector in the registered tests

def follow(test: str, name: str, grid: int) -> dict:
    """Both matched packets on one grid. Everything is read at every time step"""
    probe, mass = (first, 1.5) if test == "first" else (second, second.SPACES[name][4])
    n, dt = (first.GRIDS if test == "first" else second.grids(name))[grid]
    with second.wave(mass):
        m = Loaded(probe.space(name), n).rest(probe.REST[name][2] * probe.SPACES[name][0] ** 3)
        read, T = Meter(m), m.packet.time
        per = 10 * math.ceil(T / dt / 10)
        y, v = [np.stack(x, -1) for x in zip(*[m.solve(m.matched(a), a)[:2] for a in PHASES])]
        s, rows, stop = Stepper(m, T / per), [], []
        for i in range(first.LONG * per + 1):
            stop.append(np.abs(m.eq[1] @ y[1]) >= first.LOST)
            rows.append([read(y[..., k], v[..., k]) for k in range(len(PHASES))])
            if np.any(stop[-1]) or i == first.LONG * per:                    # the first of the two ends both
                break
            y, v, good = s.step(y, v)
            if not good.all():
                break
    return {"points": n, "step": dt, "exchange_time": float(T), "until": (len(rows) - 1) / per,
            "vibration": float(read.speed), "takes": float(read.part),
            "packets": [numbers(x, per, read, T) for x in np.array(rows).transpose(1, 0, 2)]}


def numbers(rows: np.ndarray, per: int, read: Meter, T: float) -> dict:
    """The sum of the two swings and the detector at every step, and the vibration in windows of one exchange time"""
    slower, faster, detector, c, d = rows.T
    both, window = slower + faster, np.hanning(per + 1)
    out = {"least": float(both.min()), "most": float(both.max()), "last": float(both[-1]),
           "detector_most": float(detector.max()), "series": np.round(both[::per], 4).tolist()}
    if len(both) > SPAN * per:
        part, size = detector / both, round(SPAN * per)                   # of what the packet has left at this time
        out["detector_part_of_the_rest"] = float(
            np.lib.stride_tricks.sliding_window_view(part, size).max(axis=1).min())
        # fast ripples can cross the middle more than once, so this can be more than the number of exchanges
        out["exchanges"] = int(np.sum((part[:-1] < 0.5) & (part[1:] >= 0.5)))
        turning = (c + 1j * d) * np.exp(1j * read.speed * T / per * np.arange(len(c)))
        taken = 2 * read.unit * np.abs(np.convolve(turning, window / window.sum(), "valid")) ** 2
        mean = np.convolve(both, window / window.sum(), "valid")
        i = np.argmin(mean)
        out["when_the_mean_is_least"] = {"time": float(i / per + 0.5), "swings": float(mean[i]),
                                         "vibration": float(taken[i])}
        out["at_the_end"] = {"swings": float(mean[-1]), "vibration": float(taken[-1])}
    return out


def call(job):
    return follow(*job)


def jobs() -> list:
    """The smallest necks come first, because they take longest"""
    work = [(test, name, grid) for test, probe in (("first", first), ("second", second)) for name in probe.SPACES
            for grid in (1, 0)]
    return sorted(work, key=lambda x: (first if x[0] == "first" else second).SPACES[x[1]][0])


def run_probe() -> dict:
    work = jobs()
    with ProcessPoolExecutor(os.cpu_count()) as pool:
        done = dict(zip(work, pool.map(call, work)))
    return {"timestamp_utc": datetime.now(timezone.utc).isoformat(), "report": "docs/loaded_space.md",
            "verdict_class": "EXPLORATORY_RUNS_WITHOUT_A_VERDICT",
            "done": {" | ".join(map(str, name)): value for name, value in done.items()}}


def main() -> int:
    result = run_probe()
    now = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ")
    folder = first.HERE / "runs" / (now + "_loaded_space_action_probe")
    folder.mkdir(parents=True)
    text = re.sub(r"\[[^][{}]*\]", lambda x: " ".join(x[0].split()), json.dumps(result, indent=1))      # short lists
    (folder / "probe.json").write_text(text + "\n")
    for name, x in result["done"].items():
        print(name, round(x["until"], 1), [{k: v for k, v in p.items() if k != "series"} for p in x["packets"]])
    print(result["verdict_class"])
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
