"""Exploratory #457 review checks on D. Keep the registered replay separate."""
import json
from pathlib import Path

import numpy as np

from .probe import FIRST, GRIDS, Launch, comparison, diagnostics, simulate


def ranges(values):
    return [float(np.min(values)), float(np.max(values))]


def checked(z):
    if z.shape[0] != 2 or z.shape[2] != 11:
        raise ValueError("expected both phases")
    checks = diagnostics(z)
    if not checks["resolved"] or not checks["quiet"]:
        raise ValueError(f"failed control checks {checks}")
    return checks


def metric_pair(amplitude, coupled, solve):
    launch = Launch(amplitude, coupled, metric=True)
    pair = [solve(launch, n, steps, 0, False, False) for n, steps in GRIDS]
    checks = [checked(z) for z in pair]
    row = dict(k=launch.k, residual=launch.residual, withdrawal=launch.withdrawal,
               checks=checks, first=comparison(pair))
    return row, pair[-1][:, :, 1]


def return_pair(n, steps, solve):
    pos, neg = (solve(Launch(compensator=sign), n, steps, 20, False, True)
                for sign in (1, -1))
    checks = [checked(z) for z in (pos, neg)]
    if not np.array_equal(pos[:, :, 0], neg[:, :, 0]):
        raise ValueError("unaligned return times")
    np.testing.assert_allclose(pos[:, -161:, 0], np.array([FIRST, FIRST])+2*Launch().X,
                               atol=1e-12, rtol=0.)
    # Average observables, never the data that enter the nonlinear evolution.
    a, b = pos[:, -161:, 1], neg[:, -161:, 1]
    even, odd = (a+b)/2, (a-b)/2
    data = {"positive": a, "negative": b, "even": even, "odd": odd}
    row = dict(n=n, checks=checks, first_change=float(abs(pos[:, :161, 1]-neg[:, :161, 1]).max()),
               ranges={key: ranges(value[:, 60:151]) for key, value in data.items()})
    return row, pos[:, :161, 1], even


def run(solve=simulate):
    full, metric = metric_pair(.004, True, solve)
    half, _ = metric_pair(.002, True, solve)
    off, _ = metric_pair(.004, False, solve)
    coarse, _, low = return_pair(*GRIDS[0], solve)
    fine, magnetic, high = return_pair(*GRIDS[1], solve)
    report = dict(metric=full, half=half, off=off, compensation=[coarse, fine],
                  even_refinement=float(abs(high-low).max()))
    return report, (magnetic, metric, high)


if __name__ == "__main__":
    report, _ = run()
    Path(__file__).with_suffix(".json").write_text(json.dumps(report, indent=2, allow_nan=False)+'\n')
