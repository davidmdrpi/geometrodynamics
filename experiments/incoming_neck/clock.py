"""Exploratory first-encounter comparison at matched elapsed tip proper times."""
import json
from pathlib import Path

import numpy as np
from scipy.integrate import cumulative_simpson
from scipy.interpolate import CubicSpline

from .probe import FIRST, GRIDS, Launch, Waves, opposite


class Timed(Waves):
    def observe(self, state, t):
        row = super().observe(state, t)
        # The two transformed metric coordinates are S+3V and U+3V.
        s = state[0, 0].sum()-3*row[1]
        return (*row, np.exp(s))


def run():
    launch = Launch()
    grids, rows = [], []
    for n, steps in GRIDS:
        solver = Timed(launch, n)
        changes, clocks = [], []
        for sign in (1, -1):
            # Include the next output to cover the end after reparameterization.
            z = solver.evolve(sign, np.r_[FIRST, .805], steps)
            x = cumulative_simpson(z[:, -1], x=z[:, 0], initial=0.)
            clocks.append(x[:-1])
            values = np.column_stack([z[:, 1], z[:, 2]/z[:, -1]])
            changes.append(CubicSpline(x, values, extrapolate=False)(FIRST))
        a = np.array(changes)
        if not np.isfinite(a).all():
            raise ValueError("proper time interval incomplete")
        diff = a[0, 30:, 0]-a[1, 30:, 0]
        rows.append(dict(n=n, peak=max(abs(diff)), max_clock_offset=max(abs(clocks[0]-clocks[1]))))
        grids.append(a[:, 60:151])
    return dict(lapse=launch.p["lapse"], grids=rows,
                runs=[opposite(grids[1][:, :, i], grids[0][:, :, i], floor)
                      for i, floor in enumerate((1e-10, 1e-9))])


if __name__ == "__main__":
    Path(__file__).with_suffix(".json").write_text(json.dumps(run(), indent=2, allow_nan=False)+'\n')
