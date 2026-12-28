"""Isolate the launch defect, then change just the evolution source."""
import json

import numpy as np
from scipy.integrate import DOP853

from experiments.vortex_energy import run
from .reference import space


def inspect(a, modes, phase, step, omit=None):
    state = run.initial(a, phase, omit=omit)
    errors = run.monitor(a, modes, phase)

    def rhs(t, vector):
        y, v = vector.reshape(state.shape)
        return np.stack([v, a.rhs(y, v)]).ravel()

    solver = DOP853(rhs, 0., state.ravel(), 2., max_step=step, atol=1.e-13, rtol=1.e-9)
    start = peak = errors(*state)
    when = 0.
    while solver.status == "running":
        solver.step()
        if solver.status == "failed":
            raise ArithmeticError("step failure")
        current = errors(*solver.y.reshape(state.shape))
        if current[2] > peak[2]:
            when = solver.t
        peak = np.maximum(peak, current)
    if not np.isfinite(peak).all():
        raise ArithmeticError("nonfinite diagnostic")
    return dict(phase=phase, step=step, omit=omit, reference="Fourier" if a.p.get("analytic_axis")
                else "BVP", source=a.grid.background_acc is not None, initial=start.tolist(),
                peak=peak.tolist(), momentum_time=when)


def controls():
    p, modes = run.setup()
    old = run.Galerkin(p, 128, sine=True)
    full = run.Galerkin(space(), 128, sine=True)
    off = run.Galerkin(space(), 128, sine=True)
    off.grid.background_acc = None  # Retain the full Hamiltonian on the check grid.
    for phase in (0, 1):
        for omit in (None, "momentum", "hamiltonian"):
            yield inspect(old, modes, phase, .012, omit)
        for step in (.012, .006):
            yield inspect(off, modes, phase, step)
            yield inspect(full, modes, phase, step)


if __name__ == "__main__":
    print(json.dumps(list(controls()), indent=2, allow_nan=False))
