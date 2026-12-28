"""Apply the #448 finite-system certificate with the Fourier source retained."""
import json

from experiments.vortex_energy import bound, run
from .reference import space


def check():
    solver = run.Galerkin(space(), 128, sine=True)
    for phase in (0, 1):
        state = run.initial(solver, phase)
        for h, steps in ((.012/64, 64), (2.**-12, 128)):
            yield dict(phase=phase, **bound.propagate(solver, state, h, steps))


if __name__ == "__main__":
    print(json.dumps(list(check()), indent=2, allow_nan=False))
