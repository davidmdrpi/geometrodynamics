"""Check sensitivity of the first wave crossing to radial resolution."""
import json

from .diagnose import inspect, run, space


def refine():
    _, modes = run.setup()
    for n in (160, 192):
        a = run.Galerkin(space(), n, sine=True)
        for phase in (0, 1):
            yield dict(n=n, **inspect(a, modes, phase, .006))


if __name__ == "__main__":
    print(json.dumps(list(refine()), indent=2, allow_nan=False))
