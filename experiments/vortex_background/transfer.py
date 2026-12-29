"""Smooth launches from the Fourier slice through the inward b/2 event."""
import argparse
import json

from experiments.vortex_energy import handoff, run
from .reference import space


def transfer(phase, step=.012, n=128):
    p = space()
    old, modes = run.setup()  # Original packet energy for diagnostic normalization.
    model = run.Galerkin(p, n, sine=True)
    result, seed = run.run(model, modes, phase, step)
    if result["first_failure"] is None:
        result.update(handoff.check(p, model, seed, phase, reference=old))
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--phase", type=int, choices=(0, 1), required=True)
    parser.add_argument("--step", type=float, default=.012)
    args = parser.parse_args()
    print(json.dumps(transfer(args.phase, args.step), indent=2, allow_nan=False))
