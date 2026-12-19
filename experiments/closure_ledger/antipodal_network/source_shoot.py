"""Local continuation for the source-only two-time problem.

Use a first bank phase as continuation parameter, allowing the pole ratio
to move. An inverse interpolation step then recovers both phases for a
specified ratio. Impulse targets never enter the square solve.
"""

import argparse
import itertools
from pathlib import Path

import numpy as np

from . import source_only as so


def residual(x, grids, ratio, *, prescribed=False):
    z = so.extrapolate(x, grids, ratio)
    if prescribed:
        # Use both momenta for the least-squares fit, even though one is
        # redundant at exact field closure.
        return z[: so.M + 4]
    return so.square(z)


def correct(guess, evaluate, *, jac=None, tol=1e-10, iterations=24):
    """Local Newton/Broyden corrector, also for overdetermined trials.

    A cold start evaluates one shot per column. Reuse the returned matrix
    along the branch. Do not silently promote a stalled local fit to a root.
    """
    x = np.array(guess, dtype=float)
    z = evaluate(x)
    if jac is None:
        step = 2e-7
        jac = np.column_stack(
            [(evaluate(x + v) - z) / step for v in step * np.eye(len(x))]
        )
    else:
        jac = jac.copy()
    for _ in range(iterations):
        if np.linalg.norm(z) < tol:
            return x, jac
        v = np.linalg.lstsq(jac, -z, rcond=1e-11)[0]
        if np.linalg.norm(v) < 1e-14:
            break
        updated = evaluate(x + v)
        so.shoot.secant(jac, v, updated - z)
        if np.linalg.norm(updated) < max(2 * np.linalg.norm(z), 1e-6):
            x, z = x + v, updated
    raise RuntimeError(f"local residual {np.linalg.norm(z):.4g}")


def continuation_point(seed, phase, grids=so.GRIDS, jac=None):
    """Hold only phase 1 fixed. Scale the pole shift in thousandths."""

    def unpack(v):
        return np.r_[v[: so.M], phase, v[-2], 4.0 + v[-1] * 0.001]

    def objective(v):
        sample = unpack(v)
        return residual(sample[:-1], grids, sample[-1])

    v = np.r_[seed[: so.M], seed[-2], (seed[-1] - 4.0) * 1000]
    root, jac = correct(v, objective, jac=jac)
    return unpack(root), jac


def seeds(folder=so.OUT, ratio=so.RATIO):
    samples = np.loadtxt(folder / "continuation.csv", delimiter=",").T
    for a, b in itertools.pairwise(samples):
        if (a[-1] - ratio) * (b[-1] - ratio) < 0:
            yield so.interpolate(samples, ratio, (a[-3], b[-3]))


def last_secant(folder, ratio):
    """Replay the final inverse steps from two pre-root iterates per branch."""
    data = np.loadtxt(folder / "corrections.csv", delimiter=",").T
    for a, b in data.reshape(2, 2, -1):
        yield b[:-1] + (b[:-1] - a[:-1]) * ((ratio - b[-1]) / (b[-1] - a[-1]))


def solve(folder, ratio, grids=so.GRIDS, *, restart=True):
    """Local inverse continuation from the independently saved branch points."""
    if restart and ratio == so.RATIO:
        guesses = last_secant(folder, ratio)
    else:
        guesses = seeds(folder, ratio)
    for x in guesses:
        # Lock the ratio while correcting all field variables and both phases.
        def objective(v):
            return residual(v, grids, ratio)

        if np.linalg.norm(objective(x)) < 1e-9:
            yield x
            continue
        root, _ = correct(x, objective)
        yield root


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("--ratio", type=float, default=so.RATIO)
    parser.add_argument(
        "--cold",
        action="store_true",
        help="rebuild the full numerical Jacobian from branch seeds (slow)",
    )
    args = parser.parse_args()
    solutions = list(solve(so.OUT, args.ratio, restart=not args.cold))
    if not solutions:
        raise SystemExit("no bracket in the supplied local branch")
    np.savetxt(args.output, np.array(solutions).T, delimiter=",", fmt="%.17g")
