"""Exploratory fixed point of the projected two-line phase map."""

import numpy as np
from scipy.optimize import brentq

from .reverse_preparation import inverse, launch, orbit, save, spring

# Approximate zero from scalar shooting. Re-evaluate both legs independently.
CANDIDATE = 1.85516656


def extrapolate(x, y):
    """Cancel the leading split-step error, unwrapping around the fine grid."""
    return y + np.angle(np.exp(1j * (y - x))) / 3


def residual(phi, n):
    """Shoot to birth, extrapolate both angles, then extrapolate the return."""
    row = orbit(0.802)
    d, _ = launch.setup()
    grids = (n, 2 * n)
    a, b = extrapolate(
        *(np.array(inverse(row, phi, k, replay=False)["pair"]) for k in grids)
    )
    result = extrapolate(
        *(
            launch.forward(
                row, True, a, k, resonator=spring(d, 4.0), relative_phase=b - a
            )["source_phase"]
            for k in grids
        )
    )
    return np.angle(np.exp(1j * (result - phi)))


def shoot():
    """Optional slower reproduction of the exploratory search near the primary."""
    phi = brentq(residual, 1.85, 1.86, args=(16384,), xtol=1e-6)
    # Local residual slope estimated in the low-resolution search.
    for n in (32768, 65536, 131072):
        phi -= residual(phi, n) / 21.2
    return phi


def continuous_map(phi, rtol=1e-10):
    row = orbit(0.802)
    d, rim = launch.setup()
    options = {
        "rtol": rtol,
        "rim": rim,
        "real_network": True,
        "resonator": spring(d, 4.0),
    }
    back = launch.reference(row, d, reflected_birth=True, source_phase=phi, **options)
    a, b = back["pair"]
    forward = launch.reference(
        row, d, expanding=True, source_phase=a, relative_phase=b - a, **options
    )
    mismatch = np.angle(np.exp(-1j * (forward["hard_phase"] + phi)))
    return {"phi": phi, "required": back, "forward": forward, "mismatch": mismatch}


def continuous_check():
    check = continuous_map(CANDIDATE)
    save("fixed_point", check)
    save("fixed_tight", continuous_map(CANDIDATE, 1e-11))
    print(check, flush=True)


def survey():
    """Sample inverse preparations across a sign period. No interpolation gate."""
    row = orbit(0.802)
    cases = []
    for i in range(16):
        phi = i * np.pi / 16
        cases.append(inverse(row, phi, 16384, replay=False))
    for key in ("omitted", "distance_squared"):
        best = min(cases, key=lambda c: c[key])
        if "refined" not in best:
            best["refined"] = inverse(row, best["phase"], 65536, replay=False)
    save("survey", cases)


if __name__ == "__main__":
    continuous_check()
    survey()
