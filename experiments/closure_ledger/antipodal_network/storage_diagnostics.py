"""Post-search single-line comparison, energy and localization checks."""

from dataclasses import replace

import numpy as np

from .reciprocal_storage import Design, basis, evolve, orbit
from .storage_probe import save


def fraction(j, w, width=0.08):
    """Parseval integral in [-width,width] divided by the full circle integral."""
    kernel = (width / np.pi) * np.sinc((j[:, None] - j[None, :]) * width / np.pi)
    return float(w @ kernel @ w / (w @ w))


def energy_margins():
    """Conservative scalar inequalities from the block bound in the report."""
    des = Design()
    a = 1 - np.cos(5.29)
    rate = a * a * 0.936 / np.hypot(2.56, a * 0.936)
    H = 904 + des.hard_shift - des.source**2 / (rate * 0.062 * 40960)
    S = 87 + des.soft_shift - des.convert**2 / H
    C = rate * (des.bright - des.mix**2 / des.store) - des.catch**2 / S
    return rate, H, S, C


def run():
    row = orbit(0.802)
    # Check a fresh one-line alternative, not just deleting the second mode
    # from the already tuned two-mode system.
    trial = evolve(row, replace(Design(), mix=0, bright=32, catch=4), steps=32768)
    localization = {}
    for name, d in [
        ("primary", Design()),
        ("wide", Design(hard_width=40, soft_width=8)),
    ]:
        j, A, B, _ = basis(d)
        localization[name] = {
            key: fraction(j, w)
            for key, w in zip(
                ("A_hard", "A_soft", "source", "catch"), (A[0], A[2], B[0], B[1])
            )
        }
    margins = energy_margins()
    save(
        "diagnostics.json",
        dict(one_line=trial, angular_fraction=localization, positivity_margins=margins),
    )


if __name__ == "__main__":
    run()
