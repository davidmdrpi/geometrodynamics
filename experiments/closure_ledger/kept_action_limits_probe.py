#!/usr/bin/env python
"""When does the neck keep the action, and when not? Exploratory: none of this was registered.

Results: docs/kept_action.md. Necks and runs are those of kept_action_probe.py. Sizes of packets are over b^3.

- ``sizes``: larger packets.
- ``unbalanced``: a part of the weight of neck and shell that nothing balances. It makes the volume faster.
- ``one_size``: an empty volume that is balanced at the size 1 only, by a cosmological constant, for some masses.
- ``surplus``: the same, if the volume's matter has 3e-5 too much energy.
- ``alone``: the packet is the first wave alone, without the detector's part.
- ``stretched``: another shape of the growing volume.
- ``shrinking``: a volume that shrinks from 2 to 1.
- ``strengths``: another strength a of the coupling between waves and detector.
- ``masses``: another mass of the vector, over the one that the last test would have tuned.
- ``later``: a large packet up to the size 3.5.
- ``falling_back``: a large packet in a volume that turns.
- ``swings``: necks whose radius swings twice as fast as the detector, with their flux.
- ``necks``: other radii and fluxes. How slowly the wave passes the detector's frequency.

    OPENBLAS_NUM_THREADS=1 python -m experiments.closure_ledger.kept_action_limits_probe
"""

from __future__ import annotations

import math

import numpy as np
from scipy.optimize import brentq

from experiments.closure_ledger.kept_action_probe import (
    FAR, LARGE, LIGHTER, MIDDLE, NECKS, PHASES, SMALL, TURN, WINDOW, design, passage)
from experiments.closure_ledger.light_beams_limits_probe import explore, save
from geometrodynamics.bulk.smooth_neck import GRAVITY
from geometrodynamics.waves.flux_exchange import MovingNeck
from geometrodynamics.waves.free_volume import FreeVolume

SIZES = (0.3, 3.0, 10.0, 30.0)
PARTS = (0.001, 0.01, 0.1, 1.0)
STRENGTHS = (0.7, 2.8)                                    # instead of sqrt(2)
MASSES = (0.6, 0.7, 0.95)                                 # instead of 0.8
BALANCED_ONCE, LATE = (0.8, 0.9, 0.95), (3.5, 6.0)        # masses and later sizes for ``one_size``
SURPLUS = 3e-5                                            # the same, with too much energy of the wound field
SWINGS = (0.15, 0.18, 0.21, 0.24)
SWING_SIZES = (0.03, 0.3, 1.0)
RADII = (0.04, 0.065, 0.09, 0.14, 0.2)
FLUXES = (0.44, 0.58, 0.72)


class OneSize(FreeVolume):
    """An empty volume that is balanced at the size 1 only, by a cosmological constant L that is the same everywhere.

    The necks draw a closed space together. FreeVolume assumes that the cosmological constant in the hole makes up for
    this at every size, and ends at the shell. Here L does it instead. A small neck in flat space has the energy
    (1 + 3 Q) b^2 / (2 kappa), as a topological star has. With this, a wound field and a circle that keeps its size,
    Einstein's constraint gives rest at the size 1 for L = 3 (1 + 3 Q) b^2 / 4. An empty volume that has left this size
    has speed^2 = (L / 6) (size - 1 / size)^2.
    """
    @property
    def everywhere(self) -> float:
        return 0.75 * (1 + 3 * self.flux) * self.b ** 2

    def total(self, state) -> float:
        return super().total(state) + 2 / (3 * GRAVITY) * self.everywhere * (state[-2] ** 2 - 1) ** 2

    def rates(self, t, state) -> np.ndarray:
        out = super().rates(t, state)
        out[-1] -= 8 / (3 * GRAVITY) * self.everywhere * state[-2] * (state[-2] ** 2 - 1)
        return out


def one_size(b: float, flux: float, action: float, phase: float, lighter: float, excess: float = 0.0) -> dict:
    """The packet is the first wave alone, because the common swing contains much of the detector for some masses."""
    s = OneSize(b, flux, detuned=lighter, excess=excess)
    size, g, slope = s.crossing()
    run = s.follow(s.start(action, phase, alone=True), 1e6, LATE[-1])
    if run.opened:
        return {"opened": True}
    first, last, there, *late = np.interp((*WINDOW, size, *LATE), run.y[-2], run.t)
    kept = [s.shares(run.sol(t)).kept / action for t in np.linspace(first, last, 161)]
    speed = s.speed(run.sol(there))
    return {"opened": False, "constant": s.everywhere, "speed_at_the_crossing": speed,
            "slowness": 2 * math.pi * g * g / (slope * speed),
            "least_kept": min(kept), "mean_kept": float(np.mean(kept)),
            "kept_later": {str(a): s.shares(run.sol(t)).kept / action for a, t in zip(LATE, late)},
            "duration": last * 2 * g / math.pi, "constraint": max(
                abs(s.total(run.sol(t))) for t in np.linspace(0, run.t[-1], 41)) / (s.frequency * action * b ** 3)}


def brief(b: float, flux: float, action: float, phase: float = 0.0, **options) -> dict:
    x = passage(b, flux, action, phase, **options)
    x.pop("history", None)
    return x


def other(b: float, flux: float, action: float, phase: float = 0.0, *, part: float = 0.0, alone: bool = False,
          inwards: bool = False) -> dict:
    """A passage with an additional weight, with the wave alone, or in a volume that shrinks from 2 to 1"""
    s = FreeVolume(b, flux, detuned=LIGHTER)
    weight = part * 6 / GRAVITY * s.neck["outer"] ** 4 / 4                  # matter that is missing where the neck is
    first, last, window, order = (2.0, 1.0, (1.1, 1.0), -1) if inwards else (1.0, WINDOW[1], WINDOW, 1)
    start = s.start(action, phase, size=first, alone=alone, weight=weight, outwards=not inwards)
    run = s.follow(start, 1e6, last)
    if run.opened:
        return {"opened": True}
    ends = np.interp(window, run.y[-2][::order], run.t[::order])
    kept = [s.shares(run.sol(t)).kept / action for t in np.linspace(*ends, 161)]
    return {"opened": False, "least_kept": min(kept), "mean_kept": float(np.mean(kept)), "most_kept": max(kept),
            "speed_at_the_start": s.speed(start)}


def swing(b: float, action: float, phase: float, exchanges: float = 14.0) -> dict:
    """The flux makes the slowest breathing of this neck twice as fast as the detector. Times over the exchange time."""
    def neck(flux):
        return MovingNeck(b, flux, waves=24, swings=8, forms=20)

    def off(flux):
        s = neck(flux)
        return math.sqrt(max(s.swing[0], 0.0)) / (2 * s.frequency) - 1

    flux = brentq(off, 0.3, 0.45, xtol=1e-6)
    s = neck(flux)
    run = s.run(s.packet(action, phase), exchanges * s.time)
    if run.status == 1:
        return {"flux": flux, "opened": True}
    times = np.linspace(0, run.t[-1], 3000)
    empty = np.array([s.actions(run.sol(t))[1] for t in times]) < 0.2 * action * b ** 3
    ends = np.flatnonzero(np.diff(np.concatenate([[False], empty, [False]]).astype(int)))
    longest = max((times[j - 1] - times[i] for i, j in zip(ends[::2], ends[1::2])), default=0.0)
    return {"flux": flux, "opened": False, "longest_time_of_the_waves_below_a_fifth": float(longest / s.time)}


def run_probe() -> dict:
    jobs = {}
    for n in NECKS:
        jobs.update({("later", *n): (brief, (*n, LARGE), {"last": FAR}),
                     ("falling_back", *n): (brief, (*n, LARGE), {"turn": TURN}),
                     ("stretched", *n): (brief, (*n, LARGE), {"shape": "stretched"}),
                     ("shrinking", *n): (other, (*n, MIDDLE), {"inwards": True})})
        for phase, angle in PHASES.items():
            jobs.update({("sizes", *n, J, phase): (brief, (*n, J, angle), {}) for J in SIZES})
            jobs.update({("alone", *n, phase): (other, (*n, MIDDLE, angle), {"alone": True})})
            jobs.update({("one_size", *n, J, m, phase): (one_size, (*n, J, angle, m), {}) for J in (SMALL, LARGE)
                         for m in BALANCED_ONCE})
            jobs.update({("surplus", *n, phase): (one_size, (*n, SMALL, angle, BALANCED_ONCE[1], SURPLUS), {})})
        jobs.update({("unbalanced", *n, part): (other, (*n, SMALL), {"part": part}) for part in PARTS})
        jobs.update({("strengths", *n, a): (brief, (*n, LARGE), {"coupling": a}) for a in STRENGTHS})
        jobs.update({("masses", *n, m): (brief, (*n, LARGE), {"lighter": m}) for m in MASSES})
    jobs.update({("swings", b, J, phase): (swing, (b, J, angle), {}) for b in SWINGS for J in SWING_SIZES
                 for phase, angle in PHASES.items()})
    jobs.update({("necks", b, flux): (design, (b, flux), {}) for b in RADII for flux in FLUXES})
    return explore(jobs)


if __name__ == "__main__":
    raise SystemExit(save(run_probe(), "kept_action_limits"))
