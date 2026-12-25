#!/usr/bin/env python
"""How far does the exchange on the smooth neck go? Exploratory: none of this was registered.

Results: docs/smooth_neck.md. Necks and packets are those of smooth_neck_probe.py. Sizes of packets are over b^3.

- ``sizes``: smaller and larger packets.
- ``raised``: large packets, for a detector whose mass is raised by this part.
- ``held_radius``: large packets again. The fields have weight, but the radius is held.
- ``repeated``: the share after T, 2T, 3T and so on.
- ``strengths``: another strength a of the coupling between waves and detector.
- ``second_wave``: a detector that is tuned to the second wave, with a packet of this wave.
- ``wrong_wave``: a packet of the second wave, for the detector that is tuned to the first.
- ``necks``: other radii and fluxes. How long the exchange takes, and how high the barrier is.
- ``pushes``: a neck without a packet is pushed out or in, with a little less and a little more energy than the barrier.
- ``shapes``: P6 again, for higher degrees and for other fluxes.

    OPENBLAS_NUM_THREADS=1 python -m experiments.closure_ledger.smooth_neck_limits_probe
"""

from __future__ import annotations

import numpy as np
from scipy.optimize import brentq

from experiments.closure_ledger.light_beams_limits_probe import explore, save
from experiments.closure_ledger.smooth_neck_probe import NECKS, PHASES, SLOWEST, SMALL
from geometrodynamics.bulk import neck_shapes, smooth_neck
from geometrodynamics.waves.flux_exchange import MovingNeck

SIZES = (0.01, 0.1, 0.3, 1.0, 3.0, 10.0, 30.0)
RAISED = (0.01, 0.02, 0.03, 0.04, 0.06)
STRENGTHS = (0.7, 1.0, 2.0, 2.8)                          # instead of sqrt(2)
RADII = (0.04, 0.065, 0.09, 0.14, 0.2)
FLUXES = (0.36, 0.44, 0.58, 0.72, 0.8)
OTHER_FLUXES = (0.36, 0.5, 0.65, 0.8)


class Held(MovingNeck):
    def rates(self, t, state):
        out = super().rates(t, state)
        out[:2 * len(self.swing)] = 0
        return out


def run(b: float, flux: float, size: float, phase: float, **options) -> dict:
    """One packet, up to T. Without a share if the neck opens before."""
    s, J = MovingNeck(b, flux, **options), size * b ** 3
    start = s.packet(size, phase)
    x = s.run(start, s.time)
    radius = np.exp(s.tip @ x.y[:len(s.swing)])
    return {"share": None if x.status == 1 else s.actions(x.y[:, -1])[0] / J, "waves": s.actions(x.y[:, -1])[1] / J,
            "calculated": s.actions(s.small_motion(start, s.time))[0] / J,
            "radius": [float(radius.min()), float(radius.max())],
            "opened_after": x.t[-1] / s.time if x.status == 1 else None, "mass": s.mass,
            "round_trips": s.time / s.round_trip}


def held_radius(b: float, flux: float, size: float, phase: float) -> float:
    s = Held(b, flux)
    return s.actions(s.run(s.packet(size, phase), s.time).y[:, -1])[0] / (size * b ** 3)


def repeated(b: float, flux: float, size: float, times: int = 8) -> list:
    s = MovingNeck(b, flux)
    x = s.run(s.packet(size), times * s.time)
    return [s.actions(x.sol(i * s.time))[0] / (size * b ** 3) for i in range(1, times + 1) if i * s.time <= x.t[-1]]


def wrong_wave(b: float, flux: float) -> float:
    """The detector's largest share up to 2T"""
    s = MovingNeck(b, flux)
    s.wave = 1
    x = s.run(s.packet(SMALL), 2 * s.time)
    return max(s.actions(x.sol(t))[0] for t in np.linspace(0, 2 * s.time, 800)) / (SMALL * b ** 3)


def neck(b: float, flux: float) -> dict:
    """The barrier is given as the size of a packet of the first wave that has this energy."""
    s = MovingNeck(b, flux)
    wider = [[radius, float(energy / s.omega[0] / b ** 3)] for radius, energy in smooth_neck.barriers(s.neck)]
    return {"calculated": s.actions(s.small_motion(s.packet(1.0), s.time))[0] / b ** 3, "mass": s.mass,
            "round_trips": s.time / s.round_trip, "waves": s.omega[:3].tolist(), "circle": s.neck["circle"],
            "wider_static_necks": wider}


def push(b: float, flux: float, part: float, sign: int, trips: int = 5) -> dict:
    """No packet. The push has ``part`` of the energy that lifts the neck to the next wider one that is static."""
    s = MovingNeck(b, flux, waves=2, forms=1)
    start, rest = np.zeros((2, s.packet(1.0).size))
    energy = part * smooth_neck.barriers(s.neck)[0][1]

    def missing(change):                                  # change of the logarithm of the radius
        start[0] = sign * change / s.tip[0]
        return s.energy(start) - s.energy(rest) - energy

    high = 0.01
    while missing(high) < 0:
        high *= 1.1
    missing(brentq(missing, high / 1.1, high))
    return {"radius": s.radius(start), "opens": s.run(start, trips * s.round_trip).status == 1}


def shapes(flux: float, k: int, turns: int) -> dict:
    """All m below ``turns`` together"""
    found = [neck_shapes.growing(flux, k, m, least=SLOWEST) for m in range(turns)]
    return {"growing": sum(len(x["shapes"]) for x in found), "coordinates": sum(len(x["coordinates"]) for x in found),
            "unmatched": sum(x["unmatched"] for x in found)}


def run_probe() -> dict:
    jobs = {}
    for n in NECKS:
        for phase, angle in PHASES.items():
            jobs.update({("sizes", *n, J, phase): (run, (*n, J, angle), {}) for J in SIZES})
            jobs.update({("raised", *n, J, part, phase): (run, (*n, J, angle), {"detuned": 1 + part})
                         for J in (1.0, 3.0) for part in RAISED})
            jobs.update({("held_radius", *n, J, phase): (held_radius, (*n, J, angle), {}) for J in (1.0, 3.0)})
            jobs.update({("strengths", *n, J, a, phase): (run, (*n, J, angle), {"coupling": a})
                         for J in (0.01, 1.0) for a in STRENGTHS})
            jobs.update({("second_wave", *n, J, phase): (run, (*n, J, angle), {"wave": 1}) for J in (0.01, 1.0)})
        jobs.update({("repeated", *n, J): (repeated, (*n, J), {}) for J in (0.01, 1.0)})
        jobs["wrong_wave", n[0], n[1]] = (wrong_wave, n, {})
    jobs.update({("pushes", *n, name, part): (push, (*n, part, sign), {}) for n in NECKS[:2]
                 for name, sign in (("out", 1), ("in", -1)) for part in (0.95, 1.05)})
    jobs.update({("necks", b, flux): (neck, (b, flux), {}) for b in RADII for flux in FLUXES})
    jobs.update({("shapes", n[1], k): (shapes, (n[1], k, 7), {}) for n in NECKS for k in range(13)})
    jobs.update({("shapes", flux, k): (shapes, (flux, k, 5), {}) for flux in OTHER_FLUXES for k in range(10)})
    return explore(jobs)


if __name__ == "__main__":
    raise SystemExit(save(run_probe(), "smooth_neck_limits"))
