"""Exploratory: a narrow range of the first flux in which I see no change grow that BAM's rule allows.

The review of pull request 430 found it. The other two exploratory probes stepped over it, and it needs no new field.
This is not registered and gives no verdict. Registered test: second_flux_probe.py. Results: docs/second_flux.md.

Among the changes with k = m = 0 that are even two are slow. The sum S and the product D of their squared rates change
smoothly with Q = q^2 / b^4. Neither grows if S < 0, D > 0 and S^2 >= 4 D. The range begins where S^2 = 4 D and ends
where D = 0. At D = 0 there is a neighbouring space at rest with the same two fluxes and the same constants. So this end
also follows from spaces at rest alone, without any equation for changes.

The review also found that P4 of the registered test looks only at the real part of the rate. ``whole_change`` is a
stricter form of it. The registered probe itself stays as it was.

    OPENBLAS_NUM_THREADS=1 python -m experiments.closure_ledger.second_flux_window_probe
"""

from __future__ import annotations

import functools
import json
import math
import os
from concurrent.futures import ProcessPoolExecutor
from datetime import datetime, timezone

import numpy as np
from numpy.polynomial import Chebyshev
from scipy.optimize import brentq

from experiments.closure_ledger import second_flux_probe as registered
from experiments.closure_ledger.second_flux_probe import DEGREES, HERE, MIRRORS, TURNS, WAYS, pair
from experiments.closure_ledger.second_flux_vortex_probe import radial_changes
from geometrodynamics.bulk import closed_shapes, two_flux_space

RADII = (0.05, 0.07, 0.1, 0.13, 0.15, 0.2, 0.25, 0.3, 0.35, 0.4, 0.45, 0.5, 0.6)
TURNING = (0.05, 0.1, 0.2, 0.35)                                          # neck radii for the check with spaces at rest
NEXT = TURNING[1:]                                                        # and for the search of another one nearby
REVIEW = ((0.1, 0.5454), (0.1, 0.5455), (0.1, 0.5456), (0.05, 0.537131394), (0.13, 0.55151), (0.2, 0.566510402))
INSIDE = (0.1, 0.5455)                                                    # b and Q for the search in all shapes
SLOWEST, REACH = 0.001, 12.0                                              # ten times slower than in the registered test
FINE = {"first": {"gauge": 1.0, "points": 40}, "second": {"gauge": 3.0, "points": 50}}
RANGE = (0.531, 0.62)                                                     # of Q, where D changes its sign
SCAN = (0.1, tuple(round(0.2 + 0.01 * i, 2) for i in range(76)))          # b, and Q for the search of other ranges


@functools.lru_cache(8)
def space(b: float, flux: float) -> dict:
    return two_flux_space.static_space(b, flux)


def two_slow(b: float, flux: float, way: str, count: int = 2) -> np.ndarray:
    """The two slow squared rates over b^2, the larger one first. Two other values are always zero."""
    part, = (p for p in closed_shapes.sector(0, 0) if p["size"] > 3)
    values = closed_shapes.modes(part, space(b, flux), 0, 1, **FINE[way])
    slow = values[np.argsort(np.abs(values))][2:2 + count] / b ** 2
    return slow[np.argsort(-slow.real)]


def product(b: float, flux: float) -> float:
    return float(np.prod(two_slow(b, flux, "first")).real)


def window(b: float) -> dict:
    """Both ends of the range, from S and D as smooth functions of Q. ``begin`` is None if there is no such range."""
    middle = brentq(lambda flux: product(b, flux), *RANGE, xtol=1e-5)
    half = min(max(0.15 * b * b, 5e-4), 4e-3)
    places, out = middle + half * np.cos(np.pi * (np.arange(8) + 0.5) / 8), {}
    for way in FINE:
        pairs = np.array([two_slow(b, flux, way) for flux in places])
        S, D = (Chebyshev.fit(places, y.real, 6, domain=[middle - half, middle + half])
                for y in (pairs.sum(1), pairs.prod(1)))
        end = min((z.real for z in D.roots() if abs(z.imag) < 1e-9), key=lambda z: abs(z - middle))
        meet = [z.real for z in (S * S - 4 * D).roots() if abs(z.imag) < 1e-6 and middle - half < z.real < end]
        begin = max(meet, default=None) if S(end) < 0 else None
        out[way] = {"begin": None if begin is None else float(begin), "end": float(end), "sum_at_end": float(S(end))}
    begin, end = (out["first"][x] for x in ("begin", "end"))
    if begin is not None:
        out["inside"] = rates(b, (begin + end) / 2)
    if b in NEXT:
        out["next"] = next_space(b, begin, end)
    return out


def rates(b: float, flux: float) -> dict:
    """The two slow squared rates in three ways. The third one is the separate derivation in another gauge."""
    p = space(b, flux)
    third = radial_changes(lambda l: two_flux_space.fields(p, np.maximum(l, 1e-5 * b)), b, p["end"])
    third = third[(np.abs(third) > 1e-7) & (np.abs(third) < 5 * b * b)]
    slow = closed_shapes.what_moves(p, points=40, slowest=5 * b * b)
    return {"flux": flux, **{way: [pair(z * b * b) for z in two_slow(b, flux, way)] for way in FINE},
            "third": [pair(z) for z in third[np.argsort(-third.real)]],
            "circle": [pair(x["circle"]) for x in slow], "neck": [pair(x["neck"]) for x in slow]}


def fastest(b: float, flux: float) -> float:
    """The fastest growth over b among the three slowest changes"""
    return float(np.sqrt(two_slow(b, flux, "first", 3).astype(complex)).real.max())


def scale_free(b: float, flux: float) -> np.ndarray:
    """The strength of the wound field, both fluxes, and the circle at the equator, in units that Lambda gives"""
    p = two_flux_space.static_space(b, flux)
    return np.array([p["wound"], b * b * math.sqrt(flux) * p["Lambda"], b * math.sqrt(p["Lambda"] / p["second"]),
                     p["circle"] * math.sqrt(p["Lambda"])])


def along(b: float, flux: float, exact: bool = True) -> np.ndarray:
    """d ln / dQ of both fluxes and of the circle, from one space at rest to the next with the same action"""
    steps, weights = ((1, 2), (2 / 3, -1 / 12)) if exact else ((1,), (1 / 2,))
    by_b, by_flux = (sum(w * (scale_free(b + n * i, flux + n * j) - scale_free(b - n * i, flux - n * j))
                         for n, w in zip(steps, weights)) / (i + j) for i, j in ((4e-4 * b, 0), (0, 1e-3)))
    return ((by_flux - by_b * by_flux[0] / by_b[0]) / scale_free(b, flux))[1:]


def turning(b: float) -> dict:
    """Where both fluxes turn round along these spaces, as Q for each of them. ``circle`` is its d ln / dQ there."""
    near = brentq(lambda flux: along(b, flux, False)[0], *RANGE, xtol=1e-3)
    places = near + 1e-3 * np.array([-3, -1, 1, 3])
    first, second, circle = (np.poly1d(np.polyfit(places - near, y, 3)) for y in
                             np.array([along(b, flux) for flux in places]).T)
    turns = [float(brentq(y, -3e-3, 3e-3)) for y in (first, second)]
    return {"flux": [near + x for x in turns], "circle": float(circle(turns[0]))}


def next_space(b: float, begin: float, end: float) -> dict:
    """The other space at rest with the action and the first flux of that at ``begin``. It lies beyond ``end``.

    ``changed`` compares both fluxes and its circle with those at ``begin``, in units that Lambda gives, and
    ``changed_at_the_end`` does so for the space at ``end``.
    """
    here = scale_free(b, begin)

    def at(flux):
        radius = brentq(lambda y: scale_free(y, flux)[0] - here[0], 0.9 * b, 1.1 * b, xtol=1e-13)
        return radius, scale_free(radius, flux)

    far = end - begin
    flux = brentq(lambda x: at(x)[1][1] - here[1], end + 0.5 * far, end + 1.6 * far, xtol=1e-9)
    radius, there = at(flux)
    return {"b": radius, "flux": flux, "changed": (there / here - 1)[1:].tolist(),
            "changed_at_the_end": (at(end)[1] / here - 1)[1:].tolist(),
            "rate2": [pair(z) for z in two_slow(radius, flux, "first")]}


def shapes(k: int, m: int, mirror: int, way: str) -> dict:
    out = closed_shapes.growing(space(*INSIDE), k, m, mirror, least=SLOWEST, reach=REACH, **WAYS[way])
    return {"grow": [[two_J, *pair(q)] for two_J, q in out["shapes"]], "false": out["false"],
            "unmatched": out["unmatched"]}


def no_firmness(far: float) -> float:
    """The Q for which one neck in flat space does not hold the circle at all, m = 0. ``far`` is where it is read."""
    before, two_flux_space.FAR = two_flux_space.FAR, far
    try:
        return float(brentq(lambda flux: two_flux_space.two_numbers(flux)["firmness"], 0.532, 0.534, xtol=1e-9))
    finally:
        two_flux_space.FAR = before


def again(name: str, way: str = "") -> dict:
    """The registered numbers for P4, calculated once more"""
    return registered.shapes(name, 0, 0, 1, way) if way else registered.rest(*registered.NECKS[name])


def whole_change(done: dict) -> list:
    """Not registered: P4 once more, with the whole rate. ``done`` has the form of the registered run.

    P4 compares only the real part of the rate, and G4 only compares both ways. So a change that grows and also
    oscillates could pass. Here the whole rate has to be the positive root of the slow squared rate, in both ways. And
    the circle and the neck have to change without a phase.
    """
    checks = []
    for name in registered.NECKS:
        rate, phase = {}, []
        for slow in (done["rest", name].get("slow") or [])[:1]:
            wish = math.sqrt(slow["rate2"][0]) if slow["rate2"][0] > 0 else math.nan
            rate = {way: [abs(complex(*q[1:]) / wish - 1) for q in done["shapes", name, "0", "0", "1", way]["grow"]]
                    for way in WAYS}
            phase = [abs(slow[x][1]) / (abs(complex(*slow[x])) or 1) for x in ("rate2", "circle", "neck")]
        checks.append({"name": f"{name}_grows_without_oscillation", "value": {"rate": rate, "phase": phase},
                       "pass": bool(rate and all(len(x) == 1 and x[0] <= 1e-3 for x in rate.values())
                                    and all(x <= 1e-6 for x in phase))})
    return checks


def call(job):
    name, arguments = job
    return globals()[name](*arguments)


def jobs() -> dict:
    work = {("window", str(b)): ("window", (b,)) for b in sorted(RADII, key=lambda b: b not in NEXT)}
    work.update({("turning", str(b)): ("turning", (b,)) for b in TURNING})
    work.update({("rates", str(b), str(Q)): ("rates", (b, Q)) for b, Q in REVIEW})
    work.update({("no firmness", str(far)): ("no_firmness", (far,)) for far in (400.0, 800.0, 1600.0)})
    work.update({("scan", str(SCAN[0]), str(Q)): ("fastest", (SCAN[0], Q)) for Q in SCAN[1]})
    for name in registered.NECKS:
        work["again", "rest", name] = ("again", (name,))
        work.update({("again", "shapes", name, "0", "0", "1", way): ("again", (name, way)) for way in WAYS})
    work.update({("shapes", str(k), str(m), str(mirror), way): ("shapes", (k, m, mirror, way))
                 for k in DEGREES[::-1] for m in TURNS for mirror in MIRRORS for way in WAYS})
    return work


def run_probe() -> dict:
    work = jobs()
    with ProcessPoolExecutor(os.cpu_count()) as pool:
        done = dict(zip(work, pool.map(call, work.values())))
    return {"timestamp_utc": datetime.now(timezone.utc).isoformat(), "verdict_class": "EXPLORATORY_NO_VERDICT",
            "unmatched": sum(x["unmatched"] for name, x in done.items() if name[0] == "shapes"),
            "p4_with_the_whole_rate": whole_change({name[1:]: x for name, x in done.items() if name[0] == "again"}),
            "done": {" | ".join(name): x for name, x in done.items()}}


def main() -> int:
    result = run_probe()
    folder = HERE / "runs" / (datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ") + "_second_flux_window_probe")
    folder.mkdir(parents=True)
    (folder / "probe.json").write_text(json.dumps(result, indent=1) + "\n")
    print(result["verdict_class"], "false changes that were not found:", result["unmatched"])
    for check in result["p4_with_the_whole_rate"]:
        print("PASS" if check["pass"] else "FAIL", check["name"], check["value"])
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
