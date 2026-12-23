#!/usr/bin/env python
"""Can charges that move by themselves work the flux detector, and who pays for the energy?

Protocol: docs/charge_clock_prereg.md (P1-P7, gates G1-G4).
Results: docs/charge_clock.md.

    OPENBLAS_NUM_THREADS=1 python -m experiments.closure_ledger.charge_clock_probe
"""

from __future__ import annotations

import json
import math
import os
from concurrent.futures import ProcessPoolExecutor
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
from scipy.interpolate import CubicSpline

from geometrodynamics.waves import charge_clock as cc
from geometrodynamics.waves.antipodal_complex_structure import handle_geometry, handle_spectrum

HERE = Path(__file__).resolve().parent
ANGLES = (0.08, 0.1, 0.12)
PHASES = (0.0, math.pi / 2)
SMALL, REFERENCE = 0.03, 1.0                          # packet action over b^3, in units of 1 / g^2
SIZES = (SMALL, 0.3, REFERENCE, 3.0, 10.0)
FINER = {"half_step": {"dt": 0.0025}, "twice_the_shells": {"shells": 200}, "bisected_mesh": {"refine": 2}}


def simulate(a: float, size: float = 0.0, phase: float = 0.0, *, gamma=100.0, margin: float = 2.0,
             refine: int = 1, length: float = 1.0, **options) -> dict:
    """One run over ``length`` times the calculated number of contacts."""
    p = cc.plan(a, gamma=gamma, margin=margin, refine=refine)
    run = cc.evolve(p, size * p["b"] ** 3, phase, round(length * p["contacts"]), **options)
    del run["system"]
    return run


def grid_shares(a: float, size: float, phase: float = 0.0, cells_per_b: int = 16) -> dict:
    """Light-like clouds again with other numerics: phi(s, t) on a uniform grid, leapfrog, no modes.

    Undeformed light-like clouds have a closed-form flux. The modes enter only through the initial field.
    """
    p = cc.plan(a, gamma=None)
    b, L, mouth = p["b"], p["L"], handle_geometry(a)[1]
    n = 2 * round(L * cells_per_b / b)
    h = 2 * L / n
    s = (np.arange(n) - n // 2) * h                                     # periodic, starts at the equator

    def cubed(x):
        x = np.abs(x)
        return np.where(x < mouth, np.hypot(x, b), np.sin(np.minimum(a + np.maximum(x - mouth, 0), math.pi / 2))) ** 3
    here, link = cubed(s), cubed(s + h / 2) / h ** 2
    right, left, sign = link / here, np.roll(link, 1) / here, np.sign(s)
    sign[0] = 0
    potential = right + left + np.where(np.abs(s) < mouth, 0.0, 2.25)
    omega, m = p["odd"][0][:len(p["v"])], len(p["v"])
    nodes = np.r_[0, p["s"], L]
    shape = CubicSpline(nodes, np.vstack([np.zeros(m), p["odd"][1][:, :m], np.zeros(m)]))(np.abs(s)) * sign[:, None]
    z = math.sqrt(size * b ** 3) * p["v"] * np.exp(1j * phase + 1j * omega * L)
    phi, velocity = shape @ (np.sqrt(2 / omega) * z.real), shape @ (np.sqrt(2 * omega) * z.imag)
    contacts = round(p["contacts"])
    per_contact = math.ceil(2 * L / (0.9 * h))
    dt = 2 * L / per_contact
    spring = p["frequency"] ** 2 / p["loop"]
    Pi = theta = 0.0
    shares = []

    def force(t):
        flux = Pi + sign * cc.passing_flux(p, np.abs(s), (t + L) % (2 * L) - L)
        emf = flux * np.exp(-phi) / here
        f = right * np.roll(phi, -1) + left * np.roll(phi, 1) - potential * phi + flux * emf / here / 2
        return f, h * float(np.sum(emf))
    f, g = force(-L)
    velocity, theta = velocity + dt / 2 * f, theta + dt / 2 * g
    for count in range(1, contacts * per_contact + 1):
        phi = phi + dt * velocity
        Pi -= dt * spring * theta
        f, g = force(-L + count * dt)
        if count % per_contact == 0:
            shares.append((p["loop"] * Pi ** 2 + spring * (theta + dt / 2 * g) ** 2) / 2
                          / p["frequency"] / (size * b ** 3))
        velocity, theta = velocity + dt * f, theta + dt * g
    return {"share": np.array(shares)}


def call(job):
    function, arguments, options = job
    return {"simulate": simulate, "grid": grid_shares}[function](*arguments, **options)


def jobs(angles, grid_angle: float) -> dict:
    """Every run of the protocol. The refinements use the smallest angle, the grid ``grid_angle``."""
    out = {}
    for a in angles:
        out["empty", a] = ("simulate", (a,), {})
        out["half_power", a] = ("simulate", (a,), {"margin": 0.5})
        for phase in PHASES:
            for size in SIZES:
                out["packet", a, size, phase] = ("simulate", (a, size, phase), {"length": 1.1})
            out["slow", a, phase] = ("simulate", (a, SMALL, phase), {"gamma": 5.0, "margin": 20.0})
            out["out_of_step", a, phase] = ("simulate", (a, SMALL, phase), {"delay": math.pi / 2})
            out["light_like", a, phase] = ("simulate", (a, SMALL, phase), {"gamma": None, "length": 2.0})
            # Energies are compared at the calculated number of contacts, so this run must end there.
            out["budget", a, phase] = ("simulate", (a, REFERENCE, phase), {})
    for name, change in FINER.items():
        for size in (SMALL, REFERENCE):
            out["finer", name, size] = ("simulate", (min(angles), size), change)
    out["grid"] = ("grid", (grid_angle, REFERENCE), {})
    out["grid_partner"] = ("simulate", (grid_angle, REFERENCE), {"gamma": None})
    return out


def run_probe(angles=ANGLES, grid_angle: float = 0.12) -> dict:
    work = jobs(angles, grid_angle)
    order = sorted(work, key=lambda k: (k != "grid", work[k][1][0]))     # longest first
    with ProcessPoolExecutor(os.cpu_count()) as pool:
        done = dict(zip(order, pool.map(call, [work[k] for k in order])))
    plans = {a: cc.plan(a) for a in angles}

    def mean(*key):
        """Average over the two phases, up to the contact that both runs reached."""
        rows = [done[(*key, phase)] for phase in PHASES]
        reached = min(len(r["share"]) for r in rows)
        return {name: np.mean([r[name][:reached] for r in rows], axis=0) for name in ("share", "lost")}
    summary = {}
    for a, p in plans.items():
        last, b = round(p["contacts"]) - 1, p["b"]
        small, light = mean("packet", a, SMALL), mean("light_like", a)
        sizes = {}
        for size in SIZES:
            seen, known = mean("packet", a, size)["share"], cc.calculated_shares(p, size * b ** 3, round(1.1 * p["contacts"]))
            sizes[str(size)] = {"best_share": float(seen.max()), "at_contact": int(seen.argmax()) + 1,
                                "calculated": float(known.max()), "calculated_contact": int(known.argmax()) + 1}
        empty = done["empty", a]

        def change(run, name):
            return run["last"][name] - run["first"][name]
        budget = {name: float(np.mean([change(done["budget", a, phase], name) for phase in PHASES])
                              - change(empty, name)) for name in empty["last"]}
        gain, final = budget["detector"], mean("budget", a)
        summary[str(a)] = {
            "b": b, "contacts": p["contacts"], "angle_per_contact": p["angle"], "frequency": p["frequency"],
            "round_trip_minus_pi": p["period"] - math.pi, "energy_per_charge": p["energy_per_charge"],
            "share_at_calculated_contact": float(small["share"][last]), "lost_there": float(small["lost"][last]),
            "calculated_share_there": float(cc.calculated_shares(p, SMALL * b ** 3, last + 1)[last]),
            "sizes": sizes, "share_by_contact": small["share"].tolist(),
            "budget": {**{f"{name}_over_gain": x / gain for name, x in budget.items()}, "gain": gain,
                       "share": float(final["share"][last]), "lost": float(final["lost"][last]),
                       "predicted_clouds_over_gain": float(p["v"] ** 2 @ p["odd"][0][:len(p["v"])] / p["frequency"] - 1),
                       "clouds_at_start_over_gain": empty["first"]["clouds"] / gain},
            "empty_energy_error": empty["last"]["total"] / empty["first"]["total"] - 1,
            "half_power_stops_at": done["half_power", a]["stopped"], "half_power_predicted": p["contacts"] / 2,
            "slow_best_share": float(mean("slow", a)["share"].max()),
            "out_of_step_best_share": float(mean("out_of_step", a)["share"].max()),
            "light_like_share": float(light["share"][last]), "after_twice_the_contacts": float(light["share"][-1])}
    rows = list(summary.values())

    g1 = 0.0
    for a, p in plans.items():
        known = handle_spectrum(a, 0, omega_max=12.0, refine=2)
        for parity, name in ((-1, "odd"), (1, "even")):
            reference = np.array([w for w, sign in known if sign == parity])
            g1 = max(g1, float(np.max(np.abs(p[name][0][:len(reference)] / reference - 1))))
    fine = min(angles)
    g2 = {f"{name}_{size}": abs(float(done["finer", name, size]["share"][-1]
                                     - done["packet", fine, size, 0.0]["share"][round(plans[fine]["contacts"]) - 1]))
          for name in FINER for size in (SMALL, REFERENCE)}
    grid, partner = done["grid"]["share"], done["grid_partner"]["share"]
    g3 = float(np.max(np.abs(grid - partner)))
    g4 = max(abs(r["empty_energy_error"]) for r in rows)
    capacity = {(a, size): r["best_share"] - r["calculated"] for a, x in summary.items() for size, r in x["sizes"].items()}
    budgets = [r["budget"] for r in rows]
    checks = [
        {"name": "G1_mode_frequencies", "value": g1, "pass": g1 < 1e-7},
        {"name": "G2_step_shells_mesh", "value": g2, "pass": max(g2.values()) < 0.005},
        {"name": "G3_independent_grid", "value": g3, "pass": g3 < 0.005},
        {"name": "G4_energy_without_a_packet", "value": g4, "pass": g4 < 1e-4},
        {"name": "P1_self_moving_charges_transfer_a_small_packet",
         "value": [[r["share_at_calculated_contact"], r["calculated_share_there"]] for r in rows],
         "pass": all(r["share_at_calculated_contact"] >= 0.95
                     and abs(r["share_at_calculated_contact"] - r["calculated_share_there"]) <= 0.02 for r in rows)},
        {"name": "P2_the_clouds_take_the_rest_of_the_energy",
         "value": [[x["lost"] - x["share"], x["total_over_gain"],
                    x["clouds_over_gain"] / x["predicted_clouds_over_gain"] - 1] for x in budgets],
         "pass": all(abs(x["lost"] - x["share"]) <= 0.01 and abs(x["total_over_gain"]) <= 1e-3
                     and abs(x["clouds_over_gain"] / x["predicted_clouds_over_gain"] - 1) <= 0.05 for x in budgets)},
        {"name": "P3_capacity_follows_the_calculated_curve", "value": max(map(abs, capacity.values())),
         "pass": max(map(abs, capacity.values())) <= 0.02},
        {"name": "P4_half_the_energy_stalls_on_schedule",
         "value": [[r["half_power_stops_at"], r["half_power_predicted"]] for r in rows],
         "pass": all(r["half_power_stops_at"] is not None
                     and abs(r["half_power_stops_at"] / r["half_power_predicted"] - 1) <= 0.15 for r in rows)},
        {"name": "P5_slow_clouds_fail", "value": [r["slow_best_share"] for r in rows],
         "pass": max(r["slow_best_share"] for r in rows) <= 0.1},
        {"name": "P6_a_packet_out_of_step_fails", "value": [r["out_of_step_best_share"] for r in rows],
         "pass": max(r["out_of_step_best_share"] for r in rows) <= 0.01},
        {"name": "P7_the_detector_gives_the_action_back",
         "value": [[r["light_like_share"], r["after_twice_the_contacts"]] for r in rows],
         "pass": all(r["light_like_share"] >= 0.95 and r["after_twice_the_contacts"] <= 0.05 for r in rows)},
    ]
    for c in checks:
        c["pass"] = bool(c["pass"])
    failed = [c["name"] for c in checks[4:] if not c["pass"]]
    verdict = ("UNRESOLVED_GATE_FAILURE" if not all(c["pass"] for c in checks[:4]) else
               "REGISTERED_PREDICTION_FAILED" if failed else
               "CLOSED_SYSTEM_TRANSFERS_THE_ACTION_AND_THE_CHARGES_TAKE_THE_ENERGY_GAP")
    return {"timestamp_utc": datetime.now(timezone.utc).isoformat(), "protocol": "docs/charge_clock_prereg.md",
            "by_mouth_angle": summary, "grid_a_%g" % grid_angle: {"grid": grid.tolist(), "modes": partner.tolist()},
            "tests": checks, "failed_predictions": failed, "verdict_class": verdict}


def main() -> int:
    result = run_probe()
    folder = HERE / "runs" / (datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ") + "_charge_clock_probe")
    folder.mkdir(parents=True)
    (folder / "probe.json").write_text(json.dumps(result, indent=1) + "\n")
    for check in result["tests"]:
        print("PASS" if check["pass"] else "FAIL", check["name"], check["value"])
    print(result["verdict_class"])
    return 0 if result["verdict_class"].startswith("CLOSED_SYSTEM") else 1


if __name__ == "__main__":
    raise SystemExit(main())
