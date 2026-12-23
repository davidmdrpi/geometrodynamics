#!/usr/bin/env python
"""Can charges that move by themselves work the flux detector, and who pays for the energy?

Protocol: docs/charge_clock_prereg.md (P1-P7, gates G1-G4).
Results: docs/charge_clock.md. ``tests`` holds the checks as they were registered in code. In P2 and P6
that code differs from the protocol's text; ``as_written`` holds the checks by the text.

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
             refine: int = 1, length: float = 1.0, charge: float = 0.25, **options) -> dict:
    """One run over ``length`` times the calculated number of contacts."""
    p = cc.plan(a, gamma=gamma, margin=margin, refine=refine, charge=charge)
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


def uneven_start(a: float, gamma: float, *, margin: float = 2.0, late: float = 0.0, excess: float = 0.0) -> dict:
    """No packet. The left-moving cloud starts ``late``, or has less charge and the other one more.

    Returns the detector's action over b^3. Unequal clouds carry charge round the loop, so the detector
    is measured by the whole flux in the neck and not by ``Pi`` alone.
    """
    p = cc.plan(a, gamma=gamma, margin=margin)
    system = cc.ClosedSystem(p)
    left, middle = system.way < 0, len(system.s) // 2
    system.X[left] += late
    factor = np.where(left, 1 - excess, 1 + excess)
    system.charge, system.mass, system.P = factor * system.charge, factor * system.mass, factor * system.P
    held = []
    for _ in range(round(p["contacts"])):
        system.round_trip()
        flux = system.Pi + system.cloud_flux()[0][middle - 1:middle + 1].mean()
        held.append((p["loop"] * flux ** 2 + system.spring * system.theta ** 2) / 2 / p["frequency"] / p["b"] ** 3)
    return {"held": np.array(held)}


class WithoutTheSquare(cc.ClosedSystem):
    """``exp(-phi)`` replaced by ``1 - phi``, which removes the term ``Phi^2 phi^2``."""

    def kick(self, h: float):
        flux, shell, node, profile = self.cloud_flux()
        total = self.Pi + flux + self.still
        emf, force = total * (1 - self.field()) * self.density, total ** 2 * self.density / 2
        half = len(force) // 2
        for (_, shape, _, momentum, _), sign in zip(self.waves, (-1, 1)):
            momentum += h * (shape.T @ (force[half:] + sign * force[:half][::-1]))
        self.theta += h * (np.sum(emf) - self.p["loop"] * self.Pi)
        self.P += h * self.charge * np.bincount(shell, emf[node % len(self.s)] * profile, len(self.P))


def light_like_transfer(a: float, phase: float, square: bool) -> dict:
    p = cc.plan(a, gamma=None)
    system = (cc.ClosedSystem if square else WithoutTheSquare)(p, SMALL * p["b"] ** 3, phase)
    share = []
    for _ in range(round(p["contacts"])):
        system.round_trip()
        share.append(system.detector_energy() / p["frequency"] / SMALL / p["b"] ** 3)
    return {"share": np.array(share)}


def call(job):
    function, arguments, options = job
    return {"simulate": simulate, "grid": grid_shares, "uneven": uneven_start,
            "light_like": light_like_transfer}[function](*arguments, **options)


def run_all(work: dict, order=None) -> dict:
    order = list(work) if order is None else order
    with ProcessPoolExecutor(os.cpu_count()) as pool:
        return dict(zip(order, pool.map(call, [work[k] for k in order])))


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
    done = run_all(work, order)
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
        idle = {name: float(change(empty, name)) / gain for name in budget}              # without a packet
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
            "empty_budget_over_gain": idle,
            "raw_budget_over_gain": {name: x / gain + idle[name] for name, x in budget.items()},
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


def energy_scales(a: float) -> dict:
    """What the clouds hold and lend, for J = b^3 moved completely, and a rough estimate of their gravity.

    In five dimensions a mass E has the gravitational radius ``r^2 = 8 G E / (3 pi)``. Energies of the
    model are in units of ``2 pi^2 / g^2``, with g the coupling to a canonical 5D field. The estimate
    counts only what is inside ``|s| < b`` while the clouds meet. Kaluza-Klein reduction from six
    dimensions gives ``g^2 = (8/3) 16 pi G``.
    """
    p = cc.plan(a)
    gain, density = p["frequency"] * p["b"] ** 3, p["w"] / p["rho"] ** 3
    electric = [float(np.sum(density * cc.passing_flux(p, p["s"], t) ** 2)) for t in (0.0, p["L"])]
    clouds = 2 * p["q"] * p["energy_per_charge"]
    inside = clouds * math.erf(p["b"] / math.sqrt(2) / p["width"])
    radius = 8 / (3 * math.pi) * 2 * math.pi ** 2 * inside / p["b"] ** 2                    # times G / g^2
    return {"clouds_over_gain": clouds / gain, "peak_loan_over_gain": (electric[0] - electric[1]) / gain,
            "gravitational_radius_squared_over_b_squared": {
                "times_g2_over_G": radius, "kaluza_klein": radius / (8 / 3 * 16 * math.pi)}}


def earlier_runs() -> list:
    """The packet size at which the flux detector's own flux puts it out of tune, and the loan there.

    The limit is a shift ``w^2 g^2 J / (16 b^2)`` equal to the angle per unit time. ``flux_detector`` had
    limited the packet only by ``g |phi| < 1``.
    """
    archive = json.loads((HERE / "runs" / "20261223T084636Z_flux_detector_probe" / "probe.json").read_text())
    b, rows = handle_geometry(0.12)[0], []
    for name, triples, w in (("registered_N8", 8, 2.5), ("registered_N16", 16, 2.5), ("longer_contact", 32, 2.5072)):
        old = archive["after_registration"]["energy_a_0.12"][name]
        limit = math.pi / 4 / (3 * math.pi * triples) / -cc.frequency_shift(b, w, 1.0)
        loan = old["peak_loan_over_gain_times_g2J"] / limit
        rows.append({"run": name, "largest_g2J": limit, "g_phi_there": old["packet_amplitude_over_sqrt_J"] * math.sqrt(limit),
                     "loan_over_gain_there": loan, "work_over_loan_there": abs(old["external_work_over_gain"]) / loan})
    return rows


def after_registration() -> dict:
    """Exploratory. Why P3, P4 and P5 failed, how even the start must be, and the energy scales."""
    fine, coarse, work = min(ANGLES), max(ANGLES), {}
    for a in ANGLES:
        work["half_power", a] = ("simulate", (a,), {"margin": 0.5, "gamma": 1000.0})
        work["runaway", a] = ("uneven", (a, 5.0), {"margin": 20.0, "late": 2e-7})
    for phase in PHASES:
        for size in (REFERENCE, 3.0):
            work["packet", size, phase] = ("simulate", (fine, size, phase), {"gamma": 1000.0})
        for charge in (0.5, 1.0):
            work["charge", charge, phase] = ("simulate", (coarse, SMALL, phase), {"charge": charge, "length": 1.2})
        for square in (True, False):
            work["square", square, phase] = ("light_like", (coarse, phase, square), {})
    for a in (fine, coarse):
        for gamma in (100.0, 1000.0):
            work["late", a, gamma] = ("uneven", (a, gamma), {"late": 1e-5})
            work["excess", a, gamma] = ("uneven", (a, gamma), {"excess": 1e-4})
    done = run_all(work, sorted(work, key=lambda k: work[k][1][0]))                       # longest first
    plans = {a: cc.plan(a, gamma=1000.0) for a in ANGLES}

    def mean(*key):
        return np.mean([done[(*key, phase)]["share"] for phase in PHASES], axis=0)

    def rate(held):
        """Growth of the amplitude per contact, over the contacts between 1e-5 and 0.1 of b^(3/2)."""
        n = np.flatnonzero((held > 1e-10) & (held < 1e-2) & (np.arange(len(held)) > len(held) // 4))
        return float(np.polyfit(n, np.log(held[n]) / 2, 1)[0])

    def half_way(share):
        """Contacts to half the action, interpolated."""
        i = int(np.argmax(share > 0.5))
        return i + (0.5 - share[i - 1]) / (share[i] - share[i - 1])
    lighter = {}
    for size in (REFERENCE, 3.0):
        seen, p = mean("packet", size), plans[fine]
        lighter[str(size)] = {"best_share": float(seen.max()), "at_contact": int(seen.argmax()) + 1,
                              "calculated": float(cc.calculated_shares(p, size * p["b"] ** 3, len(seen)).max())}
    p = plans[coarse]
    known = half_way(cc.calculated_shares(p, SMALL * p["b"] ** 3, round(p["contacts"])))
    larger = {}
    for x in (0.5, 1.0):
        seen = mean("charge", x)
        larger[str(x)] = {"calculated_contacts": cc.plan(coarse, charge=x)["contacts"],
                          "best_share": float(seen.max()), "at_contact": int(seen.argmax()) + 1}
    return {
        "growth_per_contact": {str(a): {
            **{f"calculated_gamma_{gamma:g}": cc.growth(cc.plan(a, gamma=gamma, margin=margin))
               for gamma, margin in ((5.0, 20.0), (100.0, 2.0), (1000.0, 2.0))},
            "simulated_gamma_5": rate(done["runaway", a]["held"])} for a in ANGLES},
        "gamma_1000_packets_a_%g" % fine: lighter,
        "gamma_1000_half_power": {str(a): {"stops_at": done["half_power", a]["stopped"],
                                           "predicted": plans[a]["contacts"] / 2} for a in ANGLES},
        "contacts_to_half_the_action_a_%g" % coarse: {
            "calculated": known, "simulated": half_way(mean("square", True)),
            "simulated_without_the_square": half_way(mean("square", False))},
        "uneven_start_that_gives_the_detector_0.01_b3": {f"{kind}_a_{a:g}_gamma_{gamma:g}": float(
            work[kind, a, gamma][2][kind] * math.sqrt(0.01 / done[kind, a, gamma]["held"].max()))
            for kind in ("late", "excess") for a in (fine, coarse) for gamma in (100.0, 1000.0)},
        "larger_charge_over_b_a_%g" % coarse: larger,
        "energy_scales": {str(a): energy_scales(a) for a in ANGLES},
        "flux_detector_runs_revisited": earlier_runs()}


def as_written(result: dict) -> dict:
    """P2 and P6 by the text of the protocol, added after review.

    P2: the text is about the energies themselves. The registered code subtracts the changes in the run
    without a packet, which also removes that run's numerical drift and what the clouds always radiate.
    P6: the text says a quarter of a return. The registered code delays by ``pi / 2``, half a return.
    """
    fine, rows = min(ANGLES), result["by_mouth_angle"]
    work = {("half_step", phase): ("simulate", (fine, REFERENCE, phase), {"dt": 0.0025}) for phase in PHASES}
    for a in sorted(ANGLES):
        for phase in PHASES:
            work["quarter", a, phase] = ("simulate", (a, SMALL, phase), {"delay": cc.plan(a)["period"] / 4})
    done = run_all(work)
    finer = {name: float(np.mean([done["half_step", phase]["last"][name] - done["half_step", phase]["first"][name]
                                  for phase in PHASES])) for name in ("total", "clouds", "detector")}
    late = {}
    for a in ANGLES:
        seen = np.mean([done["quarter", a, phase]["share"] for phase in PHASES], axis=0)
        late[str(a)] = {"best_share": float(seen.max()), "at_contact": int(seen.argmax()) + 1}
    total = {a: row["raw_budget_over_gain"]["total"] for a, row in rows.items()}
    clouds = {a: row["raw_budget_over_gain"]["clouds"] / row["budget"]["predicted_clouds_over_gain"] - 1
              for a, row in rows.items()}
    checks = [
        {"name": "P2_total_energy_closes", "value": total, "pass": max(map(abs, total.values())) <= 1e-3},
        {"name": "P2_the_clouds_gain_the_frequency_gap", "value": clouds,
         "pass": max(map(abs, clouds.values())) <= 0.05},
        {"name": "P6_a_packet_a_quarter_return_out_of_step", "value": late,
         "pass": max(row["best_share"] for row in late.values()) <= 0.01}]
    for c in checks:
        c["pass"] = bool(c["pass"])
    failed = {c["name"][:2] for c in checks if not c["pass"]} | {name[:2] for name in result["failed_predictions"]}
    return {"tests": checks, "failed_predictions": sorted(failed),
            "with_half_the_step_a_%g" % fine: {
                "total_over_gain": finer["total"] / finer["detector"],
                "clouds_over_gain": finer["clouds"] / finer["detector"]}}


def main() -> int:
    result = run_probe()
    result["as_written"] = as_written(result)
    result["after_registration"] = after_registration()
    folder = HERE / "runs" / (datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ") + "_charge_clock_probe")
    folder.mkdir(parents=True)
    (folder / "probe.json").write_text(json.dumps(result, indent=1) + "\n")
    for check in result["tests"]:
        print("PASS" if check["pass"] else "FAIL", check["name"], check["value"])
    for check in result["as_written"]["tests"]:
        print("PASS" if check["pass"] else "FAIL", "as written:", check["name"], check["value"])
    print(result["verdict_class"])
    return 0 if result["verdict_class"].startswith("CLOSED_SYSTEM") else 1


if __name__ == "__main__":
    raise SystemExit(main())
