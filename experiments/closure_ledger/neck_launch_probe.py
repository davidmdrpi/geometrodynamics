#!/usr/bin/env python
"""Can the wave that returns to the neck supply the detector's second quadrature?

Protocol: docs/neck_launch_prereg.md (L1-L4, gates G1-G3).
Results: docs/neck_launch.md.  The section "after_registration" is exploratory.

    python -m experiments.closure_ledger.neck_launch_probe
"""

from __future__ import annotations

import json
import math
from datetime import datetime, timezone
from pathlib import Path

import numpy as np

from geometrodynamics.waves import antipodal_detector as det
from geometrodynamics.waves import neck_launch as nl
from geometrodynamics.waves.antipodal_complex_structure import _solve_handle, handle_geometry
from geometrodynamics.waves.neck_detector import gaussian_packet

HERE = Path(__file__).resolve().parent
ANGLES = (0.06, 0.08, 0.1)


def run(a: float, background: str, tau_over_b: float, *, detector_frequency=None,
        steps: int = 20, **kwargs) -> dict:
    omega, h = nl.breathing_couplings(a, background, **kwargs)
    S, v = nl.pulsed_contacts(
        omega, h, tau_over_b * handle_geometry(a)[0], steps=steps,
        detector_frequency=detector_frequency or nl.DETECTOR_FREQUENCY[background])
    error, balance = nl.score(S, v)
    return {"response_error": error, "action_balance": balance,
            "symplectic": det.symplectic_defect(S)}


def gaussian_control(a: float) -> float:
    b = handle_geometry(a)[0]
    omega, parity, h = (np.array(col, float) for col in zip(*_solve_handle(
        a, 0, 6.0 / b, False, 1, 12, gaussian_packet(a), region=0)))
    even = parity > 0
    S = det.three_contact_matrix(omega[even], parity[even], h[even], antipode=False)
    return det.response_error(S, omega[even], h[even])


def packet_modes(a: float, profile, parity: int):
    omega, p, h = (np.array(col, float) for col in zip(*_solve_handle(
        a, 0, 4.0 / handle_geometry(a)[0], False, 1, 12, profile, region=0)))
    return omega[p == parity], h[p == parity]


def after_registration() -> dict:
    """Controls at equal duration, the duration error alone, timing and the counterterm."""
    b = handle_geometry(0.1)[0]
    even = gaussian_packet(0.1)

    def at(modes, tau, w_d, **kwargs):
        S, v = nl.pulsed_contacts(*modes, tau, detector_frequency=w_d, **kwargs)
        return dict(zip(("response_error", "action_balance"), nl.score(S, v)))
    flux = nl.breathing_couplings(0.1, "flux")
    out = {"same_duration_2b_a_0.1": {
        "gaussian_even": at(packet_modes(0.1, even, 1), 2 * b, 1.5),
        "gaussian_odd": at(packet_modes(0.1, lambda s: s / b * even(s), -1), 2 * b, 2.5)}}
    small = handle_geometry(0.06)[0]
    omega, h = nl.breathing_couplings(0.06, "flux")
    ideal = 2.5 + 2.0 * np.round((omega - 2.5) / 2.0)            # frequencies obeying the rule
    out["duration_error_alone_a_0.06"] = {
        str(t): at((ideal, h * np.sqrt(ideal / omega)), t * small, 2.5) for t in (1.0, 2.0, 4.0)}
    out["contact_spacing_a_0.1"] = {f"{x:.4f}": at(flux, 2 * b, 2.5, spacing=x)
                                    for x in (math.pi / 2, 3.1, math.pi - b, math.pi + b, 3.18)}
    out["no_counterterm_a_0.1"] = at(flux, 2 * b, 2.5, counterterm=False)
    out["detector_frequency_a_0.1"] = {str(w): at(flux, 2 * b, w) for w in (0.5, 2.3, 2.4, 2.6, 2.7)}
    return out


def run_probe() -> dict:
    flux = {a: run(a, "flux", 2.0) for a in ANGLES}
    uniform = {a: run(a, "uniform", 2.0) for a in ANGLES}
    duration = {1.0: run(0.06, "flux", 1.0), 2.0: flux[0.06], 4.0: run(0.06, "flux", 4.0)}
    gaussian = gaussian_control(0.1)
    wrong = run(0.1, "flux", 2.0, detector_frequency=1.5)

    g1 = max(abs(n / x - 1) for a in (0.06, 0.1) for bg in nl.PARITY
             for n, x in [nl.couplings_by_finite_difference(a, bg)])
    g2 = {}
    for name, base in (("flux", flux[0.1]), ("uniform", uniform[0.1])):
        for label, kw in (("bisected", {"refine": 2}), ("cutoff_5", {"cutoff": 5.0}),
                          ("half_step", {"steps": 40})):
            row = run(0.1, name, 2.0, **kw)
            g2[f"{name}_{label}"] = max(abs(row[k] / base[k] - 1)
                                        for k in ("response_error", "action_balance"))
    rows = [*flux.values(), *uniform.values(), *duration.values(), wrong]
    g3 = max(row["symplectic"] for row in rows)
    e = [duration[t]["response_error"] for t in (1.0, 2.0, 4.0)]
    checks = [
        {"name": "G1_coupling_is_the_action_derivative", "value": g1, "pass": bool(g1 < 1e-6)},
        {"name": "G2_mesh_cutoff_step", "value": max(g2.values()),
         "pass": bool(max(g2.values()) < 0.05)},
        {"name": "G3_symplectic", "value": g3, "pass": bool(g3 < 1e-8)},
        {"name": "L1_flux_coupling_reads_both_quadratures",
         "value": [[r["response_error"], r["action_balance"]] for r in flux.values()],
         "pass": all(r["response_error"] < 0.15 and r["action_balance"] < 0.05
                     for r in flux.values())},
        {"name": "L2_flux_beats_uniform",
         "value": [r["response_error"] for r in uniform.values()],
         "pass": all(flux[a]["response_error"] < uniform[a]["response_error"] for a in ANGLES)},
        {"name": "L3_longer_contacts_do_better", "value": e, "pass": bool(e[0] > e[1] > e[2])},
        {"name": "L4_controls_fail", "value": [gaussian, wrong["action_balance"]],
         "pass": bool(gaussian > 0.3 and wrong["action_balance"] > 0.5)},
    ]
    failed = [c["name"] for c in checks[3:] if not c["pass"]]
    verdict = ("UNRESOLVED_GATE_FAILURE" if not all(c["pass"] for c in checks[:3]) else
               "REGISTERED_PREDICTION_FAILED" if failed else
               "RETURNING_WAVE_SUPPLIES_THE_QUADRATURE_FOR_A_FLUX_THREADED_BREATHING_THROAT")
    return {
        "timestamp_utc": datetime.now(timezone.utc).isoformat(),
        "protocol": "docs/neck_launch_prereg.md",
        "flux_tau_2b": {str(a): r for a, r in flux.items()},
        "uniform_tau_2b": {str(a): r for a, r in uniform.items()},
        "flux_a_0.06_by_tau_over_b": {str(t): r for t, r in duration.items()},
        "g2_components": g2,
        "after_registration": after_registration(),
        "tests": checks,
        "failed_predictions": failed,
        "verdict_class": verdict,
    }


def main() -> int:
    summary = run_probe()
    stamp = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ")
    out = HERE / "runs" / f"{stamp}_neck_launch_probe"
    out.mkdir(parents=True, exist_ok=True)
    text = json.dumps(summary, indent=1)
    (out / "probe.json").write_text(text + "\n")
    print(text)
    return 0 if summary["verdict_class"] != "UNRESOLVED_GATE_FAILURE" else 1


if __name__ == "__main__":
    raise SystemExit(main())
