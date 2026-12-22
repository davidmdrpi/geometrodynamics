#!/usr/bin/env python
"""Can the neck of the handle act as the antipodal detector?

Protocol: docs/neck_detector_prereg.md (N1-N3, gates G1-G3).
Results: docs/neck_detector.md.  The first archived run failed gate G1 because of rounding in
the resonance solver.  The solver was replaced; predictions and thresholds were not changed.
The closed-handle return, the wide packet and the outside part of G2 were added after review.

    python -m experiments.closure_ledger.neck_detector_probe
"""

from __future__ import annotations

import json
import math
from datetime import datetime, timezone
from pathlib import Path

import numpy as np

from geometrodynamics.waves import antipodal_detector as det
from geometrodynamics.waves import neck_detector as neck
from geometrodynamics.waves.antipodal_complex_structure import (handle_couplings,
                                                                handle_geometry)

HERE = Path(__file__).resolve().parent
ANGLES = (0.1, 0.15, 0.2, 0.3)
RABI = 0.01


def returns(a: float, profile) -> dict:
    middle, end = neck.closed_return(a, profile, [math.pi / 2, math.pi])
    return {"neck_energy_at_half_pi": middle[0], "neck_energy_at_pi": end[0],
            "centre_field_ratio_at_pi": end[1]}


def run_probe() -> dict:
    # N1: resonances, in units of 1/b
    wkb = [neck.barrier_top_estimate(k) for k in range(4)]
    found = [neck.neck_resonance(neck.neck_potential(k), wkb[k]) for k in range(4)]
    turned = [neck.neck_resonance(neck.neck_potential(k), wkb[k], theta=0.7) for k in range(4)]
    exact = math.sqrt(2.75) - 0.5j                      # Poschl-Teller, height 3
    pt = neck.neck_resonance(lambda s: 3.0 / np.cosh(s) ** 2, exact)
    b = handle_geometry(0.3)[0]
    survives = math.exp(found[0].imag * math.pi / b)
    n1 = (all(0.45 < -w.imag < 0.65 and abs(w / e - 1) < 0.1 for w, e in zip(found, wkb))
          and survives < 1e-6)

    # N2: a packet that starts in the neck, and one that starts outside
    inside = {a: neck.neck_packet_defect(a) for a in ANGLES}
    outside = {a: neck.packet_defect(*handle_couplings(a, det.gaussian_profile(0.35)))
               for a in ANGLES}
    n2 = (all(1 < d < 3 for d, _ in inside.values())
          and all(d < 0.01 for a, d in outside.items() if a <= 0.2))
    g2_parts = {}
    for a in ANGLES:
        scale = 1.0 / handle_geometry(a)[0]
        profile = det.gaussian_profile(0.35)
        base = neck.packet_defect(*handle_couplings(a, profile, omega_max=6.0 * scale))
        g2_parts[str(a)] = {
            "inside_bisected": abs(neck.neck_packet_defect(a, refine=2)[0] / inside[a][0] - 1),
            "inside_cutoff_8": abs(neck.neck_packet_defect(a, cutoff=8.0)[0] / inside[a][0] - 1),
            "outside_bisected": abs(neck.packet_defect(*handle_couplings(
                a, profile, omega_max=6.0 * scale, refine=2)) / base - 1),
            "outside_cutoff_8": abs(neck.packet_defect(*handle_couplings(
                a, profile, omega_max=8.0 * scale)) / base - 1),
            "outside_quoted_cutoff_40": abs(outside[a] / base - 1)}
    g2 = max(max(row.values()) for row in g2_parts.values())

    # N3: an internal oscillator, coupled at both mouths by a constant coupling
    omega, parity, h = handle_couplings(0.1, det.gaussian_profile(0.35, 0.0))
    coupling = h * (1.0 + parity)
    levels = [int(j) for j in np.flatnonzero(parity > 0)[:2]]
    tuning = {}
    for level in levels:
        centre, half = neck.detuning_half_width(omega, coupling, level, RABI)
        tuning[f"{omega[level]:.6f}"] = {"offset_over_rabi": (centre - omega[level]) / RABI,
                                         "half_width_over_rabi": half / RABI,
                                         "crossings_from_bare_mode_over_rabi": [
                                             (centre - half - omega[level]) / RABI,
                                             (centre + half - omega[level]) / RABI]}
    n3 = all(1.8 < row["half_width_over_rabi"] < 2.2 and abs(row["offset_over_rabi"]) < 1
             for row in tuning.values())
    g3 = max(det.symplectic_defect(S) for S in neck.static_exchange(
        omega, coupling, omega[levels[0]], 2 * RABI * omega[levels[0]]
        / abs(coupling[levels[0]]), [math.pi, math.pi / (2 * RABI)]))
    g1 = max(abs(pt - exact), *(abs(x - y) for x, y in zip(found, turned)))

    checks = [
        {"name": "G1_resonance_solver", "value": g1, "pass": bool(g1 < 1e-6)},
        {"name": "G2_mesh_and_cutoff", "value": g2, "pass": bool(g2 < 0.01)},
        {"name": "G3_symplectic", "value": g3, "pass": bool(g3 < 1e-8)},
        {"name": "N1_no_memory", "value": survives, "pass": bool(n1)},
        {"name": "N2_wrong_phase", "value": [d for d, _ in inside.values()], "pass": bool(n2)},
        {"name": "N3_tuning", "value": [r["half_width_over_rabi"] for r in tuning.values()],
         "pass": bool(n3)},
    ]
    failed = [c["name"] for c in checks[3:] if not c["pass"]]
    verdict = ("UNRESOLVED_GATE_FAILURE" if not all(c["pass"] for c in checks[:3]) else
               "REGISTERED_PREDICTION_FAILED" if failed else
               "BARE_NECK_IS_NOT_THE_DETECTOR_AND_AN_INTERNAL_OSCILLATOR_MUST_BE_TUNED")
    return {
        "timestamp_utc": datetime.now(timezone.utc).isoformat(),
        "protocol": "docs/neck_detector_prereg.md",
        "resonances_times_b": [{"k": k, "re": w.real, "im": w.imag,
                                "wkb_re": e.real, "wkb_im": e.imag}
                               for k, (w, e) in enumerate(zip(found, wkb))],
        "neck_packet": {str(a): {"defect": d, "mean_omega_b": m}
                        for a, (d, m) in inside.items()},
        "outside_packet_defect": {str(a): d for a, d in outside.items()},
        "tuning_a_0.1": tuning,
        "g2_components": g2_parts,
        "after_registration": {
            "reason_n1": ("leading WKB is 24% off for k = 0; decay rates are in range.  The survival "
                          "figure extrapolates one pole of the isolated neck, not the closed handle"),
            "reason_n2": "defect above 3 at a = 0.1: the rule is broken more than predicted",
            "phases_a_0.1": {str(p): [{"omega_b": x, "re": z.real, "im": z.imag} for x, z in rows]
                             for p, rows in neck.transport_phases(
                                 0.1, (0.2, 0.4, 0.6, 0.8, 1.0, 1.5, 2.0, 3.0)).items()},
            "phase_correlation": {str(a): neck.phase_correlation(d)
                                  for a, (d, _) in inside.items()},
            "closed_return_registered_packet": {
                str(a): returns(a, neck.gaussian_packet(a)) for a in ANGLES},
            "wide_packet_a_0.1": {
                "phase_correlation": neck.phase_correlation(
                    neck.neck_packet_defect(0.1, neck.wide_packet(0.1), cutoff=8.0)[0]),
                **returns(0.1, neck.wide_packet(0.1))},
        },
        "tests": checks,
        "failed_predictions": failed,
        "verdict_class": verdict,
    }


def main() -> int:
    summary = run_probe()
    stamp = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ")
    out = HERE / "runs" / f"{stamp}_neck_detector_probe"
    out.mkdir(parents=True, exist_ok=True)
    text = json.dumps(summary, indent=1)
    (out / "probe.json").write_text(text + "\n")
    print(text)
    return 0 if summary["verdict_class"] != "UNRESOLVED_GATE_FAILURE" else 1


if __name__ == "__main__":
    raise SystemExit(main())
