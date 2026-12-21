#!/usr/bin/env python
"""Antipodal transport as a complex structure, and the finite-handle test.

Protocol: docs/antipodal_complex_structure_prereg.md (H1-H3 and gates G1-G3).
Results: docs/antipodal_complex_structure.md.

    python -m experiments.closure_ledger.antipodal_complex_structure_probe
"""

from __future__ import annotations

import json
import math
from datetime import datetime, timezone
from pathlib import Path

import numpy as np

from geometrodynamics.waves import antipodal_complex_structure as acs

HERE = Path(__file__).resolve().parent


def transport_table(cells: int = 200) -> list[dict]:
    rows = []
    for n in (2, 3, 4, 5):
        A, Omega, chi = acs.finite_difference_transport(n, cells)
        f = acs.smooth_data(chi, n)
        g = f / np.linalg.norm(f)
        exact = {acs.transport_phase(ell, n) for ell in range(60)}
        assert len(exact) == 1
        rows.append({"n": n, "exact_eigenvalue": str(exact.pop()),
                     "fd_J_squared_plus_1": float(np.linalg.norm(A @ A @ g + g))})
    return rows


def controls(cells: int = 200) -> dict:
    out = {}
    for label, kwargs in (("rule", {}), ("no_antipode", {"antipode": False}),
                          ("minimal_coupling", {"potential": 0.0})):
        A, Omega, chi = acs.finite_difference_transport(4, cells, **kwargs)
        root = np.sin(chi) ** 1.5
        zero = np.zeros_like(chi)
        even = np.r_[root, zero] / np.linalg.norm(root)
        odd = np.r_[np.cos(chi) * root, zero] / np.linalg.norm(np.cos(chi) * root)
        f = acs.smooth_data(chi, 4)
        f = f / np.linalg.norm(f)
        out[label] = {"J_squared_plus_1": float(np.linalg.norm(A @ A @ f + f)),
                      "norm_l0": float(even @ Omega @ A @ even),
                      "norm_l1": float(odd @ Omega @ A @ odd)}
    return out


def failure_frequency(a: float, k: int, refine: int = 1) -> float:
    omega_max = 20.0
    while omega_max < 500.0:
        value = acs.first_norm_failure(
            acs.handle_spectrum(a, k, omega_max=omega_max, refine=refine))
        if value is not None:
            return value
        omega_max *= 1.6
    return math.inf


def run_probe() -> dict:
    # gates
    g1 = max(abs(omega / (k + i + 1.5) - 1) for k in range(4) for i, (omega, _)
             in enumerate(acs.handle_spectrum(0.2, k, filled=True)))
    angles = (0.04, 0.06, 0.09, 0.135)
    base = {a: acs.handle_spectrum(a, 0, omega_max=8.0)[:7] for a in angles}
    fine = {a: acs.handle_spectrum(a, 0, omega_max=8.0, refine=2)[:7] for a in angles}
    low = acs.handle_spectrum(0.2, 0)
    shot = acs.handle_spectrum_by_shooting(0.2, 0, low[:8])
    g3 = max(abs(m[0] / s - 1) for m, s in zip(low, shot))

    # Descriptive, added after review: where the running maximum defect passes each
    # tolerance.  Positivity (H2) does not bound the defect.
    band = {}
    for a in (0.1, 0.15, 0.2, 0.3):
        b = acs.handle_geometry(a)[0]
        modes = acs.handle_spectrum(a, 0, omega_max=1.2 / b)
        band[str(a)] = {str(tol): acs.accuracy_band(modes, tol) * b
                        for tol in (0.1, 0.5, 1.0)}

    # H1
    defects = np.array([[r["defect"] for r in acs.summarise_modes(base[a])] for a in angles])
    exponents = [float(np.polyfit(np.log(angles), np.log(defects[:, i]), 1)[0])
                 for i in range(7)]
    # H2, H3
    h2_angles = (0.1, 0.15, 0.2, 0.3)
    h2 = {a: failure_frequency(a, 0) for a in h2_angles}
    h2_fine = {a: failure_frequency(a, 0, refine=2) for a in h2_angles}
    c = [h2[a] * acs.handle_geometry(a)[0] for a in h2_angles]
    h3 = [failure_frequency(0.2, k) for k in range(4)]
    h3_fine = [failure_frequency(0.2, k, refine=2) for k in range(4)]
    g2 = max([abs(x[0] / y[0] - 1) for a in angles for x, y in zip(base[a], fine[a])]
             + [abs(h2[a] / h2_fine[a] - 1) for a in h2_angles]
             + [abs(x / y - 1) for x, y in zip(h3, h3_fine)])

    checks = [
        {"name": "G1_filled_cap", "value": g1, "pass": bool(g1 < 1e-6)},
        {"name": "G2_refinement", "value": g2, "pass": bool(g2 < 1e-6)},
        {"name": "G3_shooting", "value": g3, "pass": bool(g3 < 1e-6)},
        {"name": "H1_fixed_modes_a4", "exponents": exponents,
         "pass": bool(all(3.7 <= e <= 4.3 for e in exponents))},
        {"name": "H2_failure_set_by_neck", "omega_c": {str(k): v for k, v in h2.items()},
         "omega_c_times_b": c, "pass": bool(max(c) / min(c) < 2.0)},
        {"name": "H3_higher_k_protected", "omega_c": h3,
         "pass": bool(all(x < y for x, y in zip(h3, h3[1:])))},
    ]
    gates = all(ch["pass"] for ch in checks[:3])
    verdict = ("UNRESOLVED_GATE_FAILURE" if not gates else
               "FIXED_MODES_APPROACH_J_AND_NORM_FIRST_FAILS_NEAR_NECK_FREQUENCY" if all(ch["pass"] for ch in checks)
               else "REGISTERED_PREDICTION_FAILED")
    return {
        "timestamp_utc": datetime.now(timezone.utc).isoformat(),
        "protocol": "docs/antipodal_complex_structure_prereg.md",
        "transport": transport_table(),
        "controls": controls(),
        "free_covariances_12_degrees_3_towers": {
            f"n={n}": {label: acs.invariant_covariances(n, 12, towers=3, **kw).shape[1]
                       for label, kw in (
                           ("time", {"boost": False}),
                           ("time_and_axial_boost", {}),
                           ("time_and_rotations", {"boost": False, "rotations": True}),
                           ("time_boost_and_rotations", {"rotations": True}))}
            for n in (3, 4)},
        "conformal_lifetime_over_pi_n4": {
            name: acs.closed_universe_conformal_lifetime(4, w) / math.pi
            for name, w in (("radiation", 0.25), ("dust", 0.0), ("de_sitter", -1.0))},
        "interaction_defect": {str(x): acs.homogeneous_interacting_defect(x)
                               for x in (1e-3, 1e-2, 1e-1)},
        "handle_defects": {str(a): defects[i].tolist() for i, a in enumerate(angles)},
        "omega_b_where_running_max_defect_passes_tolerance_k0": band,
        "tests": checks,
        "verdict_class": verdict,
    }


def main() -> int:
    summary = run_probe()
    stamp = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ")
    out = HERE / "runs" / f"{stamp}_antipodal_complex_structure_probe"
    out.mkdir(parents=True, exist_ok=True)
    text = json.dumps(summary, indent=1)
    (out / "probe.json").write_text(text + "\n")
    print(text)
    return 0 if summary["verdict_class"].startswith("FIXED_MODES") else 1


if __name__ == "__main__":
    raise SystemExit(main())
