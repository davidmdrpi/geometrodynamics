#!/usr/bin/env python
"""Does an antipodal detector absorb with the one-particle norm on the finite handle?

Protocol: docs/antipodal_detector_prereg.md (D1-D4, gates G1-G3).
Results: docs/antipodal_detector.md.

    python -m experiments.closure_ledger.antipodal_detector_probe
"""

from __future__ import annotations

import json
import math
from datetime import datetime, timezone
from pathlib import Path

import numpy as np

from geometrodynamics.waves import antipodal_detector as det
from geometrodynamics.waves.antipodal_complex_structure import handle_couplings

HERE = Path(__file__).resolve().parent
ANGLES = (0.04, 0.06, 0.09, 0.135)
WIDTHS = (0.35, 0.25, 0.18, 0.13)


def couplings(a: float, width: float = 0.35, **kwargs):
    return handle_couplings(a, det.gaussian_profile(width), **kwargs)


def slope(x, y) -> float:
    return float(np.polyfit(np.log(x), np.log(y), 1)[0])


def run_probe() -> dict:
    # gates
    a = 0.09
    round_modes = det.round_sphere_couplings(det.gaussian_profile(0.35),
                                             support=(a, math.pi - a))
    filled = couplings(a, filled=True)
    g1 = max(abs(det.absorption_error(*filled, 8) - det.absorption_error(*round_modes, 8)),
             float(np.max(np.abs(np.abs(filled[2]) - np.abs(round_modes[2])))))
    best = {x: det.best_pairs(*couplings(x)) for x in ANGLES}
    g2 = max(abs(det.best_pairs(*couplings(x, **kw))["error"] / best[x]["error"] - 1)
             for x in (0.04, 0.135) for kw in ({"refine": 2}, {"omega_max": 60.0}))
    g3 = max(det.symplectic_defect(det.exchange_matrix(*couplings(x), 400)) for x in ANGLES)

    errors = [best[x]["error"] for x in ANGLES]
    d1 = slope(ANGLES, errors)
    d2 = slope(ANGLES, [best[x]["pairs"] for x in ANGLES])
    by_width = [det.best_pairs(*couplings(0.135, width)) for width in WIDTHS]
    d3 = [row["error"] for row in by_width]
    d4 = det.best_pairs(*couplings(0.09), antipode=False)["error"]

    checks = [
        {"name": "G1_filled_cap", "value": g1, "pass": bool(g1 < 1e-6)},
        {"name": "G2_mesh_and_cutoff", "value": g2, "pass": bool(g2 < 0.01)},
        {"name": "G3_symplectic", "value": g3, "pass": bool(g3 < 1e-8)},
        {"name": "D1_best_error_exponent", "value": d1, "pass": bool(2.4 <= d1 <= 2.95)},
        {"name": "D2_best_pairs_exponent", "value": d2, "pass": bool(-1.6 <= d2 <= -1.05)},
        {"name": "D3_smaller_detectors_do_worse", "widths": WIDTHS, "value": d3,
         "pass": bool(all(x < y for x, y in zip(d3, d3[1:])))},
        {"name": "D4_antipode_needed", "value": d4, "pass": bool(d4 > 0.3)},
    ]
    gates = all(c["pass"] for c in checks[:3])
    failed = [c["name"] for c in checks[3:] if not c["pass"]]
    verdict = ("UNRESOLVED_GATE_FAILURE" if not gates else
               "REGISTERED_PREDICTION_FAILED" if failed else
               "ANTIPODAL_DETECTOR_ABSORBS_THE_ONE_PARTICLE_WEIGHT_UP_TO_THE_HANDLE_ERROR")
    return {
        "timestamp_utc": datetime.now(timezone.utc).isoformat(),
        "protocol": "docs/antipodal_detector_prereg.md",
        "round_sphere_error": {str(m): det.absorption_error(*round_modes, m)
                               for m in (1, 2, 4, 8, 16, 32, 64)},
        "round_sphere_controls": {
            "no_antipode": det.best_pairs(*round_modes, antipode=False)["error"],
            "detector_frequency_half_64_pairs": det.absorption_error(
                *round_modes, 64, detector_frequency=0.5)},
        "handle_best": {str(x): best[x] for x in ANGLES},
        "handle_by_width_a_0.135": {str(w): row for w, row in zip(WIDTHS, by_width)},
        "tests": checks,
        "failed_predictions": failed,
        "verdict_class": verdict,
    }


def main() -> int:
    summary = run_probe()
    stamp = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ")
    out = HERE / "runs" / f"{stamp}_antipodal_detector_probe"
    out.mkdir(parents=True, exist_ok=True)
    text = json.dumps(summary, indent=1)
    (out / "probe.json").write_text(text + "\n")
    print(text)
    return 0 if summary["verdict_class"] != "UNRESOLVED_GATE_FAILURE" else 1


if __name__ == "__main__":
    raise SystemExit(main())
