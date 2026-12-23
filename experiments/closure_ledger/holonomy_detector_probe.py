#!/usr/bin/env python
"""Can the gauge holonomy of a rigid handle be the throat detector?

Protocol: docs/holonomy_detector_prereg.md (H1-H4, gates G1-G3).

    python -m experiments.closure_ledger.holonomy_detector_probe
"""

from __future__ import annotations

import json
import math
from datetime import datetime, timezone
from pathlib import Path

import numpy as np

from geometrodynamics.waves import antipodal_detector as det
from geometrodynamics.waves import holonomy_detector as hd
from geometrodynamics.waves import neck_launch as nl

HERE = Path(__file__).resolve().parent
ANGLES = (0.2, 0.3)
HARMONIC = 20


def pulse_width(a: float, x: float) -> float:
    """``tau`` for which modes of harmonic HARMONIC that enter the mouth have ``omega tau > x``."""
    return x * math.sin(a) / (HARMONIC + 1)


def run(a: float, k: int, x: float, *, radiating: bool = False, cutoff: float = 5.0,
        refine: int = 1, steps: int = 20) -> dict:
    tau = pulse_width(a, x)
    channel = hd.holonomy_channel(a, k, omega_max=cutoff / tau, refine=refine,
                                  background_modes=radiating)
    w_d = hd.detector_frequency(k)
    if radiating:
        S, v = hd.radiating_contacts(channel, tau, w_d, steps=steps)
    else:
        S, v = nl.pulsed_contacts(channel["omega"], channel["h"], tau, detector_frequency=w_d,
                                  counterterm=channel["multiplier"], steps=steps)
    error, balance = nl.score(S, v)
    return {"response_error": error, "action_balance": balance,
            "symplectic": det.symplectic_defect(S), "tau": tau,
            "passed_norm": float(np.linalg.norm(
                channel["h"] / np.sqrt(channel["omega"])
                * np.exp(-(channel["omega"] * tau) ** 2 / 2))),
            "modes": len(channel["omega"]), "counterterm": channel["multiplier"],
            "seagull_over_softening": channel["seagull"] / channel["softening"]}


def run_probe() -> dict:
    main = {a: run(a, HARMONIC, 2.0) for a in ANGLES}
    spherical = {a: run(a, 0, 2.0) for a in ANGLES}
    entering = {a: run(a, HARMONIC, 0.5) for a in ANGLES}
    radiating = {a: run(a, HARMONIC, 2.0, radiating=True) for a in ANGLES}

    g1 = 0.0
    for a in ANGLES:
        for k in (0, 1):
            channel = hd.holonomy_channel(a, k, source="centre", omega_max=60.0)
            exact = hd.loop_stiffness(a, k)
            g1 = max(g1, float(abs((channel["seagull"] - channel["softening"]) / exact - 1)))
    g2 = {}
    for name, base, kwargs in (("quasi_static", main, {}),
                               ("radiating", radiating, {"radiating": True})):
        for label, change in (("bisected", {"refine": 2}), ("cutoff_6", {"cutoff": 6.0}),
                              ("half_step", {"steps": 40})):
            row = run(0.3, HARMONIC, 2.0, **kwargs, **change)
            g2[f"{name}_{label}"] = abs(row["response_error"] / base[0.3]["response_error"] - 1)
    groups = (main, spherical, entering, radiating)
    g3 = max(row["symplectic"] for group in groups for row in group.values())

    def errors(group):
        return [group[a]["response_error"] for a in ANGLES]
    checks = [
        {"name": "G1_static_stiffness_by_transfer_matrix", "value": g1, "pass": bool(g1 < 1e-4)},
        {"name": "G2_mesh_cutoff_step", "value": g2, "pass": bool(max(g2.values()) < 0.05)},
        {"name": "G3_symplectic", "value": g3, "pass": bool(g3 < 1e-8)},
        {"name": "H1_grazing_contact_reads_both_quadratures",
         "value": [[main[a]["response_error"], main[a]["action_balance"]] for a in ANGLES],
         "pass": all(main[a]["response_error"] < 0.2 and main[a]["action_balance"] < 0.2
                     for a in ANGLES)},
        {"name": "H2_spherical_background_fails", "value": errors(spherical),
         "pass": min(errors(spherical)) > 0.3},
        {"name": "H3_contact_that_enters_the_neck_fails", "value": errors(entering),
         "pass": min(errors(entering)) > 0.3},
        {"name": "H4_a_background_that_radiates_spoils_it", "value": errors(radiating),
         "pass": min(errors(radiating)) > 0.3},
    ]
    failed = [c["name"] for c in checks[3:] if not c["pass"]]
    verdict = ("UNRESOLVED_GATE_FAILURE" if not all(c["pass"] for c in checks[:3]) else
               "REGISTERED_PREDICTION_FAILED" if failed else
               "HOLONOMY_READS_GRAZING_MODES_ONLY_IF_THE_BACKGROUND_IS_HELD")

    def table(group):
        return {str(a): row for a, row in group.items()}
    return {"timestamp_utc": datetime.now(timezone.utc).isoformat(),
            "protocol": "docs/holonomy_detector_prereg.md",
            "k20_x2": table(main), "k0_same_tau": table(spherical),
            "k20_x0.5": table(entering), "k20_x2_radiating": table(radiating),
            "gates": g2, "tests": checks,
            "failed_predictions": failed, "verdict_class": verdict}


def main() -> int:
    summary = run_probe()
    stamp = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ")
    out = HERE / "runs" / f"{stamp}_holonomy_detector_probe"
    out.mkdir(parents=True, exist_ok=True)
    text = json.dumps(summary, indent=1)
    (out / "probe.json").write_text(text + "\n")
    print(text)
    return 0 if summary["verdict_class"] != "UNRESOLVED_GATE_FAILURE" else 1


if __name__ == "__main__":
    raise SystemExit(main())
