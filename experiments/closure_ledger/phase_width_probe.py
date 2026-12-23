"""Run the registered phase-width test. See docs/phase_width_prereg.md.

    OPENBLAS_NUM_THREADS=1 python -m experiments.closure_ledger.phase_width_probe
"""

from __future__ import annotations

import json
import math
from datetime import datetime, timezone
from pathlib import Path

from geometrodynamics.waves import antipodal_detector as det
from geometrodynamics.waves import neck_launch as neck
from geometrodynamics.waves.phase_width import measure

ANGLES = (0.09, 0.12)
FROZEN = 1.106394


def run(a, *, cutoff=4, steps=40, refine=1, multiplier=1.0, spacing=math.pi, directions=0):
    omega, h = neck.breathing_couplings(a, "flux", cutoff=cutoff, refine=refine)
    s, v = neck.pulsed_contacts(omega, h, 2 * neck.handle_geometry(a)[0],
                                detector_frequency=2.5, steps=steps,
                                counterterm=multiplier, spacing=spacing)
    return dict(measure(s, directions=directions), E=neck.score(s, v)[0],
                symplectic=det.symplectic_defect(s))


def cases(a):
    return {
        "baseline": run(a, directions=256),
        "early": run(a, spacing=math.pi / 2),
        "bare": run(a, multiplier=0),
        "frozen": run(a, multiplier=FROZEN),
        "cutoff5": run(a, cutoff=5),
        "cutoff6": run(a, cutoff=6),
        "bisected": run(a, refine=2),
        "half_step": run(a, steps=80),
    }


def evaluate(rows):
    base = rows["baseline"]
    x = base["X"]
    gates = {
        "G1": all(r["symplectic"] < 1e-8 and r["max_bound_violation"] <= 1e-10
                  for r in rows.values()),
        "G2": abs(base["projected_X"] - x) <= 1e-7,
        "G3": all(abs(rows[case][key] - base[key]) < 0.05 * base[key]
                  for case in ("bisected", "half_step") for key in ("X", "B")),
    }
    predictions = {
        "W1": x < 0.01 and base["B"] > 0 and x < 1.51 * base["B"],
        "W2": min(rows["early"]["X"], rows["bare"]["X"]) > 50 * x,
        "W3_width": rows["frozen"]["X"] < 0.5 * x,
        "W3_response": rows["frozen"]["E"] <= base["E"],
        "W4": abs(rows["cutoff6"]["X"] - rows["cutoff5"]["X"]) < 0.02 * rows["cutoff5"]["X"],
    }
    return {"gates": gates, "predictions": predictions, "measurements": rows}


def verdict(points):
    if not all(all(point["gates"].values()) for point in points.values()):
        return "UNRESOLVED_GATE_FAILURE"
    if not all(all(point["predictions"].values()) for point in points.values()):
        return "REGISTERED_PREDICTION_FAILED"
    return "ALL_REGISTERED_PREDICTIONS_PASSED"


def run_probe():
    points = {str(a): evaluate(cases(a)) for a in ANGLES}
    return {
        "protocol": "docs/phase_width_prereg.md",
        "registration": "7a1dd9ec70c0bc5effa682de0cf782494df22c0d",
        "frozen_multiplier": FROZEN,
        "held_out": points,
        "verdict_class": verdict(points),
    }


def main():
    result = run_probe()
    stamp = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ")
    directory = Path(__file__).parent / "runs" / f"{stamp}_phase_width_probe"
    text = json.dumps(result, indent=2, allow_nan=False)
    directory.mkdir(parents=True, exist_ok=False)
    (directory / "probe.json").write_text(text + "\n")
    print(text)
    return int(result["verdict_class"] == "UNRESOLVED_GATE_FAILURE")


if __name__ == "__main__":
    raise SystemExit(main())
