"""Run with OPENBLAS_NUM_THREADS=1 python -m experiments.closure_ledger.neck_restoring_probe."""

from __future__ import annotations

import json
from datetime import datetime, timezone
from pathlib import Path

from numpy.linalg import LinAlgError

from geometrodynamics.waves import antipodal_detector as detector
from geometrodynamics.waves import neck_launch as neck
from geometrodynamics.waves import neck_restoring as action
from geometrodynamics.waves.phase_width import measure

ANGLES = (0.085, 0.115)
PULSES = (("flux", 1.5), ("flux", 3), ("uniform", 3))


def switched(a, background, duration_over_b):
    w, h = neck.breathing_couplings(a, background)
    tau = duration_over_b * neck.handle_geometry(a)[0]
    calculated = action.pulse_multiplier(w, h, tau)

    def run(multiplier, steps):
        s, v = neck.pulsed_contacts(w, h, tau, steps=steps, counterterm=multiplier,
                                    detector_frequency=neck.DETECTOR_FREQUENCY[background])
        return {"X": measure(s)["X"], "E": neck.score(s, v)[0],
                "symplectic": detector.symplectic_defect(s)}

    values = {"unit": 1., "frozen": 1.106394, "calculated": calculated}
    return {"multiplier": calculated, "steps": {
        str(n): {label: run(m, n) for label, m in values.items()} for n in (80, 160)}}


def mechanical_checks(base, fine):
    g1 = all(abs(row["C_fd"] / row["C"] - 1) < 1e-5
             and abs(row["P"] / row["P_static"] - 1) < 1e-5 for row in (base, fine))
    g2 = (all(abs(row["residual_over_L"] + 1) < 0.01
              and abs(row["target_check"] / 0.5 - 1) < 1e-5 for row in (base, fine))
          and all(abs(fine[k] / base[k] - 1) < 0.01 for k in ("C_over_P", "required_over_L"))
          and abs(fine["frequencies"][0] / base["frequencies"][0] - 1) < 0.01
          and abs(fine["first_five"] - base["first_five"]) < 1e-4
          and all(abs(x - y) < 1e-4 for x, y in zip(base["fractions"], fine["fractions"])))
    return {"G1": g1, "G2": g2,
            "R1": 1.5 < base["C_over_P"] < 3,
            "R2": (abs(base["frequencies"][0] / 2.5 - 1) < 0.01
                   and base["fractions"][0] < 0.01 and base["first_five"] < 0.05),
            "R3": base["required_over_L"] > 100}


def pulse_checks(row):
    base, fine = row["steps"]["80"], row["steps"]["160"]

    def ordering(step):
        return tuple(step["calculated"]["X"] < step[k]["X"] for k in ("unit", "frozen"))

    gate = (all(r["symplectic"] < 1e-8 for step in (base, fine) for r in step.values())
            and all(abs(fine[name][k] / base[name][k] - 1) < 0.05
                    for k in ("X", "E") for name in base)
            and ordering(base) == ordering(fine))
    return {"G3": gate, "R4": all(ordering(base))}


def verdict(checks):
    if any(not ok for case in checks for k, ok in case.items() if k.startswith("G")):
        return "UNRESOLVED_GATE_FAILURE"
    if any(not ok for case in checks for k, ok in case.items() if k.startswith("R")):
        return "REGISTERED_PREDICTION_FAILED"
    return "ALL_REGISTERED_PREDICTIONS_PASSED"


def run_probe():
    dynamic, pulses, checks = {}, {}, {}
    for a in ANGLES:
        try:
            base = action.radius_probe(a)
            fine = action.radius_probe(a, refine=2)
        except LinAlgError as exc:
            dynamic[str(a)] = {"matrix_failure": str(exc)}
            checks[str(a)] = {"G2": False}
            continue
        dynamic[str(a)] = {"base": base, "bisected": fine}
        checks[str(a)] = mechanical_checks(base, fine)
    for background, duration in PULSES:
        name = f"{background}_{duration}b"
        pulses[name] = switched(ANGLES[-1], background, duration)
        checks[name] = pulse_checks(pulses[name])
    return {"protocol": "docs/neck_restoring_prereg.md",
            "registration": "8e47172208fe98536c4fe08e6dc7f450192de459",
            "dynamic": dynamic, "switched_angle": ANGLES[-1], "switched": pulses,
            "checks": checks, "verdict_class": verdict(checks.values())}


def main():
    result = run_probe()
    stamp = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ")
    directory = Path(__file__).parent / "runs" / f"{stamp}_neck_restoring_probe"
    text = json.dumps(result, indent=2, allow_nan=False)
    directory.mkdir(parents=True, exist_ok=False)
    (directory / "probe.json").write_text(text + "\n")
    print(text)
    return int(result["verdict_class"] == "UNRESOLVED_GATE_FAILURE")


if __name__ == "__main__":
    raise SystemExit(main())
