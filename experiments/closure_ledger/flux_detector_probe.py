#!/usr/bin/env python
"""Can a neutral field and a flux that cannot radiate make the holonomy a detector?

Protocol: docs/flux_detector_prereg.md (P1-P7, gates G1-G3).
Results: docs/flux_detector.md.  The section "after_registration" is exploratory.

    python -m experiments.closure_ledger.flux_detector_probe
"""

from __future__ import annotations

import json
import math
from datetime import datetime, timezone
from pathlib import Path

import numpy as np

from geometrodynamics.waves import antipodal_detector as det
from geometrodynamics.waves import flux_detector as fd
from geometrodynamics.waves import neck_launch as nl
from geometrodynamics.waves import phase_width as pw
from geometrodynamics.waves.antipodal_complex_structure import handle_geometry, handle_spectrum
from geometrodynamics.waves.holonomy_detector import mode_response

HERE = Path(__file__).resolve().parent
ANGLES = (0.08, 0.1, 0.12)
WEAK = 1e-3
TRIPLES = tuple(2 ** n for n in range(10))
# Found by a local search over the detector frequency and the spacing: tau / b, N, w_d, spacing / pi.
RETUNED = ((2, 16, 2.5147, 1.00041), (4, 32, 2.5052, 1.00007), (8, 32, 2.5036, 0.99992),
           (16, 32, 2.5072, 1.00003))


def build(a: float, kind: str, *, cutoff: float = 4.0, refine: int = 1, steps: int = 20):
    """``(contact, detector frequency)`` for "odd", "even" or "geometric"."""
    b = handle_geometry(a)[0]
    reflection = 1 if kind == "even" else -1
    modes = fd.spherical_modes(a, reflection, cutoff / b, refine=refine)
    one = fd.contact(a, modes, 2 * b, steps=steps,
                     kind="geometric" if kind == "geometric" else "shells")
    return one, fd.FREQUENCY[reflection]


def energy(S, omega, v, frequency) -> dict:
    """Energy budget for z = exp(i alpha) v of unit action, averaged over alpha."""
    zero = np.zeros_like(v)
    field, detector = np.mean([det.energy_change(S, omega, state, frequency)
                               for state in (np.r_[v, zero], np.r_[zero, v])], axis=0).tolist()
    return {"field_energy_change": field, "detector_energy_gain": detector,
            "work_by_charges": field + detector}


def coherence_mismatch(built, triples: int) -> float:
    """Simulated weak response against the coherence formula, |A| and |B| mode by mode."""
    one, frequency = built
    S, _ = fd.flux_contacts(one, frequency, angle=WEAK / triples)
    S = np.linalg.matrix_power(S, triples)
    m = len(one["omega"])
    q, p = S[m], S[2 * m + 1]
    qq, qp, pq, pp = q[:m], q[m + 1:2 * m + 1], p[:m], p[m + 1:2 * m + 1]
    linear, conjugate = (qq + pp + 1j * (pq - qp)) / 2, (qq - pp + 1j * (pq + qp)) / 2
    A, B = fd.first_order_response(one, frequency, triples)
    off = np.r_[np.abs(linear) / WEAK - np.abs(A), np.abs(conjugate) / WEAK - np.abs(B)]
    return float(np.linalg.norm(off) / np.linalg.norm(A))


def score(built, *, angle: float, zeta: float = 1.0, triples: int = 1,
          spacing: float = math.pi) -> dict:
    one, frequency = built
    S, v = fd.flux_contacts(one, frequency, zeta=zeta, angle=angle / triples, spacing=spacing)
    S = np.linalg.matrix_power(S, triples)
    size, ratio, overlap = mode_response(S, v)
    error, balance = nl.score(S, v, angle)
    scale = math.sin(angle) ** 2
    return {"relative_error": error / scale, "relative_balance": balance / scale,
            "relative_mixing": pw.measure(S)["B"] / scale,
            **energy(S, one["omega"], v, frequency),
            "size_over_angle": size / angle, "antilinear_over_linear": ratio, "overlap": overlap,
            "relative_symplectic": det.symplectic_defect(S) / float(np.max(np.abs(S))) ** 2}


def run_probe() -> dict:
    built = {(a, kind): build(a, kind) for a in ANGLES for kind in ("odd", "even", "geometric")}
    weak = {kind: {a: score(built[a, kind], angle=WEAK) for a in ANGLES}
            for kind in ("odd", "even", "geometric")}
    # Full strength is stiff, so it uses half the time step.
    fine = {(a, kind): build(a, kind, steps=40) for a in ANGLES for kind in ("odd", "geometric")}
    full = {name: {a: score(fine[a, kind], angle=math.pi / 4, zeta=zeta) for a in ANGLES}
            for name, kind, zeta in (("linear_Z", "odd", 1.0), ("linear_inverse_Z", "odd", 0.0),
                                     ("geometric", "geometric", 1.0))}

    repeated = {n: score(fine[0.12, "odd"], angle=math.pi / 4, triples=n) for n in TRIPLES}

    dephasing = {n: fd.dephasing_error(*fine[0.12, "odd"], math.pi / 4, n) for n in TRIPLES}
    mismatch = {n: coherence_mismatch(fine[0.12, "odd"], n) for n in TRIPLES}
    best = min(TRIPLES, key=lambda n: repeated[n]["relative_error"])
    one, frequency = fine[0.12, "odd"]
    defect = np.angle(np.exp(3j * math.pi * (one["omega"] - frequency)))
    spread = float(np.linalg.norm(fd.contact_vector(one, frequency)[0] * defect))

    g1 = 0.0
    for a in ANGLES:
        omega = built[a, "odd"][0]["omega"]
        limit = 0.5 / handle_geometry(a)[0]
        known = [w for w, p in handle_spectrum(a, 0, omega_max=limit) if p < 0]
        g1 = max(g1, float(np.max(np.abs(omega[:len(known)] / known - 1))))
    g2 = {}
    for label, change in (("bisected", {"refine": 2}), ("cutoff_5", {"cutoff": 5.0}),
                          ("half_step", {"steps": 40})):
        for kind in ("odd", "geometric"):
            row = score(build(0.12, kind, **change), angle=WEAK)
            g2[f"weak_{kind}_{label}"] = abs(row["relative_error"]
                                            / weak[kind][0.12]["relative_error"] - 1)
        finer = build(0.12, "odd", **{"steps": 40, **({"steps": 80} if "steps" in change else change)})
        for n in {best, max(TRIPLES)}:
            row = score(finer, angle=math.pi / 4, triples=n)
            g2[f"repeated_{n}_{label}"] = abs(row["relative_error"]
                                             / repeated[n]["relative_error"] - 1)
    rows = [row for group in (*weak.values(), *full.values(), repeated) for row in group.values()]
    g3 = max(row["relative_symplectic"] for row in rows)

    def errors(group):
        return [group[a]["relative_error"] for a in ANGLES]
    checks = [
        {"name": "G1_mode_frequencies", "value": g1, "pass": bool(g1 < 1e-7)},
        {"name": "G2_mesh_cutoff_step", "value": g2, "pass": bool(max(g2.values()) < 0.05)},
        {"name": "G3_relative_symplectic", "value": g3, "pass": bool(g3 < 1e-8)},
        {"name": "P1_weak_moving_shells_read_the_field", "value": errors(weak["odd"]),
         "pass": max(errors(weak["odd"])) < 0.15},
        {"name": "P2_weak_geometric_contact_reads_the_field", "value": errors(weak["geometric"]),
         "pass": max(errors(weak["geometric"])) < 0.15},
        {"name": "P3_even_flux_does_worse", "value": errors(weak["even"]),
         "pass": all(e > o for e, o in zip(errors(weak["even"]), errors(weak["odd"])))},
        {"name": "P4_full_strength_fails_for_every_square",
         "value": {name: errors(group) for name, group in full.items()},
         "pass": min(min(errors(group)) for group in full.values()) > 0.6},
        {"name": "P5_many_weak_contacts_do_not_add_up",
         "value": [repeated[n]["relative_error"] for n in TRIPLES],
         "pass": min(repeated[n]["relative_error"] for n in TRIPLES) > 0.3},
        {"name": "P6_weak_response_follows_the_coherence_formula", "value": list(mismatch.values()),
         "pass": max(mismatch.values()) < 0.02},
        {"name": "P7_at_512_triples_only_dephasing_is_left",
         "value": [repeated[512]["relative_error"], dephasing[512]],
         "pass": abs(repeated[512]["relative_error"] - dephasing[512]) < 0.05},
    ]
    failed = [c["name"] for c in checks[3:] if not c["pass"]]
    verdict = ("UNRESOLVED_GATE_FAILURE" if not all(c["pass"] for c in checks[:3]) else
               "REGISTERED_PREDICTION_FAILED" if failed else
               "NEUTRAL_FIELD_READ_WEAKLY_WITHOUT_RADIATION_BUT_NOT_AT_FULL_STRENGTH")

    def table(groups):
        return {name: {str(a): row for a, row in group.items()} for name, group in groups.items()}
    return {"timestamp_utc": datetime.now(timezone.utc).isoformat(),
            "protocol": "docs/flux_detector_prereg.md", "weak": table(weak), "full": table(full),
            "repeated_a_0.12": {str(n): {**row, "dephasing_alone": dephasing[n],
                                         "coherence_mismatch": mismatch[n]}
                                for n, row in repeated.items()},
            "best_triples": best, "rms_phase_defect_per_triple": spread,
            "tests": checks, "failed_predictions": failed, "verdict_class": verdict}


def after_registration() -> dict:
    """Exploratory: what limits the transfer.  Nothing here changes the verdict."""
    full, a = math.pi / 4, 0.12
    b = handle_geometry(a)[0]

    reference = 0.0
    for angle in ANGLES:
        limit = 0.5 / handle_geometry(angle)[0]
        known = [w for w, p in handle_spectrum(angle, 0, omega_max=limit, refine=2) if p < 0]
        omega = fd.spherical_modes(angle, -1, 8 * limit)["omega"][:len(known)]
        reference = max(reference, float(np.max(np.abs(omega / known - 1))))

    weak = {}
    for angle in (0.08, 0.12):
        odd = build(angle, "odd")
        weak[str(angle)] = {str(zeta): score(odd, angle=WEAK, zeta=zeta) for zeta in (1.0, 0.5, 0.0)}

    odd = build(a, "odd", steps=40)
    ideal = (dict(odd[0], omega=2.5 + 2.0 * np.arange(len(odd[0]["omega"]))), 2.5)
    curves = {"perfect_returns": {str(n): score(ideal, angle=full, triples=n) for n in TRIPLES},
              "no_square": {str(n): score(odd, angle=full, zeta=0.0, triples=n) for n in TRIPLES}}

    modes = fd.spherical_modes(a, -1, 4 / b)

    def longer(x):                                    # same shells and largest separation 2b
        return fd.contact(a, modes, x * b, steps=max(40, 10 * x), distance=2 / x)
    slow = {}
    for x, counts in ((2, (4, 8, 16)), (4, (16, 32, 64)), (8, (16, 32, 64)), (16, (32, 64, 128))):
        one = longer(x)
        v = fd.contact_vector(one, 2.5)[0]
        slow[str(x)] = {"mean_frequency": float(v ** 2 @ one["omega"]),
                        "modes_read": float(1 / np.sum(v ** 4)),
                        "runs": {str(n): {**score((one, 2.5), angle=full, triples=n),
                                          "dephasing_alone": fd.dephasing_error(one, 2.5, full, n)}
                                 for n in counts}}
    retuned = [{"duration_over_b": x, "triples": n, "frequency": w, "spacing_over_pi": spacing,
                **score((longer(x), w), angle=full, triples=n, spacing=spacing * math.pi)}
               for x, n, w, spacing in RETUNED]
    return {"G1_against_bisected_reference": reference, "weak_by_zeta": weak,
            "curves_a_0.12": curves, "longer_contacts_a_0.12": slow, "retuned_a_0.12": retuned}


def main() -> int:
    summary = run_probe()
    summary["after_registration"] = after_registration()
    stamp = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ")
    out = HERE / "runs" / f"{stamp}_flux_detector_probe"
    out.mkdir(parents=True, exist_ok=True)
    text = json.dumps(summary, indent=1)
    (out / "probe.json").write_text(text + "\n")
    print(text)
    return 0 if summary["verdict_class"] != "UNRESOLVED_GATE_FAILURE" else 1


if __name__ == "__main__":
    raise SystemExit(main())
