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
from scipy.interpolate import CubicSpline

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


def budget(S, omega, v, frequency) -> dict:
    """Action and energy for z = exp(i alpha) v of unit action, averaged over alpha.

    ``external_work`` is inferred from the two energy changes. For shells it is done by whatever
    moves the charges, for the geometric control by whatever switches the coupling.
    (The first two archived runs call it ``work_by_charges``.)
    """
    zero = np.zeros_like(v)
    field, detector = np.mean([det.energy_change(S, omega, state, frequency)
                               for state in (np.r_[v, zero], np.r_[zero, v])], axis=0).tolist()
    gain, loss = det.packet_transfer(S, v)
    return {"field_energy_change": field, "detector_energy_gain": detector,
            "external_work": field + detector,
            "detector_action_gain": float(gain.mean()), "gain_over_phase": gain.tolist(),
            "field_action_loss": float(loss.mean()),
            "largest_gain_of_any_packet": float(np.linalg.eigvalsh(det.response_form(S))[-1])}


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
            **budget(S, one["omega"], v, frequency),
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


def direct_difference(built, triples: int, angle: float = math.pi / 4) -> float:
    """Largest difference of the simulated and the dephasing-only detector action, over sin^2.

    Unlike the two errors against the target, it does not saturate. Proposed in review.
    """
    one, frequency = built
    S, _ = fd.flux_contacts(one, frequency, angle=angle / triples)
    row = fd.dephased_response(one, frequency, angle, triples)
    ideal = np.array([np.r_[row.real, -row.imag], np.r_[row.imag, row.real]])
    form = det.response_form(np.linalg.matrix_power(S, triples)) - ideal.T @ ideal
    return float(np.max(np.abs(np.linalg.eigvalsh(form)))) / math.sin(angle) ** 2


def modal_amplitudes(one, frequency: float, angle: float, triples: int, keep: int) -> np.ndarray:
    """Final z = q + ip of the detector for the packets v and iv, cut to the first ``keep`` modes.

    v is taken from the same basis as the map, because the signs of the modes are arbitrary.
    """
    S, v = fd.flux_contacts(one, frequency, angle=angle / triples)
    S, m = np.linalg.matrix_power(S, triples), len(v)
    v = np.where(np.arange(m) < keep, v, 0.0)
    q, p = S[m], S[2 * m + 1]
    return np.array([(q[k] + 1j * p[k]) @ v for k in (slice(0, m), slice(m + 1, 2 * m + 1))])


def grid_run(a: float, modes, one, angle: float, triples: int, cells_per_b: int, *, frequency: float = 2.5,
             duration: float = 2.0, spacing: float = math.pi, balanced: bool = True, project=None) -> dict:
    """The packets v and iv through all 3 N contacts, from phi(s, t), Pi and theta on a uniform grid.

    Leapfrog, for zeta = 1. The modes enter only through the initial field, and the loop integral is
    the closed form. ``amplitudes`` is the final z = q + ip of the detector for the two packets.

    ``balanced=False`` drops the source that cancels ``Phi^2`` in the scalar equation. The even field
    ``u = g phi_even`` then obeys its own wave equation with Z = 1 + u + g phi_odd, driven by
    ``(g Phi)^2 / (2 rho^3 Z^2)``, and the odd waves and the holonomy move on that background. u depends
    on the schedule only, not on g or on the packet. ``project`` (modes) adds the field's final action.
    """
    b, S = handle_geometry(a)
    length = S + math.pi / 2 - a
    n = round(length * cells_per_b / b)
    h, s = length / n, np.linspace(0, length, n + 1)

    def cubed(x):
        return np.where(x < S, np.hypot(x, b), np.sin(np.minimum(a + np.maximum(x - S, 0), math.pi / 2))) ** 3
    here, link = cubed(s), cubed((s[1:] + s[:-1]) / 2) / h ** 2
    right, left = np.r_[link, 0] / here, np.r_[0, link] / here
    potential = np.where(s < S, 0.0, 2.25)
    centre = right + left + potential                                         # odd: zero at both ends
    even_right, even_left = right.copy(), left.copy()                         # even: no slope at both ends
    even_right[0], even_left[-1] = 2 * right[0], 2 * left[-1]
    even_centre = even_right + even_left + potential
    weight = 2 * h * np.r_[0.5, np.ones(n - 1), 0.5]                           # trapezium rule for the full loop
    loop = 2 * S / (b * b * math.sin(a)) + math.cos(a) / math.sin(a) ** 2 - math.log(math.tan(a / 2))
    tau, omega = duration * b, modes["omega"]
    v, norm = fd.contact_vector(one, frequency)
    each, scale = angle / triples, math.sqrt(loop / frequency)
    size = [x / norm * scale for x in (math.tan(each / 2), math.sin(each), math.tan(each / 2))]

    def sample(basis):
        nodes, first = np.unique(np.r_[0, basis["s"], length], return_index=True)
        zero = 0 * basis["omega"]
        return CubicSpline(nodes, np.vstack([zero, basis["phi"], zero])[first])(s)
    start, shape = np.array([v, 1j * v]) * np.exp(4j * omega * tau), sample(modes)      # at t = -4 tau
    phi, velocity = (start.real / np.sqrt(omega)) @ shape.T, (start.imag * np.sqrt(omega)) @ shape.T
    u, u_velocity, reach = np.zeros(n + 1), np.zeros(n + 1), [0.0, 0.0]
    flux_round, theta, t = np.zeros(2), np.zeros(2), -4 * tau
    steps = math.ceil(3 * spacing * triples / (0.9 * h))
    dt = 3 * spacing * triples / steps
    near = slice(0, int(np.searchsorted(s, 4.5 * b)))                         # the shells stay inside
    s_near, cube = s[near], here[near]

    def force():
        f, drive, inductance = np.zeros_like(phi), 0.0, loop
        f[:, 1:-1] = right[1:-1] * phi[:, 2:] + left[1:-1] * phi[:, :-2] - centre[1:-1] * phi[:, 1:-1]
        if not balanced:
            drive = -even_centre * u
            drive[:-1] += even_right[:-1] * u[1:]
            drive[1:] += even_left[1:] * u[:-1]
            inductance = loop + np.sum(weight * (1 / (1 + u) - 1) / here)
        k = round(t / spacing)
        since = t - k * spacing
        if not (0 <= k < 3 * triples and abs(since) <= 4 * tau * (1 + 1e-9)):
            return f, inductance * flux_round, drive
        flux = size[k % 3] * fd.shell_flux(s_near, 2 * b * math.exp(-since ** 2 / 2 / tau ** 2), b / 4, -1)
        z = 1 + u[near]
        f[:, near] += (np.outer(flux_round, flux / z ** 2) - flux ** 2 / z ** 3 * phi[:, near]) / cube ** 2
        if not balanced:
            drive[near] += flux ** 2 / (2 * cube ** 2 * z ** 2)
        return f, inductance * flux_round - 2 * h * phi[:, near] @ (flux / cube / z ** 2), drive
    f, g, drive = force()
    velocity, theta, u_velocity = velocity + dt / 2 * f, theta + dt / 2 * g, u_velocity + dt / 2 * drive
    for step in range(steps):
        phi += dt * velocity
        flux_round = flux_round - dt * frequency ** 2 / loop * theta
        t += dt
        if not balanced:
            u += dt * u_velocity
            if step % 8 == 0:
                reach = [min(reach[0], float(u.min())), max(reach[1], float(u.max()))]
        f, g, drive = force()
        kick = dt if step < steps - 1 else dt / 2
        velocity += kick * f
        theta = theta + kick * g
        u_velocity = u_velocity + kick * drive
    result = {"amplitudes": (flux_round * scale - 1j * theta / scale) * np.exp(-4j * frequency * tau)}
    if not balanced:
        result["g_phi_even"] = reach
        result["g2_even_energy"] = float(np.sum(weight * here * (u_velocity ** 2 + potential * u ** 2)) / 2
                                         + h * np.sum(link * np.diff(u) ** 2))
    if project is not None:
        root, onto = np.sqrt(project["omega"]), (weight * here)[:, None] * sample(project)
        parts = (phi @ onto * root) ** 2 + (velocity @ onto / root) ** 2
        result["field_action"] = float(np.mean(np.sum(parts, axis=1)))
    return result


def grid_check(cells=(16, 32, 64), triples: int = 8) -> dict:
    """Relative difference of the complex detector amplitude after all contacts, |grid - modal| / |modal|."""
    a, angle = 0.12, math.pi / 4
    b = handle_geometry(a)[0]
    modes = fd.spherical_modes(a, -1, 4 / b)
    one = fd.contact(a, modes, 2 * b, steps=40)
    fine = fd.contact(a, fd.spherical_modes(a, -1, 8 / b), 2 * b, steps=80)
    modal = {name: modal_amplitudes(x, 2.5, angle, triples, len(one["omega"]))
             for name, x in (("cutoff_4", one), ("cutoff_8", fine))}
    rows = {}
    for count in cells:
        z = grid_run(a, modes, one, angle, triples, count)["amplitudes"]
        rows[str(count)] = {"detector_action_gain": float(np.mean(np.abs(z) ** 2)),
                            **{f"against_{name}": (np.abs(z - x) / np.abs(x)).tolist()
                               for name, x in modal.items()}}
    return {"contacts": 3 * triples, "packet": "v, at phases 0 and pi/2",
            "metric": "|z_grid - z_modal| / |z_modal|, z = q + ip of the detector at t = 3 pi N",
            "modal_detector_action_gain": {name: float(np.mean(np.abs(x) ** 2)) for name, x in modal.items()},
            "by_cells_per_b": rows}


def without_the_balancing_source() -> dict:
    """The share moved when the even scalar waves evolve freely, and the energy left in them.

    That energy is fixed by the schedule up to ``g^2``, like the electrostatic loan.
    """
    a, angle = 0.12, math.pi / 4
    b = handle_geometry(a)[0]
    modes, project = fd.spherical_modes(a, -1, 4 / b), fd.spherical_modes(a, -1, 8 / b)
    short = fd.contact(a, modes, 2 * b, steps=40)
    x, triples, w, spacing = RETUNED[-1]
    longer = fd.contact(a, modes, x * b, steps=max(40, 10 * x), distance=2 / x)
    rows = {}
    for name, one, count, cells, kw in (
            ("registered_N8", short, 8, 32, {}), ("registered_N16", short, 16, 32, {}),
            ("longer_contact", longer, triples, 8, dict(frequency=w, duration=x, spacing=spacing * math.pi)),
            ("longer_contact_retuned", longer, triples, 8,
             dict(frequency=2.5144, duration=x, spacing=spacing * math.pi))):
        frequency = kw.get("frequency", 2.5)
        run = grid_run(a, modes, one, angle, count, cells, balanced=False, project=project, **kw)
        share = float(np.mean(np.abs(run["amplitudes"]) ** 2))
        loan = run["g2_even_energy"] / (frequency * share)
        rows[name] = {"triples": count, "frequency": frequency, "cells_per_b": cells,
                      "detector_action_gain": share, "field_action_loss": 1 - run["field_action"],
                      "g_phi_even": run["g_phi_even"], "even_energy_over_gain_times_g2J": loan,
                      "even_energy_over_gain_at_g_phi_1": loan * fd.packet_amplitude(one, frequency) ** 2}
    return rows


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

    # Net external work and the electrostatic loan, both over the detector's energy gain.
    energy = {}
    x, n, w, spacing = RETUNED[-1]
    for name, one, frequency, count, gap in (("registered_N8", odd[0], 2.5, 8, math.pi),
                                             ("registered_N16", odd[0], 2.5, 16, math.pi),
                                             ("longer_contact", longer(x), w, n, spacing * math.pi)):
        row = score((one, frequency), angle=full, triples=count, spacing=gap)
        gained, amplitude = row["detector_energy_gain"], fd.packet_amplitude(one, frequency)
        loan = fd.shell_energy(one, frequency, full / count) / gained
        v = fd.contact_vector(one, frequency)[0]
        energy[name] = {
            "detector_action_gain": row["detector_action_gain"],
            "field_action_loss": row["field_action_loss"],
            "packet_energy": float(v ** 2 @ one["omega"]),
            "external_work_over_gain": row["external_work"] / gained,
            "frequency_gap_over_gain": 1 - float(v ** 2 @ one["omega"]) / frequency,
            "peak_loan_over_gain_times_g2J": loan,
            "packet_amplitude_over_sqrt_J": amplitude,
            "peak_loan_over_gain_at_g_phi_1": loan * amplitude ** 2}
    return {"G1_against_bisected_reference": reference, "weak_by_zeta": weak,
            "curves_a_0.12": curves, "longer_contacts_a_0.12": slow, "retuned_a_0.12": retuned,
            "direct_difference_a_0.12": {str(n): direct_difference(odd, n) for n in TRIPLES},
            "energy_a_0.12": energy, "grid_a_0.12_N8": grid_check(),
            "grid_a_0.12_N1": grid_check(cells=(16, 32), triples=1),
            "without_balancing_source_a_0.12": without_the_balancing_source()}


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
