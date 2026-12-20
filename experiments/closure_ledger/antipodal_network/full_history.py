"""Full signed-field shooting data and independent two-arm replay."""

import json
from dataclasses import replace

import numpy as np

from . import reverse_preparation as prep
from .reciprocal_storage import ArmState, I, basis
from .storage_crosscheck import reference

OUT = prep.OUT.parent / "20261218_two_time"
row = prep.orbit(0.802)
d, r = prep.launch.setup()
rs = prep.spring(d, 4.0)
m0 = row["launch"][2]
w = np.r_[(1 - m0) / I, r.omega]
birth = row["birth"]
turn = prep.launch.cycle.expansion(row["launch"], row["d"], birth)[-1].at(np.pi)
u = turn.a.p
P0 = row["launch"][0]
angles = json.loads((prep.OUT / "fixed_tight.json").read_text())["required"]["pair"]
signed, A, B, cut = basis(d)
keep = (A[0] != 0) | (A[3] != 0)
j = signed[keep]
other = np.array([np.flatnonzero(signed == -k)[0] for k in j])
m = len(j)
even = j % 2 == 0
T = np.pi - birth
a, b = np.cos(T * abs(j)), np.sin(T * abs(j))


def pair(q, p):
    return (q + 1j * p) / 2, (q - 1j * p).conj() / 2


def start(y, phases=angles):
    """Free-transport J-odd and J-even quadratures back from pi to birth."""
    x = np.zeros(len(w), complex)
    x[1:3] = prep.magnitudes(row) * np.exp(1j * np.array(phases))
    odd, e = np.ascontiguousarray(y, dtype=float).reshape(2, 2 * m).view(
        complex
    ) * np.sqrt(2)
    q = np.where(even, e, odd)
    p = np.where(even, odd, e)
    return (
        np.array([0.0, 0.0, -P0, P0]),
        x,
        a * q - b * p,
        b * q + a * p,
        np.zeros(2, complex),
    )


def state(y, phases=angles):
    t, x, q, p, z = start(y, phases)
    field = np.empty(len(signed), complex)
    field[keep], field[other] = pair(q, p)
    return ArmState(t[:2], t[2:], x, field, np.array(pair(*z)))


def reflect(s):
    rev = prep.reverse(s, signed)
    return replace(rev, q=s.q + np.array([np.pi, -np.pi]))


def join(s):
    return replace(reflect(s), field=s.field.copy())


def replay(y, tol, *, phases=angles, resonator=rs):
    def arm(initial, expanding):
        return reference(
            row,
            d,
            rtol=tol,
            rim=r,
            real_network=True,
            resonator=resonator,
            expanding=expanding,
            reflected_birth=not expanding,
            history_initial=initial,
        )

    first = arm(state(y, phases), True)
    return first, arm(join(first[1][-1]), False)


def save_field(path, y):
    np.savetxt(
        path,
        np.column_stack([j, y.reshape(2, m, 2).transpose(1, 0, 2).reshape(m, 4)]),
        delimiter=",",
        fmt=["%d"] + ["%.17g"] * 4,
        header="j,odd_re,odd_im,even_re,even_im",
    )


def load_field(path):
    data = np.loadtxt(path, delimiter=",")
    if not np.array_equal(data[:, 0], j):
        raise ValueError("wrong modes")
    return data[:, 1:].reshape(m, 2, 2).transpose(1, 0, 2).flatten()


def budget(t, s, resonator=rs):
    """Hamiltonian in physical units, oscillator actions in units of I."""
    x, f, z = s.bank, s.field, s.auxiliary
    occ = abs(f) ** 2
    hard = abs(x[0]) ** 2
    soft = np.vdot(x[1:], x[1:]).real
    aux = np.vdot(z, z).real
    mass = m0 + I * (w @ abs(x) ** 2)
    action = hard + soft + aux + occ.sum()
    C = A @ (np.exp(1j * signed * (s.q[0] + row["d"])) * f)
    ports = np.array([C[0] + C[1].conjugate(), C[3] + C[2].conjugate()])
    bank_drive = 2 * (B @ (np.exp(1j * signed * s.q[1]) * f)).real
    amplitudes = [d.source * x[0].real, (r.g @ x[1:]).real]
    coupling = I * (
        np.vdot(ports, resonator.direct @ ports).real
        + 2 * ((resonator.link @ ports).conjugate() * (z[0] + z[1].conjugate())).real
        + 2 * (bank_drive @ amplitudes)
    )
    scale = 1 - np.cos(t)
    field_energy = I * (abs(signed) @ occ)
    energy = (
        np.hypot(s.p[0], scale)
        + np.hypot(s.p[1], scale * mass)
        + field_energy
        + I * resonator.omega * aux
        + coupling
    )
    return {
        "mass": mass,
        "hard": hard,
        "soft": soft,
        "auxiliary": aux,
        "field": occ.sum(),
        "hard_field": occ[:cut].sum(),
        "action": action,
        "hard_share": hard / action,
        "soft_share": soft / action,
        "field_energy": field_energy,
        "contact_energy": coupling,
        "max_port": max(max(abs(ports)), max(abs(bank_drive))),
        "energy": energy,
        "momentum": s.p.sum() + I * (signed @ occ),
    }


def matching(s, resonator=rs):
    t = join(s)
    mid = budget(np.pi, s, resonator)
    return {
        "physical_q": max(abs(s.q[::-1] - t.q)),
        "physical_p": max(abs(s.p[::-1] - t.p)),
        "prepared_p": max(abs(s.p - [-u, u])),
        "mass": abs(mid["mass"] - 1),
        "field": max(abs(s.field - reflect(s).field)),
        "auxiliary": max(abs(s.auxiliary - t.auxiliary)),
    }


def source_test(initial, final):
    # Refer both endpoints to pi with FREE evolution. The sum/2 is
    # constant for the half-retarded plus half-advanced decomposition.
    left = np.exp(-1j * abs(signed) * T) * initial.field
    right = np.exp(1j * abs(signed) * T) * final.field
    extra = abs((left + right) / 2) ** 2
    return {
        "homogeneous_action": extra.sum(),
        "homogeneous_energy": I * (abs(signed) @ extra),
        "sourced_action": np.linalg.norm((left - right) / 2) ** 2,
        "fraction": extra.sum() / np.vdot(left, left).real,
    }


def describe(first, second, *, resonator=rs):
    initial, mid = first[1][0], first[1][-1]
    after, final = second[1][0], second[1][-1]
    start_data = budget(birth, initial, resonator)
    before = budget(np.pi, mid, resonator)
    end_data = budget(2 * np.pi - birth, final, resonator)
    glue = matching(mid, resonator)
    errors = prep.defects(final, reflect(initial))
    mirror = [prep.defects(t, reflect(s)) for s, t in zip(first[1][::-1], second[1])]
    work = 0.0
    drift = []
    samples = []
    for name, (times, states, kicks, integral) in zip(("out", "in"), (first, second)):
        for t, s, kick, delta in zip(times, states, kicks, integral):
            h = budget(t, s, resonator)
            drift.append(abs(h["energy"] - start_data["energy"] - work - delta))
            samples.append(
                dict(
                    arm=name,
                    eta=t,
                    q_c=s.q[0],
                    q_b=s.q[1],
                    p_c=s.p[0],
                    p_b=s.p[1],
                    soft_impulse=kick,
                    work=work + delta,
                    **h,
                )
            )
        work += integral[-1]
    k = row["launch"][1]
    other_action = before["soft"] + before["field"] + before["auxiliary"]
    a_ratio = (final.p[0] - after.p[0]) / (P0 - u)
    b_ratio = -second[2][-1] / k
    report = dict(
        birth=start_data,
        turn=before,
        end=end_data,
        turn_errors=glue,
        terminal_errors=errors,
        mirror_errors={key: max(v[key] for v in mirror) for key in errors},
        energy_jump=budget(np.pi, after, resonator)["energy"] - before["energy"],
        max_energy_error=max(drift),
        max_abs_momentum=max(abs(h["momentum"]) for h in samples),
        work=work,
        action_range=[
            min(h["action"] for h in samples),
            max(h["action"] for h in samples),
        ],
        phase=-np.angle(mid.bank[0]),
        other_action=other_action,
        A_ratio=a_ratio,
        B_soft_ratio=b_ratio,
        matching_pass=bool(max(*glue.values(), *errors.values()) < 1e-6),
        clean_pass=bool(
            max(
                glue["physical_q"],
                glue["physical_p"],
                glue["prepared_p"],
                glue["mass"],
                abs(before["hard"] - 1),
                other_action,
            )
            <= 0.005
        ),
        recoil_pass=bool(max(abs(a_ratio - 1), abs(b_ratio - 1)) <= 0.05),
        **source_test(initial, final),
    )
    return report, samples


def split(y, steps=32768):
    s = state(y)
    mid, e1 = prep.integrate(row, steps, initial=s, expanding=True)
    end, e2 = prep.integrate(row, steps, initial=join(mid))
    return {
        "steps": steps,
        "turn_errors": matching(mid),
        "terminal_errors": prep.defects(end, reflect(s)),
        "work_corrected_errors": [e1[2], e2[2]],
        "momentum_errors": [e1[1], e2[1]],
    }


def save(report, samples, folder):
    import csv

    (folder / "checks.json").write_text(
        json.dumps(report, indent=2, allow_nan=False) + "\n"
    )
    with (folder / "history.csv").open("w", newline="") as fp:
        writer = csv.DictWriter(fp, fieldnames=list(samples[0]), lineterminator="\n")
        writer.writeheader()
        for h in samples:
            writer.writerow(
                {key: v if key == "arm" else f"{v:.11g}" for key, v in h.items()}
            )


def recoil_check(folder):
    results = {}
    y = load_field(folder / "recoil.csv")
    for tol in (2e-12, 1e-13):
        results[str(tol)], _ = describe(*replay(y, tol))
    return results


def verify(folder):
    results = {"split": split(load_field(folder / "coarse.csv"))}
    y = load_field(folder / "birth.csv")
    for tol in (1e-10, 2e-12, 1e-13):
        results[str(tol)], samples = describe(*replay(y, tol))
    results["recoil_constrained"] = recoil_check(folder)
    save(results, samples, folder)


if __name__ == "__main__":
    import sys
    from pathlib import Path

    verify(Path(sys.argv[1]) if len(sys.argv) > 1 else OUT)
