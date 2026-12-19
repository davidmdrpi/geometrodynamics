"""Invert a clean midpoint and project the required birth onto two soft lines."""

import json

import numpy as np

from .passive_converter import OUT as PREVIOUS
from .passive_converter import launch, orbit, spring
from .reciprocal_storage import ArmState, I, basis, evolve

OUT = PREVIOUS.parent / "20261218_reverse_preparation"


def save(name, data):
    OUT.mkdir(exist_ok=True)
    (OUT / (name + ".json")).write_text(
        json.dumps(data, indent=2, allow_nan=False) + "\n"
    )


def reverse(s, j):
    # Unwrap the two mouths to the same neighbourhood of zero at birth.
    opposite = {int(k): i for i, k in enumerate(j)}
    other = [opposite[-k] for k in j]
    return ArmState(
        s.q + np.array([-np.pi, np.pi]),
        -s.p,
        s.bank.conj(),
        (-1.0) ** j * s.field[other].conj(),
        s.auxiliary[::-1].conj(),
    )


def target(row, phase):
    d, rim = launch.setup()
    j = basis(d)[0]
    history = launch.cycle.expansion(row["launch"], row["d"], row["birth"])
    turn = history[-1].at(np.pi)
    x = np.zeros(1 + len(rim.g), complex)
    x[0] = np.exp(1j * phase)
    return reverse(
        ArmState(
            np.array([turn.a.x, turn.b.x]),
            np.array([turn.a.p, turn.b.p]),
            x,
            np.zeros(len(j), complex),
            np.zeros(2, complex),
        ),
        j,
    )


def integrate(row, steps, **options):
    d, rim = launch.setup()
    return evolve(
        row,
        d,
        steps,
        rim=rim,
        real_converter=True,
        real_source=True,
        resonator=spring(d, 4.0),
        fixed_arm=True,
        **options,
    )


def defects(s, t):
    return {
        key: np.max(abs(getattr(s, key) - getattr(t, key)))
        for key in ("q", "p", "bank", "auxiliary", "field")
    }


def magnitudes(row):
    _, rim = launch.setup()
    birth = launch.cycle.expansion(row["launch"], row["d"], row["birth"])[0]
    n = ((birth.a.m - row["launch"][2]) / I - rim.omega[0]) / (
        rim.omega[1] - rim.omega[0]
    )
    return np.sqrt([1 - n, n])


def inverse(row, phase, steps, replay=True):
    d, rim = launch.setup()
    j, _, _, cut = basis(d)
    end, errors = integrate(row, steps, source_phase=phase)
    b = reverse(end, j)
    z = b.bank[1:3]
    radii = magnitudes(row)
    common = np.angle(radii @ z)
    pair = np.angle(z)

    def norm(x):
        return np.vdot(x, x).real

    omitted = norm(b.bank[3:]) + abs(b.bank[0]) ** 2 + norm(b.field) + norm(b.auxiliary)
    m0 = row["launch"][2]
    data = {
        "phase": phase,
        "steps": steps,
        "q": b.q.tolist(),
        "p": b.p.tolist(),
        "momentum_defect": (b.p - row["launch"][0] * np.array([-1, 1])).tolist(),
        "mass": m0
        + (1 - m0) * abs(b.bank[0]) ** 2
        + I * (rim.omega @ abs(b.bank[1:]) ** 2),
        "hard": abs(b.bank[0]) ** 2,
        "high_modes": norm(b.bank[3:]),
        "fundamental": (abs(z) ** 2).tolist(),
        "auxiliary": norm(b.auxiliary),
        "hard_field": norm(b.field[:cut]),
        "soft_field": norm(b.field[cut:]),
        "omitted": omitted,
        "distance_squared": omitted + norm(abs(z) - radii),
        "common": common,
        "pair": pair.tolist(),
        "errors": errors,
    }
    if replay:
        out, err = integrate(row, steps, expanding=True, initial=b)
        data["reversal"] = defects(out, target(row, phase))
        data["replay_errors"] = err
        if max(data["reversal"].values()) >= 1e-6:
            raise RuntimeError(data["reversal"])
    return data


def invert():
    row = orbit(0.802)
    for name, phase in (
        ("primary", launch.transport(row)["source_phase"]),
        ("comparison", 3 * np.pi / 8),
    ):
        pair = []
        for n in (32768, 65536):
            c = inverse(row, phase, n, replay=n == 65536)
            pair.append(c)
            print(name, c, flush=True)
            save(name, pair)


def projection(name):
    row = orbit(0.802)
    d, _ = launch.setup()
    data = json.loads((OUT / (name + ".json")).read_text())[-1]
    if data["steps"] != 65536:
        raise ValueError("finish inverse calculation first")
    return row, spring(d, 4.0), data


def continuous():
    row, res, data = projection("primary")
    d, rim = launch.setup()
    a, b = data["pair"]
    result = launch.reference(
        row,
        d,
        expanding=True,
        rtol=1e-10,
        real_network=True,
        resonator=res,
        rim=rim,
        source_phase=a,
        relative_phase=b - a,
    )
    save("continuous", result)


def series(name, kind):
    row, res, data = projection(name)
    a, b = data["pair"] if kind == "pair" else [data["common"]] * 2
    if kind == "control":
        a = b = 0.0
    runs = []
    label = name + "_" + kind
    for steps in (32768, 65536, 131072, 262144, 524288, 1048576):
        trace = []
        c = launch.forward(
            row, True, a, steps, resonator=res, relative_phase=b - a, trace=trace
        )
        c["share"] = c["hard"] / (c["hard"] + c["gaps"]["other"])
        c["phase_gap"] = (
            abs(np.angle(np.exp(2j * (c["source_phase"] - data["phase"])))) / 2
        )
        launch.report(label, c)
        runs.append(c)
        save(label, {"phases": [a, b], "runs": runs})
        if (
            len(runs) > 1
            and launch.distance(*runs[-2:]) < 0.005
            and c["errors"][1] < 1e-8
            and c["errors"][2] < 2e-5
        ):
            keys = (
                "eta",
                "stored",
                "forward",
                "backward",
                "hard",
                "auxiliary",
                "source",
                "action",
            )
            np.savetxt(
                OUT / (label + ".csv"),
                [[x[k] for k in keys] for x in trace[::4]],
                delimiter=",",
                header="time,bank,soft_plus,soft_minus,hard_field,auxiliary,hard_bank,total",
                comments="",
                fmt="%.10g",
            )
            return
    raise RuntimeError("unresolved " + label)


if __name__ == "__main__":
    invert()
    continuous()
    for release in ("primary", "comparison"):
        for kind in ("pair", "common"):
            series(release, kind)
    series("primary", "control")
