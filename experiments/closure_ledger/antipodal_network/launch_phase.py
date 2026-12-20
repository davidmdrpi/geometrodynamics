"""Antipodal phase transport and a forward field test of the midpoint."""

import json
from functools import lru_cache

import numpy as np
from scipy.integrate import quad

from . import rim_force as rim
from .reciprocal_storage import I, cycle, evolve, orbit
from .storage_crosscheck import reference

OUT = rim.OUT.parent / "20261212_launch_phase"


def save(name, obj):
    OUT.mkdir(exist_ok=True, parents=True)
    (OUT / (name + ".json")).write_text(
        json.dumps(obj, indent=2, allow_nan=False) + "\n"
    )


def transport(row, phase=0.0):
    catch = cycle.expansion(row["launch"], row["d"], row["birth"])[-1].a
    hard = (1 - row["launch"][2]) / I

    def rate(t):
        return cycle.scale(t) ** 2 * catch.m / cycle.H(t, catch.p, catch.m)

    tau = quad(rate, catch.t, np.pi, epsabs=1e-13, epsrel=1e-13)[0]
    x, w = np.polynomial.legendre.leggauss(64)
    half = (np.pi - catch.t) / 2
    check = half * (w @ rate(catch.t + half * (1 + x)))
    h = (-1j) ** 3 * np.exp(1j * (phase - hard * tau))
    return {
        "catch": catch.t,
        "tau": tau,
        "quadrature_delta": abs(check - tau) * hard,
        "hard_line": hard,
        "advance": hard * tau,
        "source_phase": np.angle(h.conjugate()),
    }


@lru_cache
def setup():
    return rim.h.balanced(), rim.force(64, real_force=True)


def forward(row, real, phase, steps, *, resonator=None, relative_phase=0.0, trace=None):
    d, force = setup()
    r = evolve(
        row,
        d,
        steps,
        rim=force,
        real_source=real,
        real_converter=real,
        expanding=True,
        resonator=resonator,
        relative_phase=relative_phase,
        trace=trace,
        source_phase=phase,
    )
    turn = cycle.expansion(row["launch"], row["d"], row["birth"])[-1].at(np.pi)
    gaps = {
        "antipode": abs(r["x_A"] - r["x_B"] - np.pi),
        "momentum": abs(r["p_A"] + r["p_B"]),
        "prepared_p": max(abs(r["p_A"] - turn.a.p), abs(r["p_B"] - turn.b.p)),
        "mass": abs(r["mass"] - 1),
        "hard": abs(r["hard"] - 1),
        "other": r["soft"] + r["field"] + r.get("auxiliary", 0),
    }
    return {
        **r,
        "gaps": gaps,
        "screen": bool(max(gaps.values()) <= 0.005),
        "source_phase": -r["hard_phase"],
    }


def contract(row, real, phase, steps):
    d, force = setup()
    case = evolve(
        row,
        d,
        steps,
        rim=force,
        real_source=real,
        real_converter=real,
        source_phase=phase,
    )
    v = case["reunion"]
    share = v["stored"] / v["action"]
    passed = (
        share >= 0.90
        and case["share_min"] >= 0.90
        and abs(v["A_ratio"] - 1) <= 0.05
        and abs(v["catch_ratio"] - 1) <= 0.05
    )
    return {
        "phase": phase,
        "steps": steps,
        "reunion": v,
        "share": share,
        "minimum": case["share_min"],
        "old_minimum": case["dwell_min"],
        "pass": bool(passed),
        "errors": case["errors"],
    }


def report(label, c):
    if "hard_phase" in c:
        print(
            label,
            c["steps"],
            [float(c[k]) for k in ("hard", "soft", "field", "source_phase")],
            c["errors"],
            flush=True,
        )
    else:
        v = c["reunion"]
        print(
            label,
            c["steps"],
            [
                round(float(k), 7)
                for k in (
                    c["phase"],
                    c["share"],
                    c["minimum"],
                    v["A_ratio"],
                    v["catch_ratio"],
                    v["action"],
                )
            ],
            c["errors"],
            flush=True,
        )


def dynamical():
    row = orbit(0.802)
    results = []
    for phase in (0.0, np.pi / 2):
        for real in (True, False):
            pair = []
            for n in (32768, 65536):
                c = forward(row, real, phase, n)
                report((phase, real), c)
                pair.append(c)
            results.append({"real": real, "birth_phase": phase, "runs": pair})
            save("expansion", results)


def impulse():
    results = []
    for speed, phi in [(0.802, 0.0), (0.802, np.pi / 2), (0.796, 0.0), (0.808, 0.0)]:
        row = orbit(speed)
        rule = transport(row, phi)
        for real in (True, False):
            pair = []
            for n in (32768, 65536):
                c = contract(row, real, rule["source_phase"], n)
                report((speed, phi, real), c)
                pair.append(c)
            results.append(
                {
                    "speed": speed,
                    "real": real,
                    "birth_phase": phi,
                    "transport": rule,
                    "runs": pair,
                }
            )
            save("impulse", results)


def rescore(real=False):
    row = orbit(0.802)
    results = []
    for i in range(8):
        c = contract(row, real, i * np.pi / 8, 32768)
        report(i, c)
        results.append(c)
    save("real_scan" if real else "rescore", results)


def static():
    save(
        "static",
        reference(
            orbit(0.802),
            rim.h.balanced(),
            rtol=1e-11,
            rim=rim.force(64, static=True, real_force=True),
        ),
    )


def distance(a, b):
    if "hard_phase" in a:
        diff = abs(np.angle(np.exp(1j * (a["hard_phase"] - b["hard_phase"]))))
        return max(
            diff,
            *(
                abs(a[k] - b[k])
                for k in ("hard", "soft", "field", "mass", "x_A", "x_B", "p_A", "p_B")
            ),
        )
    return max(
        abs(a["share"] - b["share"]),
        abs(a["minimum"] - b["minimum"]),
        *(abs(a["reunion"][k] - b["reunion"][k]) for k in ("A_ratio", "catch_ratio")),
    )


def refine(name):
    records = json.loads((OUT / (name + ".json")).read_text())
    for case in records:
        pair = case["runs"]
        row = orbit(case.get("speed", 0.802))
        for n in (131072, 262144, 524288):
            if distance(*pair[-2:]) < 0.005 and pair[-1]["errors"][2] < 2e-5:
                break
            if name == "expansion":
                c = forward(row, case["real"], case["birth_phase"], n)
            else:
                c = contract(row, case["real"], pair[-1]["phase"], n)
            report((name, case["real"]), c)
            pair.append(c)
        if (
            distance(*pair[-2:]) >= 0.005
            or pair[-1]["errors"][2] >= 2e-5
            or pair[-1]["errors"][1] >= 1e-8
        ):
            raise RuntimeError("unresolved refinement")
    save(name, records)


def restarts():
    records = json.loads((OUT / "expansion.json").read_text())
    out = []
    for case in records:
        row = orbit(0.802)
        phi = case["runs"][-1]["source_phase"]
        pair = []
        for n in (32768, 65536):
            c = contract(row, case["real"], phi, n)
            report(("phase only", case["real"]), c)
            pair.append(c)
        out.append(
            {"real": case["real"], "birth_phase": case["birth_phase"], "runs": pair}
        )
    save("restart", out)
    refine("restart")


def independent():
    row = orbit(0.802)
    d, force = setup()
    opts = {"rim": force, "real_network": True, "rtol": 1e-9}
    early = reference(row, d, expanding=True, **opts)
    print("continuous expansion", early, flush=True)
    late = reference(row, d, source_phase=transport(row)["source_phase"], **opts)
    print("continuous contraction", late, flush=True)
    save("continuous", {"expansion": early, "impulse": late})


def isolate():
    """Post-protocol diagnostic at the same phase. Change one port at a time."""
    row = orbit(0.802)
    d, force = setup()
    phi = transport(row)["source_phase"]
    controls = []
    for source, converter in (
        (False, False),
        (True, False),
        (False, True),
        (True, True),
    ):
        trace = []
        result = evolve(
            row,
            d,
            65536,
            rim=force,
            real_source=source,
            real_converter=converter,
            source_phase=phi,
            trace=trace,
        )
        v = result["reunion"]
        end = result["after"]
        record = {
            "source": source,
            "converter": converter,
            "share": v["stored"] / v["action"],
            "minimum": result["share_min"],
            "reunion": v,
            "after": end,
            "errors": result["errors"],
        }
        print(source, converter, record["share"], record["minimum"], end, flush=True)
        controls.append(record)
        if source and converter:
            data = [x for x in trace if x["eta"] > 5.15]
            keys = ["eta", "source", "hard", "backward", "forward", "stored", "action"]
            np.savetxt(
                OUT / "dwell.csv",
                [[x[k] for k in keys] for x in data],
                delimiter=",",
                header=",".join(keys),
                comments="",
                fmt="%.12g",
            )
    save("isolate", controls)


if __name__ == "__main__":
    dynamical()
    refine("expansion")
    impulse()
    refine("impulse")
    rescore()
    rescore(True)
    restarts()
    static()
    independent()
    isolate()
