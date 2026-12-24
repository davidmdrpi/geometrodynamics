"""The neck may slide in its support: Einstein's equations, the energy function, and the runaway below k = 1."""

import json
import math
import re
from pathlib import Path

import numpy as np
import pytest
import sympy as sp

from experiments.closure_ledger import sliding_neck_probe as probe
from geometrodynamics.waves import light_beams as lb

ROOT = Path(__file__).resolve().parents[1]
PROTOCOL = (ROOT / "docs/sliding_neck_prereg.md").read_text()
REPORT = (ROOT / "docs/light_beams.md").read_text()


@pytest.fixture(scope="module")
def p():
    return lb.plan(0.25, ratio=5.0)


def test_a_neck_at_rest_lets_no_net_energy_through():
    """G_ts = 3 rho' (dA/dt) / (A rho) for fixed radii, so the flow vanishes where rho' = 0."""
    t, s, x, y, z = q = sp.symbols("t s x y z")
    rho = sp.Function("rho")(s)
    A, N = (sp.Function(name)(t, s) for name in "AN")
    g = sp.diag(-N ** 2, A ** 2, rho ** 2, rho ** 2 * sp.sin(x) ** 2, rho ** 2 * sp.sin(x) ** 2 * sp.sin(y) ** 2)
    up = g.inv()

    def gamma(a, b, c):
        return up[a, a] * (sp.diff(g[a, b], q[c]) + sp.diff(g[a, c], q[b]) - sp.diff(g[b, c], q[a])) / 2
    ricci = sum(sp.diff(gamma(a, 0, 1), q[a]) - sp.diff(gamma(a, 0, a), q[1])
                + sum(gamma(a, a, d) * gamma(d, 0, 1) - gamma(a, 1, d) * gamma(d, 0, a) for d in range(5))
                for a in range(5))
    assert sp.simplify(ricci - 3 * sp.diff(rho, s) * sp.diff(A, t) / (A * rho)) == 0


def test_the_sliding_support_solves_einsteins_equations_to_first_order():
    """tt and ss equations for beams with the energy E(s) and a support displaced by d(s), tension ~ rho^-n."""
    s, b, n, G, eps = sp.symbols("s b n G epsilon", positive=True)
    E, d = (sp.Function(name)(s) for name in "Ed")
    rho = sp.sqrt(s ** 2 + b ** 2)
    turn, bend, third = sp.diff(rho, s), sp.diff(rho, s, 2), G / 2                      # a third of 8 pi G_5
    stretch = (third * E + rho ** 2 * bend * d) / (rho ** 2 * turn)
    delay = 2 * b ** 2 * sp.diff(d, s) / (rho ** 3 * turn) - (1 + n) * b ** 2 * d / rho ** 4 - 2 * G * E / rho ** 3
    A = 1 + eps * stretch
    lapse = eps * (sp.diff(stretch, s) - delay)                                         # d ln N / ds
    tt = 3 * (1 - (rho * bend + turn ** 2) / A ** 2 + rho * turn * sp.diff(A, s) / A ** 3) / rho ** 2
    ss = -3 / rho ** 2 + 3 * turn ** 2 / (A ** 2 * rho ** 2) + 3 * lapse * turn / (A ** 2 * rho)
    beams, pressure = sp.diff(E, s) / rho ** 3, -b ** 2 / (third * rho ** 4)            # the bare support has e = 0
    energy = (rho ** 2 * bend * stretch + sp.diff(rho ** 2 * bend * d, s)) / (third * rho ** 3)
    more = pressure * (stretch + sp.diff(d, s)) - n * pressure * turn * d / rho - d * sp.diff(pressure, s)
    assert sp.simplify(ss.subs(eps, 0) - 3 * third * pressure) == 0 == sp.simplify(tt.subs(eps, 0))
    assert sp.simplify(sp.diff(tt, eps).subs(eps, 0) - 3 * third * (beams + energy)) == 0
    assert sp.simplify(sp.diff(ss, eps).subs(eps, 0) - 3 * third * (beams + more)) == 0
    # a finite stretch at the centre needs d = - G E / (2 b), and the ratio of the two pushes is k
    assert sp.simplify((third * E + b * d).subs(d, -G * E / (2 * b))) == 0
    x = sp.symbols("x", real=True)
    gravity, support = (sp.integrate(f, (x, -sp.oo, sp.oo)) for f in (2 / (x ** 2 + 1) ** sp.Rational(3, 2),
                                                                      (1 + n) / (2 * (x ** 2 + 1) ** 2)))
    assert sp.simplify(support / gravity - sp.pi * (1 + n) / 16) == 0
    assert lb.stiffness(6) == pytest.approx(7 * math.pi / 16)


def test_equal_beams_do_not_notice(p):
    """Without a packet the beams stay equal, and the first model is recovered exactly."""
    one, two = lb.LightBeams(p), lb.SlidingNeck(p, power=6)
    for _ in range(3):
        one.round_trip()
        two.round_trip()
    assert two.X == pytest.approx(one.X, abs=1e-10) and two.P == pytest.approx(one.P, rel=1e-10)
    assert abs(two.gap) < 1e-12 and two.imbalance() < 1e-10


def uneven_system(p, power):
    """Beams with a difference that varies along the loop, a third of a round trip after the start."""
    system = lb.SlidingNeck(p, power=power)
    y = system.way * system.X
    system.P *= 1 + 0.01 * system.way * (1 + np.cos(2 * math.pi * y / p["L"])) + 0.02 * np.sin(math.pi * y / p["L"])
    for _ in range(system.steps // 3):
        system.drift(system.h)
        system.kick(system.h)
    return system


def test_rates_are_derivatives_of_the_energy(p):
    system = uneven_system(p, 15)
    x, momentum = (z[:system.n].copy() for z in system.waves[0][2:4])
    velocity, force, _, _ = system.gravity_rates(system.X, system.P, x, momentum)
    rate = system.gap_rate

    def energy():
        out = system.energies()
        return out["gravity"] + out["pull"]
    for k in (3, 40, 100, 150, 180):
        for name, expected, step in (("P", velocity[k], 1e-5), ("X", -force[k], 1e-5)):
            array, size = getattr(system, name), step * (np.abs(system.P[k]) if name == "P" else 1)
            values = []
            for sign in (1, -1):
                array[k] += sign * size
                values.append(energy())
                array[k] -= sign * size
            assert (values[0] - values[1]) / 2 / size == pytest.approx(expected, rel=2e-4, abs=1e-9)
    system.passed += 1e-7
    up = energy()
    system.passed -= 2e-7
    assert (up - energy()) / 2e-7 == pytest.approx(-rate, rel=1e-4)


def test_energy_is_conserved_across_the_equator(p):
    system = uneven_system(p, 6)
    start, turns = system.energies()["total"], system.turns.copy()
    for _ in range(3):
        system.round_trip()
    assert np.all(np.abs(system.turns - turns) >= 2) and abs(system.gap) > 1e-6
    assert system.energies()["total"] == pytest.approx(start, abs=2e-5 * p["energy"])


def test_the_difference_runs_away_below_one_and_not_above(p):
    grown = probe.growth(0.25, 2.0)
    assert 0.8 < grown["rate"] / grown["calculated"] < 0.92             # the neck is not a point
    assert math.exp(grown["rate"] * grown["period"]) == pytest.approx(46, rel=0.1)
    assert lb.runaway(p, 4.0) > 0 == lb.runaway(p, 4.2)
    system = lb.SlidingNeck(p, power=6)
    system.P[system.way > 0] *= 1 + 1e-8
    largest = []
    for _ in range(25):
        system.round_trip()
        largest.append(system.imbalance())
    assert max(largest) < 1e-7


def test_the_firm_neck_loads_the_detector():
    p = lb.plan(0.3, ratio=5.0)
    w = lb.tune(p, 15.0, rounds=2, trips=24, modes=4)
    assert w - p["frequency"] == pytest.approx(0.050, abs=0.003)


def test_the_protocol_and_the_code_agree():
    assert probe.ANGLES == (0.19, 0.22, 0.26) and (probe.SOFT, probe.FLUX, probe.FIRM) == (2, 6, 15)
    assert probe.LIMITS == {"G4": 0.02, "S1_rate": 0.25, "S1_trips": 10, "S1_difference": 0.5, "S2": 0.9,
                            "S3_difference": 0.15, "S3_weight": 0.15, "S4": 0.1, "S5": 0.02}
    for a in probe.ANGLES:
        row = re.search(rf"^\| {a} \| (.*) \|$", PROTOCOL, re.M).group(1).split(" | ")
        q = lb.plan(a, ratio=probe.RATIO)
        assert row == [f"{q['b']:.5f}", f"{q['energy']:.5f}", f"{q['weight']:.3f}", f"{q['angle']:.5f}",
                       f"{q['contacts']:.0f}"]
    for n in (2, 6, 15):
        assert f"| {n} | {lb.stiffness(n):.2f} |" in PROTOCOL


def archive(name):
    return json.loads(sorted((probe.HERE / "runs").glob(f"*_{name}_probe/probe.json"))[-1].read_text())


def row(start):
    cells = REPORT.split("## Second test")[1].split(f"\n| {start}")[1].split("\n")[0].split("|")[1:4]
    return [[float(x) for x in re.findall(r"\d+\.?\d*", cell)] for cell in cells]


def test_the_archived_run_gives_the_numbers_of_the_report():
    run = archive("sliding_neck")
    assert run["verdict_class"] == "THE_NECK_MUST_RESIST_SLIDING_IN_THIS_MODEL" and not run["failed_predictions"]
    assert len(run["tests"]) == 6 and all(t["pass"] for t in run["tests"])
    for i, a in enumerate(("0.26", "0.22", "0.19")):
        x = run["by_mouth_angle"][a]
        soft, flux, firm = x["soft"], x["flux"], x["firm"]
        percent = [100 * (n["frequency"] / x["frequency"] - 1) for n in (flux, firm)]
        for start, values, slack in (
                ("Neck radius b", [x["b"]], 6e-5),
                ("Round trips M\\*", [x["contacts"]], 0.51),
                ("**S1.** n = 2: growth rate, measured / calculated", [soft["rate"], soft["calculated"]], 6e-4),
                ("— beams break up in round trip", [soft["trips"] + (soft["difference"] < 0.5)], 0),
                ("**S2.** n = 6: action lost by the packet at M\\*", [flux["lost"]], 6e-4),
                ("— n = 15", [firm["lost"]], 6e-4),
                ("**S3.** Largest difference between the beams, n = 6 / 15", [flux["difference"], firm["difference"]], 6e-4),
                ("— largest r²/b²", [max(flux["weight"], firm["weight"])], 6e-4),
                ("**S4.** n = 15, detector not retuned: most action lost", [x["untuned"]["most_lost"]], 6e-4),
                ("**S5.** Total energy left over, over the quantum wJ of the detector",
                 [max(abs(n["energy_error"]) for n in (flux, firm))], 6e-4),
                ("Detector's frequency raised by, n = 6 / 15", percent, 0.06),
                ("Detector holds at M\\*, over J, n = 6 / 15", [flux["detector"], firm["detector"]], 6e-3)):
            assert row(start)[i] == pytest.approx(values, abs=slack), (a, start)
        assert soft["broken"] and not flux["broken"] and not firm["broken"]


def test_the_exploratory_archive_gives_the_numbers_of_the_report():
    run = archive("light_beams_limits")
    lines = {line.split("|")[1].strip(): [c.strip() for c in line.strip("|").split("|")[1:]]
             for line in REPORT.split("## Which supports work")[1].splitlines() if line.startswith("| ")}
    powers, lost = lines["n"], lines["Action lost by the packet"]
    assert [float(n) for n in powers] == [x["power"] for x in run["supports"].values()]
    for shown, k, x in zip(lost, lines["k"], run["supports"].values()):
        assert float(shown) == pytest.approx(x["lost"], abs=6e-3) and float(k) == pytest.approx(x["stiffness"], abs=0.02)
    assert [x["power"] for x in run["supports"].values() if x["broken"]] == [5]
    assert [round(x["lost"], 2) for x in run["means"].values()] == [0.97, 0.97]
    assert run["small_neck"]["6.0"]["broken"] and run["small_neck"]["6.0"]["trips"] == 705
    factors = {name: x["factor"] for name, x in run["growth"].items()}
    assert factors == pytest.approx({"0.18 6.0 10.0": 700, "0.18 6.0": 6000, "0.24 6.0": 24}, rel=0.02)
    for a in ("0.24", "0.18"):
        smallest = {}
        for x in run["carriers"][a]:
            smallest[x["mass"]] = min(x["powers_of_e"], smallest.get(x["mass"], math.inf))
        assert [float(x) for x in lines[f"a = {a}"]] == pytest.approx(list(smallest.values()), abs=0.51)
