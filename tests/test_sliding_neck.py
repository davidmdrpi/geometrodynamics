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


def test_the_end_of_the_support_hardly_changes_its_push():
    """The first-order solution for any rho(s), so also across the mouth, where rho'' jumps by -2 sin(a).

    E stands for ``gravity E / 2``. The support answers a change of its spheres' radius by any extra pressure tau.
    """
    s, k, eps = sp.symbols("s k epsilon", positive=True)
    rho, E, d, tau = (sp.Function(name)(s) for name in ("rho", "E", "d", "tau"))
    turn, bend = sp.diff(rho, s), sp.diff(rho, s, 2)
    e, p = 3 * (1 - rho * bend - turn ** 2) / (k * rho ** 2), 3 * (turn ** 2 - 1) / (k * rho ** 2)
    stretch = (E + rho ** 2 * bend * d) / (rho ** 2 * turn)
    beams = 3 * sp.diff(E, s) / (k * rho ** 3)
    energy = 3 * (rho ** 2 * bend * stretch + sp.diff(rho ** 2 * bend * d, s)) / (k * rho ** 3)
    more = (e + p) * (stretch + sp.diff(d, s)) - d * sp.diff(p, s) + tau
    delay = (sp.diff(rho ** 2 * bend * d, s) / (rho ** 2 * turn) - 4 * stretch * turn / rho + bend / turn * sp.diff(d, s)
             + k * rho / (3 * turn) * (d * sp.diff(p, s) - tau))
    A, lapse = 1 + eps * stretch, eps * (sp.diff(stretch, s) - delay)
    tt = 3 * (1 - (rho * bend + turn ** 2) / A ** 2 + rho * turn * sp.diff(A, s) / A ** 3) / rho ** 2
    ss = -3 / rho ** 2 + 3 * turn ** 2 / (A ** 2 * rho ** 2) + 3 * lapse * turn / (A ** 2 * rho)
    assert sp.simplify(sp.diff(tt, eps).subs(eps, 0) - k * (beams + energy)) == 0
    assert sp.simplify(sp.diff(ss, eps).subs(eps, 0) - k * (beams + more)) == 0
    # In the volume rho = sin(chi). The matter there has its own regular point at the equator: d = E, against
    # d = - E / b at the centre of the neck.
    volume = delay.subs(tau, 0).subs(rho, sp.sin(s)).doit()
    assert sp.simplify(volume - (d - 2 * sp.tan(s) * sp.diff(d, s) - 4 * E / sp.sin(s) ** 3)) == 0
    # Let d be constant in the neck and end at the mouth, where rho'' / rho' is tan(a) inside and -tan(a) outside.
    # Light's delay changes by 2 rho'' / rho' for a unit of d' and by the jump of rho'' / rho' for a unit of d.
    assert sp.simplify(sp.expand(delay).coeff(sp.diff(d, s)) - 2 * bend / turn) == 0
    a, n, b = sp.symbols("a n b", positive=True)
    ends_inside, ends_outside = -2 * sp.tan(a), -2 * sp.tan(a) + 2 * sp.tan(a)
    push = -(1 + n) * sp.integrate(b ** 2 / (s ** 2 + b ** 2) ** 2, (s, 0, sp.oo))
    assert ends_outside == 0 and sp.simplify(ends_inside / push - 8 * b * sp.tan(a) / (sp.pi * (1 + n))) == 0
    h = lb.handle(0.26)
    assert 8 * h["b"] * math.tan(0.26) / (7 * math.pi) == pytest.approx(0.0064, abs=5e-5)
    # The mouths also bound the integrals behind k. That lowers it by one per cent.
    inside, whole = (np.sum((h["w"] / h["rho"] ** power)[where]) for power, where in ((4, h["neck"]), (3, slice(None))))
    assert 7 * h["b"] * inside / (4 * whole) / lb.stiffness(6) == pytest.approx(0.990, abs=6e-4)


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


def test_the_break_up_is_measured_and_an_overflow_decides_nothing(monkeypatch):
    run = probe.transfer(0.3, 2.0)
    fine = probe.transfer(0.3, 2.0, dt=0.005)
    assert run["broken_after"] == pytest.approx(2.817, abs=0.01) == fine["broken_after"]
    assert run["trips"] == 2 and not run["complete"] and not run["overflow"] and run["difference"] >= 0.5
    # The same run without the look at the beams ends in an overflow, and that is no break-up.
    monkeypatch.setattr(lb.SlidingNeck, "imbalance", lambda self: 0.0)
    blind = probe.transfer(0.3, 2.0)
    assert blind["overflow"] and blind["broken_after"] is None and not blind["complete"]


def test_a_run_step_by_step_is_the_usual_run(p):
    one, two = (lb.SlidingNeck(p, 1e-6, power=6) for _ in range(2))
    for _ in range(2):
        one.round_trip()
        assert probe.round_trip(two) is None
    assert two.X == pytest.approx(one.X, abs=1e-12) and two.P == pytest.approx(one.P, rel=1e-12)
    assert two.Pi == pytest.approx(one.Pi, rel=1e-9)


def test_the_verdict_needs_measured_break_ups_and_complete_runs(about):
    def judged(change=lambda rows, finer: None):
        run = archive("sliding_neck")
        change(run["by_mouth_angle"], run["finer"])
        return probe.judge(run["by_mouth_angle"], run["finer"])
    assert judged() == about({k: archive("sliding_neck")[k] for k in ("tests", "failed_predictions", "verdict_class")})

    def overflow(rows, finer):
        rows["0.22"]["soft"].update(broken_after=None, overflow=True)
    out = judged(overflow)
    assert out["verdict_class"] == "UNRESOLVED_OVERFLOW" and any("S1" in name for name in out["failed_predictions"])

    def late(rows, finer):
        rows["0.22"]["soft"].update(broken_after=10.1)
    assert [name[:2] for name in judged(late)["failed_predictions"]] == ["S1"]

    def never(rows, finer):
        rows["0.22"]["soft"].update(broken_after=None, complete=True)
    assert [name[:2] for name in judged(never)["failed_predictions"]] == ["S1"]

    def short(rows, finer):
        rows["0.19"]["untuned"].update(complete=False, broken_after=5.0, trips=5)
    assert [name[:2] for name in judged(short)["failed_predictions"]] == ["S4"]

    def broken(rows, finer):
        rows["0.19"]["firm"].update(complete=False, broken_after=300.0)
    assert [name[:2] for name in judged(broken)["failed_predictions"]] == ["S2", "S3", "S5"]

    def gate(rows, finer):
        finer["half_step"].update(complete=False)
    assert judged(gate)["verdict_class"] == "UNRESOLVED_GATE_FAILURE"


def test_the_parts_share_the_action_of_a_weak_packet():
    p = lb.plan(0.3, ratio=5.0)
    size, trips = 1e-6 * p["b"] ** 2 * p["angle"] / 8, 30

    def end(action, phase=0.0):
        system = lb.SlidingNeck(p, action, phase, power=6.0)
        for _ in range(trips):
            system.round_trip()
        return system.pairs(), system.odd_action()
    (still, _), (one, left), (two, _) = end(0.0), end(size), end(size, math.pi / 2)
    share = {part: ((one[part][0] - q) @ (two[part][1] - k) - (one[part][1] - k) @ (two[part][0] - q)) / 2 / size
             for part, (q, k) in still.items()}
    assert sum(share.values()) == pytest.approx(1, abs=1e-4)
    assert share["waves"] == pytest.approx(left / size, abs=1e-3)
    assert [share["detector"], share["beams"]] == pytest.approx([0.293, 0.081], abs=0.002)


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
                ("— beams differ by half their energy after … round trips", [soft["broken_after"]], 6e-3),
                ("**S2.** n = 6: action lost by the packet at M\\*", [flux["lost"]], 6e-4),
                ("— n = 15", [firm["lost"]], 6e-4),
                ("**S3.** Largest difference between the beams, n = 6 / 15", [flux["difference"], firm["difference"]], 6e-4),
                ("— largest r²/b²", [max(flux["weight"], firm["weight"])], 6e-4),
                ("**S4.** n = 15, detector not retuned: most action lost", [x["untuned"]["most_lost"]], 6e-4),
                ("**S5.** Total energy left over, over the quantum wJ of the detector",
                 [max(abs(n["change"]["total"]) for n in (flux, firm))], 6e-4),
                ("Detector's frequency raised by, n = 6 / 15", percent, 0.06),
                ("Detector's own reading at M\\*, over J, n = 6 / 15", [flux["detector"], firm["detector"]], 6e-3)):
            assert row(start)[i] == pytest.approx(values, abs=slack), (a, start)
        for n, name in ((6, "flux"), (15, "firm")):
            late = x[name]["detector_by_round_trip"][-12:]
            assert x[name]["detector"] == x[name]["detector_by_round_trip"][-1]
            assert row(f"— over the last 12 round trips, n = {n}")[i] == pytest.approx([min(late), max(late)], abs=6e-3)
        assert soft["broken_after"] == pytest.approx(soft["broken_after_with_a_quarter_of_the_step"], abs=5e-3)
        assert flux["complete"] and firm["complete"] and x["untuned"]["complete"]
        assert not any(n["overflow"] for n in (soft, flux, firm, x["untuned"]))
        for n in (flux, firm):
            line = energy_row(float(a), n["power"])
            change = n["change"]
            parts = [change["odd"], change["detector"], change["clouds"], change["gravity"] + change["pull"]]
            assert line == pytest.approx([*parts, change["total"] - sum(parts), change["total"]], abs=6e-4), (a, n["power"])


def energy_row(a, power):
    """The row of the table of energies for this angle and support."""
    lines = REPORT.split("## Where the energy and the action go")[1].splitlines()
    found, = [line for line in lines if line.startswith(f"| {a} | {power:.0f} |")]
    return [float(cell.replace("−", "-").replace("+", "")) for cell in found.strip("| ").split(" | ")[2:]]


def test_the_exploratory_archive_gives_the_numbers_of_the_report():
    run = archive("light_beams_limits")
    lines = {line.split("|")[1].strip(): [c.strip() for c in line.strip("|").split("|")[1:]]
             for line in REPORT.split("## Which supports work")[1].splitlines() if line.startswith("| ")}
    powers, lost = lines["n"], lines["Action lost by the packet"]
    assert [float(n) for n in powers] == [x["power"] for x in run["supports"].values()]
    for shown, k, x in zip(lost, lines["k"], run["supports"].values()):
        assert shown == "—" if x["broken_after"] else float(shown) == pytest.approx(x["lost"], abs=6e-3)
        assert float(k) == pytest.approx(x["stiffness"], abs=0.02)
    assert [x["power"] for x in run["supports"].values() if x["broken_after"]] == [5]
    assert not any(x["overflow"] for x in run["supports"].values())
    assert round(run["supports"]["5"]["broken_after"]) == 70 and run["supports"]["5"]["most_lost"] < 0.07
    assert [round(x["lost"], 2) for x in run["means"].values()] == [0.97, 0.97]
    assert [round(x["detector"], 2) for x in run["means"].values()] == [2.14, 0.76]
    assert round(run["small_neck"]["6.0"]["broken_after"]) == 705
    factors = {name: x["factor"] for name, x in run["growth"].items()}
    assert factors == pytest.approx({"0.18 6.0 10.0": 700, "0.18 6.0": 6000, "0.24 6.0": 24}, rel=0.02)
    for a in ("0.24", "0.18"):
        smallest = {}
        for x in run["carriers"][a]:
            smallest[x["mass"]] = min(x["powers_of_e"], smallest.get(x["mass"], math.inf))
        assert [float(x) for x in lines[f"a = {a}"]] == pytest.approx(list(smallest.values()), abs=0.51)


def test_the_archive_without_a_layer_gives_the_numbers_of_the_report():
    run, text = archive("light_beams_checks"), " ".join(REPORT.split())
    pairs = [run["designs"]["all"][i:i + 2] for i in range(0, 12, 2)]
    assert all(usual["layer"] > 0 == other["layer"] and usual["a"] == other["a"] for usual, other in pairs)
    change = {x: [100 * (other[x] / usual[x] - 1) for usual, other in pairs] for x in ("energy", "contacts")}
    assert [round(-f(change["energy"]), 1) for f in (max, min)] == [1.5, 2.6]
    assert [round(f(change["contacts"]), 1) for f in (min, max)] == [1.6, 3.4]
    assert max(abs(other["share"] - usual["share"]) for usual, other in pairs) < 0.0012
    assert "1.5 to 2.6% less energy" in text and "1.6 to 3.4% more round trips" in text and "at most 0.0012" in text
    shown = [float(x) for x in re.search(r"loses ([\d.]+) of its action for n = 6 and ([\d.]+) for n = 15", text).groups()]
    assert shown == pytest.approx([run["no_layer"][n]["lost"] for n in ("6.0", "15.0")], abs=6e-3)


def test_the_archived_parts_of_the_action_are_those_of_the_report():
    run = archive("light_beams_checks")["parts"]
    for n in ("6.0", "15.0"):
        for size, name in (("weak", "10⁻⁶ J"), ("usual", "J")):
            found, = [line for line in REPORT.splitlines() if line.startswith(f"| {float(n):.0f} | {name} |")]
            shown = [float(cell.replace("−", "-").replace("+", "")) for cell in found.strip("| ").split(" | ")[2:]]
            parts = [run[n][size][part] for part in ("waves", "detector", "beams")]
            assert shown == pytest.approx([*parts, sum(parts)], abs=6e-3), (n, size)
        assert sum(run[n]["weak"].values()) == pytest.approx(1, abs=2e-3)
        assert abs(sum(run[n]["usual"].values()) - 1) > 0.05            # no exact shares for the packet of the test


def test_the_archived_finer_runs_give_the_numbers_of_the_report():
    test, run = archive("sliding_neck"), archive("light_beams_checks")["precision"]
    lines = REPORT.split("**How exact the numbers are**")[1].split("|---|---|---:|---:|---:|\n")[1].splitlines()[:6]
    shown = [[[float(x) for x in cell.split(" / ")] for cell in line.strip("|").split("|")[2:]] for line in lines]

    def usual(a, n):
        return test["by_mouth_angle"][a]["flux" if n == 6 else "firm"]

    def half(a, n):
        return test["finer"]["half_step"] if (a, n) == ("0.19", 6) else run[f"{a} {n}.0 half_step"]

    def thin(a, n):
        return run[f"{a} {n}.0 thin_shells_retuned"]
    moved = {"lost": [], "detector": []}
    for i, (name, slack) in enumerate((("lost", 6e-4), ("detector", 6e-3))):
        for j, source in enumerate((usual, half, thin)):
            for k, a in enumerate(("0.26", "0.22", "0.19")):
                values = [source(a, n)[name] for n in (6, 15)]
                assert shown[3 * i + j][k] == pytest.approx(values, abs=slack), (name, a)
                assert all(source(a, n)["complete"] for n in (6, 15))
                moved[name] += [abs(x - usual(a, n)[name]) for x, n in zip(values, (6, 15))]
    assert max(moved["lost"]) < 0.0245 and 0.25 < max(moved["detector"]) < 0.265
    assert run["0.19 15.0 half_step_retuned"]["lost"] == pytest.approx(0.942, abs=6e-4)
