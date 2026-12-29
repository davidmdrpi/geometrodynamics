"""The mirror neck: static solution, exact energy function, the bounce of light at the brane, and the exchange."""

import copy
import json
import math
import pickle
import re
from pathlib import Path

import numpy as np
import pytest
from scipy.integrate import solve_ivp

from experiments.closure_ledger import neck_support_limits_probe as limits
from experiments.closure_ledger import neck_support_probe as probe
from geometrodynamics.bulk import neck_support as ns
from geometrodynamics.bulk.gauss_bonnet import _riemann
from geometrodynamics.waves import mirror_neck as mn

DOCS = Path(__file__).resolve().parents[1] / "docs"
PROTOCOL, REPORT = (DOCS / "neck_support_prereg.md").read_text(), (DOCS / "neck_support.md").read_text()


@pytest.fixture(scope="module")
def p():
    return mn.plan(0.45, 1.0)


def test_the_static_neck_solves_einsteins_equations():
    """Integrated anew from the neck outward, and the equations themselves checked with the full Riemann tensor."""
    neck = mn.still_neck(0.12, 0.44, 0.9)
    b, u, q2, g = (neck[k] for k in ("b", "u", "q2", "gravity"))
    start = [neck["neck_F"], math.log(neck["neck_lapse"])]

    def rates(R, y):
        light = g * u / (R * math.exp(y[1])) ** 2
        return [(2 * (1 - y[0]) * R - 2 * q2 / R ** 3 - 2 * R ** 3 - 2 * light * R ** 2) / R ** 2,
                ((1 - y[0]) / R - q2 / R ** 5 - R + light) / y[0]]
    run = solve_ivp(rates, (b, neck["mouth"]), start, rtol=1e-11, atol=1e-13, dense_output=True).sol
    n = neck["cells"][0] * neck["points"]
    assert np.allclose(run(neck["R"][:n]), [neck["F"][:n], np.log(neck["N"][:n])], atol=1e-9)
    assert run(neck["mouth"])[1] == pytest.approx(0, abs=1e-9)                                  # N = 1
    assert rates(neck["mouth"], run(neck["mouth"]))[1] == pytest.approx(0, abs=1e-8)            # N' = 0
    assert rates(b, start)[1] == pytest.approx(1 / b, rel=1e-9)                                 # pure tension

    def metric(x):
        F, log_N = run(x[1])
        return np.diag([-math.exp(2 * log_N), 1 / F, x[1] ** 2, (x[1] * math.sin(x[2])) ** 2,
                        (x[1] * math.sin(x[2]) * math.sin(x[3])) ** 2])
    x = np.array([0.0, 0.2, 0.9, 1.1, 0.3])
    G = metric(x)
    ricci = np.einsum("mamb->ab", _riemann(metric, x, 2e-5))
    mixed = np.diag(np.linalg.inv(G) @ (ricci - G * np.sum(np.linalg.inv(G) * ricci) / 2))
    light, flux = 3 * g * u / (x[1] ** 3 * math.exp(2 * run(x[1])[1])), 3 * q2 / x[1] ** 6
    assert mixed == pytest.approx([-3 - flux - light, -3 - flux + light, *[flux - 3] * 3], rel=2e-4)


def test_the_neck_is_at_rest_and_light_has_unit_speed(p):
    """The energy function knows nothing of the static solver."""
    n = p["inside"]
    E = 2 * p["u"] * p["x"]
    _, by_E, by_mouth, by_y, by_push, by_field = mn.gravity_inside(p, E[:n], E[n], 0.0, 0.0, 0 * p["R"])
    assert np.cumsum(by_E[::-1])[::-1] + by_mouth == pytest.approx(np.ones(n), abs=1e-12)
    assert abs(by_y) < 1e-5 and by_push == 0
    assert by_field == pytest.approx(p["field"][:n] / 2, rel=1e-12)


def test_gradient_of_the_energy_function(p):
    n, rng = p["inside"], np.random.default_rng(1)
    E, h = 2 * p["u"] * p["x"][:n] * (1 + 0.03 * np.sin(3 * p["x"][:n])), p["b"] ** 4 / 400 * (1 + p["x"][:n])
    at = [E, 2.04 * p["u"] * p["depth"], 0.01 * p["b"], 0.002, h]
    steps = [1e-3 * p["u"] * rng.normal(size=n), 1e-5, 1e-5, 1e-4, h * rng.normal(size=n) / 10]
    for i, (step, slope) in enumerate(zip(steps, mn.gravity_inside(p, *at)[1:])):
        up, down = ([a + sign * step if i == j else a for j, a in enumerate(at)] for sign in (1, -1))
        change = (mn.gravity_inside(p, *up)[0] - mn.gravity_inside(p, *down)[0]) / 2
        assert change == pytest.approx(np.sum(slope * step), rel=1e-5)


def bounce(layer, momentum=True, width=0.04):
    """One weak shell of light falls on the resting neck. Speed of the brane afterwards over the exact one."""
    b = 0.117
    p = mn.plan(0.42, 1e-9, b=b, layer=layer, tuned=False)
    s = mn.MirrorNeck(p, shells=1, width=width, dt=width / 12, modes=2, charged=False)
    energy, away = 1e-5 * b * b / p["gravity"], p["depth"] + 2 * width
    s.X, s.energy, s.push = np.array([-away]), np.array([energy]), 0.0
    s.even = s.within(s.energy, s.near(s.X))
    if not momentum:
        full = s.moving_layer
        s.moving_layer = lambda near, y: [0 * a for a in full(near, y)]
    while s.X[0] < away:
        s.step()
    swing = math.sqrt(p["radius_motion"][0])
    exact = -p["neck_lapse"] * p["gravity"] * energy * math.sqrt(p["mouth_F"]) / (b * b * math.sqrt(p["neck_F"]))
    return s.y * swing / math.sin(swing * s.X[0]) / exact


def test_light_that_bounces_off_the_brane_moves_it_as_the_junction_conditions_say():
    """Exact for a thin shell: dR/dtau = (f outside - f inside) / (tension b), with b and the tension unchanged.

    The coordinates that move with the brane must not matter. Without the light's own momentum in them they would.
    """
    wide, narrow = bounce(0.95), bounce(0.6)
    assert wide == pytest.approx(1, abs=5e-3) and narrow == pytest.approx(wide, abs=1e-3)
    assert bounce(0.95, momentum=False) < 0.92


@pytest.mark.parametrize("flux", [0.25, 0.42])
def test_an_empty_neck_swings_or_runs_away_as_calculated(flux):
    b = 0.11
    p = mn.plan(flux, 1e-9, b=b, tuned=False)
    s = mn.MirrorNeck(p, modes=2, charged=False, shells=4, kick=1e-4, dt=0.01)
    swing2, drag = p["radius_motion"]
    assert p["neck_F"] == pytest.approx((1 - flux - b * b) / 2, abs=1e-8) and drag < 1e-6
    assert swing2 == pytest.approx((6 * flux - 2) * (p["neck_lapse"] / b) ** 2, rel=1e-6)
    for _ in range(60):
        s.step()
    t = 60 * s.h
    expected = math.cos(math.sqrt(swing2) * t) if swing2 > 0 else math.cosh(math.sqrt(-swing2) * t)
    assert (swing2 > 0) == (flux > 1 / 3)
    assert s.y / (1e-4 * b) == pytest.approx(expected, rel=3e-3)


@pytest.mark.parametrize("flux", [0.25, 1 / 3, 0.42, 0.9])
def test_inertia_and_stiffness_of_an_empty_neck(flux):
    """From the exact energy function. n is that of neck_restoring.md: the radius obeys y'' = -(n - 2) y / b^2."""
    p = mn.plan(flux, 1e-9, b=0.11, tuned=False)
    E, h = 2 * p["u"] * p["x"][:p["inside"] + 1], 1e-5

    def slopes(y, push):
        return mn.gravity_inside(p, E[:-1], E[-1], y, push, 0 * p["R"])[3:5]
    stiffness = (slopes(h * p["b"], 0)[0] - slopes(-h * p["b"], 0)[0]) / (2 * h * p["b"])
    inertia = 2 * h / (slopes(0, h)[1] - slopes(0, -h)[1])
    assert inertia > 0
    n = 2 + stiffness / inertia * (p["b"] / p["neck_lapse"]) ** 2
    assert n == pytest.approx(6 * flux, abs=1e-4)


def test_a_slow_neck_is_possible():
    neck = mn.still_neck(0.11, 0.3676, 1e-9)
    assert math.sqrt(mn.radius_motion(neck)[0]) == pytest.approx(2.5, abs=5e-3)


def test_waves_without_a_neck_are_those_of_the_round_sphere():
    """Odd S^3-symmetric waves of the conformal scalar on S^4: 5/2, 9/2, 13/2."""
    for b in (0.04, 0.02):
        omega = mn.odd_waves(mn.still_neck(b, 0.42, 1e-9), 3)[0]
        assert omega == pytest.approx([2.5, 4.5, 6.5], abs=6 * b * b)


def test_light_and_waves_return_together(p):
    assert abs(mn.lateness(p["b"], 0.45, 1.0)) < 1e-9
    assert (p["omega"][1] - p["omega"][0]) * p["period"] == pytest.approx(2 * math.pi, abs=1e-8)
    assert p["period"] == pytest.approx(math.pi, abs=0.01)


def test_one_round_trip_is_a_canonical_map(p):
    M = mn.one_trip(p, p["frequency"], modes=6)
    order = [*range(6), 12, *range(6, 12), 13]                                 # places first, then momenta
    J = np.block([[np.zeros((7, 7)), np.eye(7)], [-np.eye(7), np.zeros((7, 7))]])
    for i in (6, 13):                                                          # flux is the detector's momentum
        J[i] *= -1
    M = M[np.ix_(order, order)]
    assert M @ J @ M.T == pytest.approx(J, abs=1e-9)


def test_the_full_model_starts_as_the_linear_one_says_and_conserves_energy(p):
    s = mn.MirrorNeck(p, action=1e-4 * p["b"] ** 3, phase=0.7)
    before = s.energies()
    shares = []
    for _ in range(6):
        s.round_trip()
        shares.append(s.detector_action() / s.action)
    after = s.energies()
    assert shares == pytest.approx(mn.calculated_shares(p, 6, 0.7), abs=2e-5)
    assert shares[-1] == pytest.approx(math.sin(6 * p["angle"]) ** 2, rel=0.1)
    assert abs(after["total"] - before["total"]) < 1e-3 * s.w * s.action
    assert set(before) == {"waves", "spring", "fields", "light", "gravity", "total"}


@pytest.mark.parametrize("heavy", [False, True])
def test_only_a_spring_with_weight_leaves_the_energy_of_the_hole_alone(p, heavy):
    """The detector swings by itself. Nothing flows through the mouth, so the energy inside must not change."""
    s = mn.MirrorNeck(p, modes=2, charged=False, rigid=True, heavy_spring=heavy, dt=0.01)
    s.energy, s.push, s.flux, n = 0 * s.energy, 0.0, 1e-3, s.inside
    empty, energies = np.zeros(n), []
    for _ in range(math.ceil(math.pi / s.w / s.h)):                            # half a swing
        s.step()
        energies.append(mn.gravity_inside(p, empty, 0.0, 0.0, 0.0, s.weighed(np.full(s.half, s.flux ** 2)))[0])
    inside = float(p["field"][:n] @ np.full(n, 1e-6)) / 2                      # of the field at the start, one half
    assert np.ptp(energies) < 1e-4 * inside if heavy else np.ptp(energies) == pytest.approx(inside, rel=0.2)


def test_a_spring_with_weight_slows_the_detector_much_more(p):
    """A full detector and no waves. Its energy pushes the neck open, and this slows the clocks there."""
    slower = []
    for heavy in (False, True):
        s = mn.MirrorNeck(p, modes=2, heavy_spring=heavy)
        action, angle, turned = 0.1 * p["b"] ** 3, 0.0, 0.0
        s.flux = math.sqrt(2 * s.w * action / p["loop"])
        before = s.energies()["total"]
        for _ in range(6 * s.steps):
            s.step()
            now = math.atan2(s.w * s.theta, p["loop"] * s.flux)
            turned, angle = turned + (now - angle + math.pi) % (2 * math.pi) - math.pi, now
        assert abs(s.energies()["total"] - before) < 1e-4 * s.w * action
        slower.append(1 - turned / (s.w * s.time))
    assert 0.001 < slower[0] < 0.002 and 5 < slower[1] / slower[0] < 6


def test_a_late_packet_is_calculated_to_fail(p):
    on_time, late = (mn.calculated_shares(p, round(p["contacts"]), delay=d)[-1] for d in (0, p["period"] / 2))
    assert on_time > 0.999 and late < 0.25


def test_a_neck_that_leaves_its_radius_is_reported():
    p = mn.plan(0.2, 1.0, b=0.1, tuned=False)
    s = mn.MirrorNeck(p, modes=2, charged=False, kick=0.05)
    with pytest.raises(mn.RadiusLost) as lost:
        for _ in range(4):
            s.round_trip()
    crossing = pickle.loads(pickle.dumps(lost.value))                          # it has to survive a worker process
    assert mn.LOST < abs(crossing.change) < 0.4 and crossing.change == s.y / p["b"]       # the last step was a long one
    assert crossing.time == s.time and 0 < crossing.time < p["period"]


A, B, C = map(probe.label, probe.NECKS)


@pytest.mark.parametrize("error", [ValueError("bad shape"), FloatingPointError("nan"), OverflowError("too large")])
def test_a_numerical_error_is_not_a_neck_that_left(monkeypatch, error):
    def step(self):
        raise error
    monkeypatch.setattr(mn.MirrorNeck, "step", step)
    given = archive("neck_support")["by_neck"][A]
    with pytest.raises(type(error)):
        probe.transfer(*probe.NECKS[0], given, probe.LARGE)
    with pytest.raises(type(error)):
        limits.push(*probe.NECKS[0], 1)


@pytest.mark.parametrize("name, value", [("y", math.nan), ("flux", math.inf), ("energy", math.nan), ("k", math.nan)])
def test_a_value_that_is_not_finite_stops_the_run(p, name, value):
    s = mn.MirrorNeck(p, action=1e-6)
    s.step()
    setattr(s, name, getattr(s, name) * value if name == "energy" else getattr(s, name) + value)
    with np.errstate(invalid="ignore"), pytest.raises((FloatingPointError, ValueError)):   # math.sqrt may refuse first
        s.round_trip()


def test_a_neck_that_is_lost_in_the_first_round_trip_gives_no_share(monkeypatch):
    def round_trip(self):
        raise mn.RadiusLost(0.31, 0.7 * self.p["period"])
    monkeypatch.setattr(mn.MirrorNeck, "round_trip", round_trip)
    by_neck, finer, counted = record()
    row = probe.transfer(*probe.NECKS[0], archive("neck_support")["by_neck"][A], probe.LARGE)
    assert row["share"] is None and row["left_after"] == 0 and row["share_by_trip"] == []
    assert row["lost"] == {"change_over_b": 0.31, "round_trips": pytest.approx(0.7)}
    for bad in (row, dict(row, share=0.0)):                                    # the second is what an old version gave
        by_neck[A]["large"] = bad
        assert probe.judge(by_neck, finer, counted)["failed_predictions"][0][:2] == "P5"
    by_neck[A]["large"] = dict(row, left_after=1, share=0.05, share_by_trip=[0.05])       # one full trip counts
    assert probe.judge(by_neck, finer, counted)["verdict_class"].startswith("THE_EXCHANGE_WORKS")


def record():
    """The smallest archive that passes everything."""
    good = dict(share=0.98, waves=0.02, radius=0.002, uneven=0.1, left_after=None, change={"total": 1e-4},
                share_by_trip=[0.98])
    neck = dict(speed_error=1e-14, force=1e-7, small=good, small_other_phase=dict(good), late=dict(good, share=0.15),
                large=dict(good, share=0.5), large_not_weighed=dict(good, share=0.99),
                weak_flux=dict(rate=3.3, calculated=3.2))
    counts = {kind: {str(k): {"growing": 2.0 * (kind == "antipodal")} for k in indices}
              for kind, indices in probe.SHAPES.items()}
    return ({name: copy.deepcopy(neck) for name in (A, B, C)}, {name: dict(good) for name in probe.FINER},
            {str(flux): copy.deepcopy(counts) for flux, _ in probe.NECKS})


@pytest.mark.parametrize("lacks, count", [
    ("one harmonic", 1), ("all shapes", 48), ("all shapes of a neck", 16), ("one kind", 5), ("a refinement", 1),
    ("all refinements", 4), ("a neck", 6), ("a run", 1)])
def test_a_partial_run_gets_no_verdict(lacks, count):
    by_neck, finer, counted = record()
    assert probe.judge(by_neck, finer, counted)["verdict_class"].startswith("THE_EXCHANGE_WORKS")
    if lacks.startswith("all") and lacks != "all shapes of a neck":
        (counted if "shapes" in lacks else finer).clear()
    else:
        table, key = {"one harmonic": (counted["0.44"]["mirror"], "7"), "all shapes of a neck": (counted, "0.47"),
                      "one kind": (counted["0.42"], "vector"), "a refinement": (finer, "finer_mesh"),
                      "a neck": (by_neck, B), "a run": (by_neck[C], "late")}[lacks]
        del table[key]
    result = probe.judge(by_neck, finer, counted)
    assert result["verdict_class"] == "PARTIAL_RUN_WITHOUT_A_VERDICT" and not result["tests"]
    assert len(result["not_as_registered"]) == count


def test_a_run_with_more_than_was_registered_gets_no_verdict():
    by_neck, finer, counted = record()
    counted["0.42"]["mirror"]["10"] = {"growing": 0.0}
    assert probe.judge(by_neck, finer, counted)["not_as_registered"] == ["shape 0.42 mirror 10"]


def test_the_second_gate_compares_with_neck_a_in_any_order():
    by_neck, finer, counted = record()
    for name in (B, C):
        by_neck[name]["small"].update(share=0.999, waves=0.001)
    turned = dict(reversed(by_neck.items()))
    assert list(turned)[0] == C
    result = probe.judge(turned, finer, counted)
    assert result["verdict_class"].startswith("THE_EXCHANGE_WORKS") and result == probe.judge(by_neck, finer, counted)


@pytest.mark.parametrize("name", list(probe.FINER))
@pytest.mark.parametrize("wrong", [{"share": math.nan}, {"share": 0.974}, {"left_after": 100}])
def test_every_refinement_can_fail_the_second_gate(name, wrong):
    by_neck, finer, counted = record()
    finer[name].update(wrong)
    assert probe.judge(by_neck, finer, counted)["verdict_class"] == "UNRESOLVED_GATE_FAILURE"


@pytest.mark.parametrize("place, value, failed", [
    ((A, "small", "share"), 0.949, "P1"), ((B, "small_other_phase", "left_after"), 90, "P1"),
    ((C, "small_other_phase", "share"), math.nan, "P1"), ((C, "small", "radius"), math.nan, "P2"),
    ((B, "small", "radius"), 0.0051, "P2"), ((A, "small", "uneven"), 0.26, "P2"),
    ((B, "small", "change"), {"total": -0.011}, "P3"), ((A, "small", "waves"), 0.031, "P3"),
    ((B, "late", "share"), 0.26, "P4"), ((A, "large", "share"), 0.91, "P5"),
    ((B, "large_not_weighed", "share"), 0.97, "P5"), ((A, "large_not_weighed", "left_after"), 3, "P5"),
    ((B, "weak_flux", "rate"), 2.87, "P6"), ((C, "weak_flux", "rate"), math.nan, "P6")])
def test_every_prediction_can_fail(place, value, failed):
    by_neck, finer, counted = record()
    assert probe.judge(by_neck, finer, counted)["failed_predictions"] == []
    by_neck[place[0]][place[1]][place[2]] = value
    if place == (A, "small", "share"):
        for row in finer.values():
            row["share"] = value                                        # the gate compares with this neck
    result = probe.judge(by_neck, finer, counted)
    assert result["verdict_class"] == "REGISTERED_PREDICTION_FAILED"
    assert [name[:2] for name in result["failed_predictions"]][0] == failed


def test_the_shape_count_and_the_first_gate_can_fail():
    for flux, kind, k, wrong in (("0.42", "mirror", "9", 1.0), ("0.47", "antipodal", "7", 0.0),
                                 ("0.44", "vector", "6", 2.0), ("0.42", "mirror", "2", math.nan)):
        by_neck, finer, counted = record()
        counted[flux][kind][k]["growing"] = wrong
        assert probe.judge(by_neck, finer, counted)["failed_predictions"][0][:2] == "P7"
    for where, name, value in ((A, "speed_error", 1e-8), (B, "force", 1e-4), (C, "force", math.nan)):
        by_neck, finer, counted = record()
        by_neck[where][name] = value
        assert probe.judge(by_neck, finer, counted)["verdict_class"] == "UNRESOLVED_GATE_FAILURE"


def test_the_protocol_names_the_necks_of_the_probe():
    number = r" ([\d.]+) \|"
    rows = re.findall(r"^\| [ABC] \|" + 4 * number + r" [\d.]+ \| (\d+) \|$", PROTOCOL, re.M)
    assert [(float(r[0]), float(r[1])) for r in rows] == list(probe.NECKS)
    for flux, light, b, mouth, trips in rows:                              # b is right to the last digit
        neck = float(flux), float(light)
        assert mn.lateness(float(b) - 5e-6, *neck) * mn.lateness(float(b) + 5e-6, *neck) < 0
        p = mn.plan(*neck, probe.RATIO, b=float(b), tuned=False)
        assert [f"{p['mouth']:.4f}", str(round(p["contacts"]))] == [mouth, trips]


def archive(name):
    return json.loads(sorted((probe.HERE / "runs").glob(f"*_{name}_probe/probe.json"))[-1].read_text())


def cells(section, start):
    """The numbers in a row of the report, for every column after the first."""
    lines = REPORT.split(f"\n## {section}\n")[1].split("\n## ")[0].splitlines()
    line, = [x for x in lines if x.startswith(f"| {start}")]
    return [[float(x) for x in re.findall(r"-?\d+\.?\d*", c.replace("−", "-"))] for c in line.split("|")[2:-1]]


def test_the_archived_run_gives_the_numbers_of_the_report(about):
    run = archive("neck_support")
    assert run["verdict_class"].startswith("THE_EXCHANGE_WORKS") and not run["failed_predictions"]
    assert len(run["tests"]) == 9 and all(t["pass"] for t in run["tests"])
    again = json.loads(json.dumps(probe.judge(run["by_neck"], run["finer"], run["shapes"])))
    assert again == about({name: run[name] for name in again})
    for i, (neck, x) in enumerate(zip(probe.NECKS, run["by_neck"].values())):
        both = small, _ = x["small"], x["small_other_phase"]
        for start, values, slack in (
                ("q²/b⁴ and u/b²", neck, 1e-12), ("Neck radius b", [x["b"]], 5.1e-5),
                ("Round trips M", [x["trips"]], 0),
                ("**P1.**", [s["share"] for s in both], 5.1e-4),
                ("**P2.**", [max(s["radius"] for s in both)], 5.1e-5),
                ("— energy of a shell", [max(s["uneven"] for s in both)], 5.1e-4),
                ("**P3.**", [max(abs(s["share"] + s["waves"] - 1) for s in both)], 5.1e-5),
                ("— energy left over", [max(abs(s["change"]["total"]) for s in both)], 5.1e-5),
                ("**P4.**", [x["late"]["share"]], 5.1e-4),
                ("— calculated beforehand", [x["calculated_half_late"]], 5.1e-4),
                ("**P5.**", [x["large"]["share"]], 5.1e-4),
                ("— without the weight", [x["large_not_weighed"]["share"]], 5.1e-4),
                ("**P6.**", [x["weak_flux"]["rate"]], 5.1e-3),
                ("— calculated |", [x["weak_flux"]["calculated"]], 5.1e-3)):
            assert cells("The test", start)[-3:][i] == pytest.approx(values, abs=slack), (neck, start)
        change = small["change"]
        for start, value in (("Packet", change["waves"]), ("Detector, with", change["spring"] + change["fields"]),
                             ("Beams", change["light"]), ("Gravity", change["gravity"]), ("**Sum**", change["total"])):
            assert cells("The test", start)[i] == pytest.approx([value], abs=5.1e-5 if "Sum" in start else 5.1e-4)
        beams = 4 * neck[1] * x["b"] ** 2 * mn.still_neck(x["b"], *neck)["L"]
        assert 1600 < beams / (0.01 * x["b"] ** 3 * x["frequency"]) < 2250
        assert 2.65 < math.sqrt(x["swing2"]) < 3.15
        assert 0.44 < x["calculated_10_percent_narrower"] < x["calculated_10_percent_wider"] < 0.695
        shapes = run["shapes"][str(neck[0])]["antipodal"].values()
        assert all(0.0600 < s["rate"] < 0.0685 for s in shapes)
        assert all(4 < math.exp(s["rate"] * x["period"] / x["b"]) < 6.5 for s in shapes)
        assert max(x["speed_error"], x["force"] / 5e7) < 1e-14
    for start, name in (("**P1.**", "P1"), ("**P2.**", "P2_radius"), ("— energy of a shell", "P2_energy"),
                        ("**P3.**", "P3_action"), ("— energy left over", "P3_energy"), ("**P4.**", "P4"),
                        ("**P5.**", "P5_weighed"), ("— without the weight", "P5_not_weighed")):
        assert cells("The test", start)[0] == [probe.LIMITS[name]]
    assert cells("The test", "**P6.**")[0] == [100 * probe.LIMITS["P6"]]
    for by_kind in run["shapes"].values():
        assert [(k, round(x["growing"])) for k, x in by_kind["antipodal"].items()] == [("3", 2), ("5", 2), ("7", 2)]
        assert [list(by_kind[kind]) for kind in ("mirror", "vector")] == [list("23456789"), list("23456")]
    assert cells("The test", "**P7.** Empty antipodal neck: growing modes of degree 3, 5, 7")[1:] == [[1.0] * 3] * 3
    first, = [x for x in run["tests"] if x["name"].startswith("G2")]
    assert max(first["value"].values()) == pytest.approx(0.0031, abs=5e-5)


def test_the_archived_supports_are_those_of_the_report():
    run, section = archive("neck_support")["supports_of_a_passage"], "Supports of a passage"
    growth = run["growth_per_round_trip_with_the_beams_of_the_second_test"]
    assert run["ghost_scalar"] == 0.5 and cells(section, "Ghost scalar")[1] == [round(growth["ghost_scalar"])]
    assert cells(section, "— 1 |")[1] == [round(growth["fluid_sound2_1"])]
    brane = [math.exp(x["period"] * ns.runaway(ns.brane_lag(flux), light, x["period"]))
             for (flux, light), x in zip(probe.NECKS, archive("neck_support")["by_neck"].values())]
    assert cells(section, "Brane of negative tension")[1] == [int(min(brane)), int(max(brane))]
    assert run["ghost_scalar_radius"]["growth_time_over_b"] == pytest.approx(0.58, abs=5e-3)
    for sound2, start in (("0.01", "Negative fluid"), ("0.1", "— 0.1"), ("0.5", "— 0.5"), ("1.0", "— 1 |")):
        k = sorted(run["fluid_and_flux_by_sound2"][sound2])
        shown = cells(section, start)[0]
        assert [shown[0], shown[-1]] == pytest.approx(k, abs=0.0052), sound2


def test_the_exploratory_archive_gives_the_numbers_of_the_report():
    run, first = archive("neck_support_limits"), archive("neck_support")["by_neck"]
    text = " ".join(REPORT.split("\n## Limits\n")[1].split("\n## ")[0].split())
    for letter, neck, x in zip("ABC", probe.NECKS, first.values()):
        name = " ".join(map(str, neck))
        raised = {float(part.split()[-1]): y["share"] for part, y in run["raised"].items() if part.startswith(name)}
        best = max(raised, key=raised.get)
        assert len(raised) == 6 and min(raised) < best < max(raised)
        *shares, held, (tuned, percent) = cells("Limits", letter)
        assert percent == pytest.approx(100 * best)
        assert [*(s for s, in shares), *held, tuned] == pytest.approx(
            [x["small"]["share"], *(run["sizes"][f"{name} {size}"]["share"] for size in (0.03, 0.1)),
             x["large"]["share"], run["held_radius"][name]["share"], raised[best]], abs=5.1e-4)
        assert 0.008 < x["large"]["radius"] < 0.0125 and 0.009 < run["raised"][f"{name} {best}"]["radius"] < 0.013
    for part, start in ((0.01, "A change of 1% gives shares of"), (0.03, "3% gives"), (0.1, "and 10% gives")):
        shares = [y["share"] for k, y in run["uneven"].items() if k.split()[2] == str(part)]
        shown = re.search(start + r" ([\d.]+) to ([\d.]+\d)", text).groups()
        assert len(shares) == 6 and [float(z) for z in shown] == pytest.approx([min(shares), max(shares)], abs=5.1e-4)
    grown = [max(y) for y in run["growth"].values()]
    assert f"factor of {min(grown):.1f} to {max(grown):.1f} during" in text
    assert all(y["share"] < 0.001 and y["waves"] > 0.999 for y in run["twice_as_long"].values())
    pushes = run["pushes"].values()
    least, most = (round(100 * f(y["holds"] for y in pushes)) for f in (min, max))
    assert f"recover from a push of {least} to {most}% of b. After a push that is 7% larger the neck opens" in text
    assert all(y["fails"] / y["holds"] == pytest.approx(1.07, abs=5e-3) for y in pushes)
    lost = [y["lost"] for y in pushes] + [run["flux"]["0.36"]["lost"]]          # each was seen to cross the limit
    assert all(mn.LOST < y["change_over_b"] < 0.4 and 0 < y["round_trips"] < 5 for y in lost)
    assert 1 < run["flux"]["0.36"]["lost"]["round_trips"] < 2
    flux = run["flux"]
    assert flux["0.36"]["left_after"] == 1 and f"{flux['0.37']['share']:.2f}" in text
    *some, last = [f"{flux[q]['share']:.3f}" for q in ("0.38", "0.4", "0.45", "0.48")]
    assert f"{', '.join(some)} and {last}" in text
    finest = [f"{y['share']:.3f}" for k, y in run["resolution"].items() if k.endswith("256")]
    assert f"{finest[0]}, {finest[1]} and {finest[2]}" in text
    assert all(abs(y["share"] - x["small"]["share"]) < 2e-3 for y, x in zip(run["phases"].values(), first.values()))


def test_the_archived_corrections_are_those_of_the_report():
    """The same runs with a restoring force whose energy has weight. P1 then misses its limit, and P2 to P5 hold."""
    run, first = archive("neck_support_spring"), archive("neck_support")["by_neck"].values()
    text, limit = " ".join(REPORT.split("\n## Found later\n")[1].split("\n## ")[0].split()), probe.LIMITS
    assert run["status"].startswith("exploratory")
    assert [len(run[part]) for part in ("registered", "raised", "slower")] == [12, 21, 6]
    falls, shares = [], []
    for i, (neck, x) in enumerate(zip(probe.NECKS, first)):
        name = " ".join(map(str, neck))
        one, other, late, large = (run["registered"][f"{name} {part}"] for part in ("P1 0", "P1 90", "P4", "P5"))
        shares += [one["share"], other["share"]]
        best = {}
        for size in (probe.SMALL, probe.LARGE):
            tried = {float(part.split()[-1]): y["share"] for part, y in run["raised"].items()
                     if part.startswith(f"{name} {size} ")}
            raised = max(tried, key=tried.get)
            best[size] = tried[raised], 100 * raised
            assert len(tried) == {probe.SMALL: 3, probe.LARGE: 4}[size]
        rows = [cells("Found later", start)[i] for start in (
            "J = 0.01 b³, as", "J = 0.3 b³, as", "— with weight, detector", "— with weight, best")]
        assert rows[0] == pytest.approx([x["small"]["share"], x["small_other_phase"]["share"]], abs=5.1e-4)
        assert rows[1] == pytest.approx([x["large"]["share"]], abs=5.1e-4)
        assert rows[2] == pytest.approx(best[probe.SMALL], abs=5.1e-4)
        assert rows[3] == pytest.approx(best[probe.LARGE], abs=5.1e-4)
        small, big = [line for line in REPORT.splitlines() if line.startswith("| — restoring force with weight")]
        assert [float(y) for y in small.split("|")[2 + i].split(",")] == pytest.approx(shares[-2:], abs=5.1e-4)
        assert float(big.split("|")[2 + i]) == pytest.approx(large["share"], abs=5.1e-4)
        for y in (one, other):
            assert y["share"] < limit["P1"] and y["radius"] <= limit["P2_radius"] and y["uneven"] <= limit["P2_energy"]
            assert abs(y["share"] + y["waves"] - 1) <= limit["P3_action"]
            assert abs(y["change"]["total"]) <= limit["P3_energy"]
        assert late["share"] <= limit["P4"] and large["share"] <= limit["P5_weighed"]
        falls.append([run["slower"][f"{name} {kind}"] for kind in ("registered", "with weight")])
    assert f"ends with {100 * min(shares):.0f} to {100 * max(shares):.0f}%" in " ".join(REPORT.split())
    assert all(5 < heavy["fall"] / light["fall"] < 6.2 for light, heavy in falls)
    assert "by {:.0f}, {:.0f} and {:.0f}% on A".format(*(100 * heavy["fall"] for _, heavy in falls)) in text
    assert "instead of {:.0f}, {:.0f} and {:.0f}%".format(*(100 * light["fall"] for light, _ in falls)) in text
    assert "above about {:.2f}, {:.2f} and {:.2f} b³".format(*(heavy["largest"] for _, heavy in falls)) in text
    assert "limit is {:.2f}, {:.2f} and {:.2f} b³".format(*(light["largest"] for light, _ in falls)) in text


def test_the_report_says_how_slow_a_growth_the_counts_can_see():
    slow, first = archive("neck_support_limits")["slow_shapes"], archive("neck_support")["by_neck"].values()
    text = " ".join(REPORT.split())
    asked = {f"{flux} {kind} {k}" for flux, _ in probe.NECKS for kind, indices in probe.SHAPES.items() for k in indices}
    assert set(slow) == asked and len(asked) == 48
    for name, counts in slow.items():
        assert list(counts) == ["14.0", "28.0"]
        assert list(counts.values()) == pytest.approx([2 * ("antipodal" in name)] * 2, abs=1e-5)
    lasts = [x["trips"] * x["period"] / x["b"] for x in first]                  # M* round trips over b
    folds = sorted(0.005 * t for t in lasts)
    assert f"grow by {folds[0]:.0f} to {folds[-1]:.0f} e-folds during M\\* round trips" in text
    assert limits.SLOWEST == 1e-4 and max(limits.SLOWEST * t for t in lasts) == pytest.approx(0.5, abs=0.01)
    assert f"One e-fold in M\\* round trips is σ = {1 / max(lasts):.4f}/b to {1 / min(lasts):.4f}/b" in text
