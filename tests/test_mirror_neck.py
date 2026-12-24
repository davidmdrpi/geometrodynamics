"""The mirror neck: static solution, exact energy function, the bounce of light at the brane, and the exchange."""

import copy
import math
import re
from pathlib import Path

import numpy as np
import pytest
from scipy.integrate import solve_ivp

from experiments.closure_ledger import neck_support_probe as probe
from geometrodynamics.bulk.gauss_bonnet import _riemann
from geometrodynamics.waves import mirror_neck as mn

PROTOCOL = (Path(__file__).resolve().parents[1] / "docs/neck_support_prereg.md").read_text()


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


def test_a_late_packet_is_calculated_to_fail(p):
    on_time, late = (mn.calculated_shares(p, round(p["contacts"]), delay=d)[-1] for d in (0, p["period"] / 2))
    assert on_time > 0.999 and late < 0.25


def test_a_neck_that_leaves_its_radius_is_reported():
    p = mn.plan(0.2, 1.0, b=0.1, tuned=False)
    s = mn.MirrorNeck(p, modes=2, charged=False, kick=0.05)
    with pytest.raises(FloatingPointError):
        for _ in range(4):
            s.round_trip()


def record():
    """The smallest archive that passes everything."""
    good = dict(share=0.98, waves=0.02, radius=0.002, uneven=0.1, left_after=None, change={"total": 1e-4})
    neck = dict(speed_error=1e-14, force=1e-7, small=good, small_other_phase=dict(good), late=dict(good, share=0.15),
                large=dict(good, share=0.5), large_not_weighed=dict(good, share=0.99),
                weak_flux=dict(rate=3.3, calculated=3.2))
    counted = {"0.42": {"antipodal": {"3": {"growing": 2.0}}, "mirror": {"3": {"growing": 0.0}},
                        "vector": {"2": {"growing": 0.0}}}}
    return {"A": neck, "B": copy.deepcopy(neck)}, {"half_step": dict(good)}, counted


@pytest.mark.parametrize("place, value, failed", [
    (("A", "small", "share"), 0.949, "P1"), (("B", "small_other_phase", "left_after"), 90, "P1"),
    (("B", "small", "radius"), 0.0051, "P2"), (("A", "small", "uneven"), 0.26, "P2"),
    (("B", "small", "change"), {"total": -0.011}, "P3"), (("A", "small", "waves"), 0.031, "P3"),
    (("B", "late", "share"), 0.26, "P4"), (("A", "large", "share"), 0.91, "P5"),
    (("B", "large_not_weighed", "share"), 0.97, "P5"), (("A", "large_not_weighed", "left_after"), 3, "P5"),
    (("B", "weak_flux", "rate"), 2.87, "P6")])
def test_every_prediction_can_fail(place, value, failed):
    by_neck, finer, counted = record()
    assert probe.judge(by_neck, finer, counted)["failed_predictions"] == []
    by_neck[place[0]][place[1]][place[2]] = value
    if place[1:] == ("small", "share"):
        finer["half_step"]["share"] = value                             # the gate compares with the first neck
    result = probe.judge(by_neck, finer, counted)
    assert result["verdict_class"] == "REGISTERED_PREDICTION_FAILED"
    assert [name[:2] for name in result["failed_predictions"]][0] == failed


def test_the_shape_count_and_the_gates_can_fail():
    for kind, wrong in (("mirror", 1.0), ("antipodal", 0.0), ("vector", 2.0)):
        by_neck, finer, counted = record()
        next(iter(counted["0.42"][kind].values()))["growing"] = wrong
        assert probe.judge(by_neck, finer, counted)["failed_predictions"][0][:2] == "P7"
    for where, name, value in (("A", "speed_error", 1e-8), ("B", "force", 1e-4), (None, "share", 0.974)):
        by_neck, finer, counted = record()
        (by_neck[where] if where else finer["half_step"])[name] = value
        assert probe.judge(by_neck, finer, counted)["verdict_class"] == "UNRESOLVED_GATE_FAILURE"


def test_the_protocol_names_the_necks_of_the_probe():
    rows = re.findall(r"^\| [ABC] \| ([\d.]+) \| ([\d.]+) \| ([\d.]+) \| ([\d.]+) \| [\d.]+ \| (\d+) \|$", PROTOCOL, re.M)
    assert [(float(r[0]), float(r[1])) for r in rows] == list(probe.NECKS)
    for flux, light, b, mouth, trips in rows:                              # b is right to the last digit
        neck = float(flux), float(light)
        assert mn.lateness(float(b) - 5e-6, *neck) * mn.lateness(float(b) + 5e-6, *neck) < 0
        p = mn.plan(*neck, probe.RATIO, b=float(b), tuned=False)
        assert [f"{p['mouth']:.4f}", str(round(p["contacts"]))] == [mouth, trips]
