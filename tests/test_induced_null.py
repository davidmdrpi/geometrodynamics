"""Geometry, independent replays and the registered verdict."""
import json

import numpy as np
import pytest

from experiments.induced_null import check, incoming, loaded, probe
from geometrodynamics.bulk.induced_null import Axis, sections
from geometrodynamics.waves.vortex_packet import K


def archive():
    return [json.loads(line) for line in (probe.HERE/"traces.jsonl").read_text().splitlines()]


def test_product_and_weyl_sign():
    # A constant sphere over a unit two-sphere with W=sin(ell).
    assert sections(0, -1) == (0, 1, .75)
    c, h, e = sections(2, -7)
    assert c < 0 < h and c == h/2-2*e/3


def test_axis_limit_matches_an_off_axis_hessian():
    # Time independent, N=exp(x²/4), W=x exp(-x²/3), R=exp(x²).
    a = Axis(1., 1., 0., 0., 0., 0., 1.)
    z = np.zeros(8)
    c, h, e, _ = a.read(z, z, z, [.5, -2/3, 2])
    x = 1e-5
    sphere = (2+4*x*x-x*2*x)*np.exp(-x*x/2)
    circle = (-2+4*x*x/9-x*(1/x-2*x/3))*np.exp(-x*x/2)
    assert (c, h, e) == pytest.approx(sections(sphere, circle), abs=2e-8)


def test_even_squash_changes_the_two_dimensional_screen():
    # Two equal angular length changes -h/2 at the principal direction.
    a = Axis(.2, .7, 0., 0., 0., 0., 1.)
    s, st, rt, ht, htt, hxx = .18, -.3, .7, .24, .3, .1

    def ricci(eps):
        speed = rt-eps*ht/2
        return -2*(a.b/a.lapse)**2*np.exp(-2*s)*(speed**2-2*st*speed-eps*(htt+hxx)/2)

    expected = (ricci(.01)-ricci(-.01))/.02
    assert a.tensor(s, st, rt, ht, htt, hxx) == pytest.approx(expected, abs=1e-12)


def test_recover_the_known_phase_pair_from_the_metric():
    actual = check.witness(24)
    known = json.loads((probe.HERE/"checks.json").read_text())["witness"][0]
    for row, ref in zip(actual, known):
        assert row["crossing"] == pytest.approx(ref["crossing"], abs=1e-9)
        assert row["residual"] < 1e-8
    assert actual[0]["at_01"][0] > 0 > actual[1]["at_01"][0]
    assert min(row["at_01"][1] for row in actual) > 300


def test_incoming_energy_and_momentum_reconstructed_from_initial_fields():
    launch, target = incoming.prepare("pair-")
    x = np.linspace(.1, .8, 4001)
    q, v = launch.data(x, -1)
    f = launch.p["fields"](launch.coord.ell(x*launch.coord.speed))
    R, W, N = f["R"], f["W"], f["N"]
    assert np.max(abs(np.gradient(q[6:], x, axis=1)-v[6:])) < 1e-7
    kinetic = v[6]**2+(v[7]/(launch.p["mass_vector"]*R**3))**2
    pot = N**2*((1.5*q[6])**2+((q[7]-launch.h*q[6])/R**3)**2)
    assert incoming.simpson(K*W*R**3*(kinetic+pot/2), x=x) == pytest.approx(target, rel=1e-8, abs=1e-20)
    assert incoming.simpson(K*W*R**3*kinetic, x=x) == pytest.approx(launch.inward, rel=1e-8, abs=1e-20)


def test_fresh_inward_tensor_run():
    row = incoming.run("pair+", 144, 6)
    ref = next(x for x in archive() if x["name"] == row["name"] and x["n"] == 144)
    for key in ("H", "C", "tensor"):
        np.testing.assert_allclose(row[key], ref[key], atol=2e-8, rtol=2e-7)


def test_record_and_prediction_order():
    result = probe.judge(archive())
    stored = json.loads((probe.HERE/"results.json").read_text())
    assert [result["incoming"][k] for k in ("P1", "P2", "P3", "P4", "P6")] == [True, False, False, True, True]
    assert result["P5"] is False and stored["P5"] is False
    for name, block in (("original", [None, None, False, True]), ("refinement", [False, False])):
        assert [x["agrees"] for x in result[name].values()] == block
        for k, row in result[name].items():
            assert row["gaps"] == pytest.approx(stored[name][k]["gaps"], abs=1e-13)
    assert result["incoming"]["phase_peak"] == stored["incoming"]["phase_peak"]


@pytest.mark.parametrize("defect", ["missing", "duplicate", "short", "nonfinite", "inconsistent", "tensor"])
def test_incomplete_archives_are_rejected(defect):
    rows = archive()
    if defect == "missing":
        rows.pop()
    if defect == "duplicate":
        rows.append(rows[0])
    if defect == "short":
        rows[-1]["phases"][0]["log_radius"].pop()
    if defect == "nonfinite":
        rows[0]["H"][1] = np.nan
    if defect == "inconsistent":
        rows[0]["E"][1] += 1e-5
    if defect == "tensor":
        rows[0]["tensor"] = [0.]*161
    with pytest.raises(ValueError):
        probe.judge(rows)


def test_failed_gates_are_not_negative_predictions():
    rows = archive()
    rows[0]["errors"][1] = 1.
    for row in rows:
        if row["name"] == "R3":
            row["errors"][2] = .001
    result = probe.judge(rows)
    assert "unresolved" in result["incoming"] and result["P5"] is None


def test_sigma_velocity_contributes_at_the_pole():
    a = Axis(.25, .5, 0., 0., 0., 0., 1., wound=3.)
    z = np.zeros(8)
    v = z.copy()
    v[3] = .2
    assert a.read(z, v, z, z)[-1] == pytest.approx(.03)


def test_fresh_loaded_run():
    row = loaded.run("R3", 40, .10)
    ref = next(x for x in archive() if x["name"] == "R3" and x["n"] == 40)
    for new, old in zip(row["phases"], ref["phases"], strict=True):
        for key in ("C", "log_radius", "early", "control", "later"):
            np.testing.assert_allclose(new[key], old[key], atol=1e-9, rtol=0)
    assert row["errors"][2] < 1e-4


@pytest.mark.parametrize("i", range(4))
def test_each_incoming_error_has_its_own_limit(i):
    rows = archive()
    rows[0]["errors"][i] = [2e-7, 2e-7, 2e-7, 2e-5][i]
    assert "unresolved" in probe.judge(rows)["incoming"]


@pytest.mark.parametrize("i", range(3))
def test_each_loaded_error_has_its_own_limit(i):
    rows = archive()
    for row in rows:
        if row["name"] == "R3":
            row["errors"][i] = [2e-5, 2e-4, 2e-4][i]
    assert probe.judge(rows)["original"]["R3"]["agrees"] is None


def test_energy_has_to_match():
    rows = archive()
    rows[0]["energy"] *= 1+1e-7
    assert "unresolved" in probe.judge(rows)["incoming"]


def shift(rows, names, change, n=None):
    """Change H and C together, so that the projections stay consistent"""
    for row in rows:
        if row["name"] in names and n in (None, row["n"]):
            h = np.array(row["H"])
            new = change(h, np.arange(len(h)))
            row["C"] = (np.array(row["C"])+(new-h)/2).tolist()
            row["H"] = new.tolist()


def test_negative_bulk_contraction_fails_p1():
    rows = archive()
    shift(rows, ["scalar"], lambda h, i: np.where(i == 100, -1e-6, h))
    assert probe.judge(rows)["incoming"]["P1"] is False


@pytest.mark.parametrize("count, passes", [(4, False), (5, True)])
def test_p2_needs_five_samples(count, passes):
    rows = archive()
    shift(rows, ["pair+"], lambda h, i: np.where((i >= 100) & (i < 100+count), h+2, h))
    assert probe.judge(rows)["incoming"]["P2"] is passes


def test_p4_needs_a_quiet_control_and_a_resolved_contrast():
    rows = archive()
    shift(rows, ["free+"], lambda h, i: h+1e-6)
    assert probe.judge(rows)["incoming"]["P4"] is False
    rows = archive()
    shift(rows, ["pair+"], lambda h, i: h+1e-3, 144)
    assert probe.judge(rows)["incoming"]["P4"] is False


def test_p6_needs_a_small_tensor():
    rows = archive()
    rows[0]["maximum"] = .06
    assert probe.judge(rows)["incoming"]["P6"] is False


def test_p5_needs_a_resolved_gap():
    rows = archive()
    for row in rows:
        if row["name"] == "R3" and row["n"] == 40:
            p = row["phases"][0]
            r = np.array(p["log_radius"])
            r[150:] += 1e-6
            p["log_radius"] = r.tolist()
            p["later"] = float(4*probe.simpson(r[150:], x=loaded.CLOCK[150:]))
    assert probe.judge(rows)["original"]["R3"]["agrees"] is None
