"""Known solutions, event controls and resolution gates for the transmission test."""
import json

import numpy as np
import pytest

from experiments.neck_transmission import background as bg, caustic, fan, probe, score
from experiments.neck_transmission.verify import direct


def test_constant_tidal_circle_zero():
    s = np.linspace(-.7, 1.1, 601)
    root, error, minimum = caustic.first(s, np.ones_like(s), np.sin(2*s)/2, np.full_like(s, 4.))
    assert root == pytest.approx(np.pi/4-.5, abs=1e-10)
    assert error < 1e-8 and minimum > .999
    with pytest.raises(ValueError):
        caustic.first(s, np.ones_like(s), s, 0*s)


def test_static_barrier_and_first_exit():
    modes = np.zeros((2401, 2, 1))
    out = fan.trace(modes, 1, np.array([.96, 1.03]))
    assert list(out[:, 0]) == [-1, 1]
    assert out[0, 2] == pytest.approx(out[0, 1]/2, abs=1e-6)
    assert out[1, 2] == -1
    assert np.max(out[:, 5]) < 1e-8
    assert np.max(abs(out[:, 4]-1)) < 1e-13


def test_dependent_energy_and_direct_velocity():
    t = np.arange(2001)/1000
    modes = np.zeros((len(t), 2, 3))
    modes[:, 0, 2] = .02*np.sin(4*t)
    modes[:, 1, 2] = .08*np.cos(4*t)
    out, = fan.trace(modes, 1, np.array([.75]), .28)
    assert out[0] == -1 and abs(out[4]-1) > .001 and out[5] < 1e-8
    assert direct(modes, .75)[0] == pytest.approx(out[[1, 3]], abs=5e-6)


def test_matched_stress_at_launch():
    a = bg.prepare("matched", 1)
    x = np.linspace(.1, 1.6, 201)
    u, v = [np.array(a.data(x, s)) for s in bg.SIGNS]
    assert np.max(abs(u[1, 7])) > 0 and np.max(abs(u[0, 7])) == 0
    v[1, 7] *= -1
    np.testing.assert_array_equal(u, v)
    assert a.energy == pytest.approx(150*bg.WEAK, rel=1e-10)


def mock():
    row = [-1, 1.8, .85, np.pi, 1., 1e-11]
    a = np.tile(row, (2, 2, len(fan.Q), 1))
    a[:, 1, 3:8, 3] = 2*np.pi
    return a


@pytest.mark.parametrize("key,value", [(0, 1), (1, 2.396), (3, np.pi/2), (5, .00002)])
def test_receiver_needs_two_converged_through_rays(key, value):
    a = mock()
    assert score.compare(a, True, 2.4)["passed"] is True
    a[:, 1, 5, key] = value
    assert not score.compare(a, True, 2.4)["passed"]


def test_distinguish_reflection_from_angular_routing():
    a = mock()
    assert not score.compare(a, False, 2.4)["passed"]
    a[:, 1, 3:8, 0] = 1
    assert score.compare(a, False, 2.4)["passed"]
    assert score.compare(a, False, 2.4, valid=False)["passed"] is None
    a[:, 1, 4, :2] = [0, -1]
    assert not score.compare(a, False, 2.4)["passed"]
    b = mock()
    b[0, 1, 6, 3] += .0002
    assert not score.compare(b, True, 2.4)["passed"]
    b[1, 1, 6, 3] += .0002
    b[0, 1, 6, 1] += .003
    assert not score.compare(b, True, 2.4)["passed"]
    assert not score.control(b[0])


def test_no_join_across_sign_flip():
    groups = score.intervals(np.array([1, 1, -1, -1, -1, 0]))
    assert [x["count"] for x in groups] == [2, 3]


@pytest.mark.parametrize("key", [1, 2, 5])
def test_invalid_data(key):
    a = mock()
    a[0, 0, 1, key] = -1
    with pytest.raises(ValueError):
        score.compare(a, True, 2.4)


def test_constraint_horizon_and_truncation():
    t = np.arange(481)/200
    trace = np.zeros((481, 6))
    trace[:, 0] = t
    a = dict(trace=trace, case="weak", reserve=.8, energy=bg.WEAK, flux=0)
    trace[405, 4] = 1.1e-6
    assert score.monitor(a, 2.)["valid"] and not score.monitor(a, 2.4)["valid"]
    assert score.continuation([a, a])["end"] == pytest.approx(2.02)
    assert not score.monitor(dict(a, trace=trace[:400]), 2.)["valid"]


def test_circle_resolution_and_scaling_independent():
    a = np.zeros((2, 2, 2, 31, 3))
    a[..., 2] = 1
    a[..., 0] = .6
    a[0, :, 1, :, 0] += .00175
    a[1, :, 1, :, 0] += .00001
    assert score.circles(a)["P4"] and score.circles(a)["P5"]
    a[0, :, 1, 0, 0] = .6+1e-8
    assert score.circles(a)["P4"] is None
    a[0, :, 1, 0, 0] = .59
    assert score.circles(a)["P4"] is False and score.circles(a)["P5"] is False


def test_late_return_can_follow_a_pole_crossing():
    a = mock()
    a[:, 0, 5:10, 0] = 1
    a[:, 0, 5:10, 1] = 4.6
    with pytest.raises(ValueError):
        score.compare(a, False, 2.4)
    assert score.compare(a, False, 6.)["passed"]
    assert score.summary(a[0, 0], 6.)["crossed_then_returned"] == 5


def test_stopped_control_cannot_supply_late_rays(monkeypatch, tmp_path):
    def stop(m, sign, times, steps):
        m.trace = [[0., 0., 0., 0., 0., 0.], [3.91, 0., 0., 0., 2e-6, 0.]]
        m.optical[:3911] = 0.
        raise bg.Stop

    monkeypatch.setattr(bg.Capture, "evolve", stop)
    calls = []

    def fake_trace(modes, sub, **kw):
        calls.append(len(modes))
        return np.zeros((1, 6))

    monkeypatch.setattr(fan, "trace", fake_trace)
    probe.run_job(tmp_path, ("matched", 384, 1, 20))
    assert calls == [2401, 2401, 3801]
    assert len(np.load(tmp_path/"matched_384_1_20.npy")) == 3911
    assert not (tmp_path/"matched_384_1_20_late.npy").exists()


def test_archived_windows():
    d = json.loads((probe.HERE/"results.json").read_text())
    assert all(c["symmetry"] for c in d["controls"].values())
    assert score.circles(d["circle"]["roots"])["unresolved"] == [0]
    assert d["circle"]["P4"] is None and d["circle"]["P5"] is True
    assert d["strong_fan"]["passed"] is False and d["weak_fan"]["count"] == 0
    a = d["strong_receiver"]
    assert a["passed"] and a["count"] == 16 and d["matched_receiver"]["count"] == 7
    sample = np.array(a["samples"])
    mask = np.cos(sample[:, 1])*np.cos(sample[:, 2]) < 0
    assert sample[mask, 0] == pytest.approx(np.arange(48651, 48667)/50000)
    assert np.array(a["direct"]) == pytest.approx(np.array(a["example"])[:, [1, 3]], abs=1e-4)


def test_archived_late_switch():
    d = json.loads((probe.HERE/"results.json").read_text())
    late = d["extended"]
    assert late["passed"] and late["count"] == 11 and late["eligible"] == 3889
    assert [g["count"] for g in late["groups"]] == [3, 5, 3]
    assert late["q"] == .99448
    assert [r[0] for r in late["example"]] == [1, -1]
    assert [p[-1][1] for p in late["paths"]] == pytest.approx([.30, -.30])
    for path, row in zip(late["paths"], late["example"]):
        assert abs(path[-1][0]-row[1]) < 1e-4 and min(z[1] for z in path) < -.15
    assert all(row["changed_sides"] == 0 for row in late["double_filter"])


# Additional mutation checks suggested in the review of #461.
def monitor_row():
    t = np.zeros((481, 6))
    t[:, 0] = np.arange(481)/200
    return dict(trace=t, case="weak", reserve=.8, energy=bg.WEAK, flux=0.)


@pytest.mark.parametrize("key,value", [("reserve", -.01), ("flux", 1e-9), ("energy", bg.WEAK*(1+1e-7))])
def test_each_launch_gate(key, value):
    assert score.monitor(monitor_row(), 2.4)["valid"]
    assert not score.monitor(dict(monitor_row(), **{key: value}), 2.4)["valid"]


def test_continuation_needs_agreement():
    a, b = monitor_row(), monitor_row()
    b["trace"][300:, 1] = .002
    assert score.continuation([a, b])["end"] == pytest.approx(1.495)


def test_one_bad_ray_leaves_the_score_open():
    a = mock()
    a[0, 0, 100, 5] = 2e-5
    result = score.compare(a, True, 2.4)
    assert result["passed"] is None and result["eligible"] == len(fan.Q)-1


def test_both_grids_have_to_agree():
    a = mock()
    a[:, 1, 3:8, 0] = 1
    a[0, 1, 5, 0] = -1
    assert score.compare(a, False, 2.4)["count"] == 4


@pytest.mark.parametrize("column", [0, 1, 3])
def test_control_checks_side_time_and_angle(column):
    pair = mock()[0]
    pair[1] = pair[0]
    assert score.control(pair)
    pair[1, 7, column] += 2 if column == 0 else 1e-6
    assert not score.control(pair)


def test_circle_gates():
    good = np.zeros((2, 2, 2, 31, 3))
    good[..., 2], good[..., 0] = 1, .6
    good[0, :, 1, :, 0] += .00175
    good[1, :, 1, :, 0] += .00001
    a = good.copy()
    a[0, 0, 0, 0, 1] = 2e-4
    assert score.circles(a)["P4"] is None and score.circles(a)["P5"] is None
    a = good.copy()
    a[0, 0, :, :, 0] += 2e-4
    assert score.circles(a)["P4"] is None
    a = good.copy()
    a[1, 0, 1, :, 0] += .0000003
    assert score.circles(a)["P5"] is None


def test_registered_fan_and_windows():
    assert bg.ENERGY == dict(strong=175, weak=1, matched=150, free=175)
    assert (len(fan.Q), fan.Q[0], fan.Q[-1]) == (4001, .96, 1.04)
    assert (probe.TAGS["fan"], probe.TAGS["receiver"], probe.TAGS["late"]) == ((.3, 2.4), (.28, 2.4), (.3, 6.))


def test_static_barrier_height():
    p, coord = fan.space()
    x = np.linspace(.1, .25, 3001)
    f = p["fields"](coord.ell(x*coord.speed))
    _, where, peak = fan.reference()
    assert peak == pytest.approx(np.max(f["N"]/f["R"]), rel=1e-6)
    assert where == pytest.approx(x[np.argmax(f["N"]/f["R"])], abs=1e-4)


def test_captured_modes_are_log_n_over_r(monkeypatch, tmp_path):
    seen = {}

    def evolve(m, sign, times, steps):
        rng = np.random.default_rng(3)
        state = 1e-6*rng.normal(size=(2, 8, m.n))
        seen["state"], seen["drag"] = state, m.drag.max()
        for t in times:
            m.observe(state, t)

    monkeypatch.setitem(bg.STEPS, 32, 1)
    monkeypatch.setattr(bg.Capture, "evolve", evolve)
    monkeypatch.setattr(bg.Waves, "observe", lambda m, z, t: (0., 0., 0.))
    bg.run(tmp_path, "matched", 32, 1, 20)
    q, v = bg.change(seen["state"], -1)
    got = np.load(tmp_path/"matched_32_1_20.npy")
    np.testing.assert_allclose(got[7], [q[0]-q[2], v[0]-v[2]], atol=1e-18)
    assert seen["drag"] > 1
    row = probe.json.loads((tmp_path/"matched_32_1_20.json").read_text())
    assert len(row["trace"]) == 1201
    assert row["trace"][3][2] == pytest.approx(q[1]@(-1.)**np.arange(32))
