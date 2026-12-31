"""Parity, independent differentiation, launch and veto checks."""
import numpy as np
import pytest

from experiments.equal_stress import grid, probe, run
from experiments.neck_transmission import fan


def test_sine_and_cosine_derivatives_on_both_ends():
    n, speed = 96, .77
    theta = grid.nodes(n)
    k = np.array([[6], [7]])
    y = np.cos(k*theta)
    dx = -speed*k*np.sin(k*theta)
    dxx = -(speed*k)**2*y
    for kernel, target in zip(grid.weights(np.pi/(2*n*speed)), (dx, dxx)):
        value = grid.stencil(y, kernel, np.array([[1], [-1]]))
        np.testing.assert_allclose(value, target, atol=1e-9)
    for i in (0, 1):
        d = grid.Derivative(speed, n, bool(i))
        np.testing.assert_allclose(d.both(y[i]), [dx[i], dxx[i]], atol=1e-9)


def test_full_state_and_monitor():
    model = grid.Grid(run.launch("matched", 1), 384)
    u, v = model.initial(1), model.initial(-1)
    np.testing.assert_array_equal(model.rhs(u)[1, :6], model.rhs(v)[1, :6])
    a = model.modes(u)
    assert max(model.diagnostics(a)[2:]) < 1e-7
    # Compare all eight fields against a short analytic cosine series.
    rng = np.random.default_rng(12)
    t = rng.normal(size=(2, 8, 6))*1e-6
    pad = np.pad(t, ((0, 0), (0, 0), (0, model.n-6)))
    basis = model.launch.coord.basis(grid.nodes(model.n), 6)[0]
    values = (basis@t[..., None])[..., 0]
    np.testing.assert_allclose(model.modes(values), grid.change(pad, -1), atol=1e-19)
    a[1, 0, 0] += .001
    assert model.diagnostics(a)[3] > 1e-6
    a[0, 1, 0] += .001
    assert model.diagnostics(a)[4] == pytest.approx(.001)


def test_background_failure_veto():
    row = dict(case="off", matched=True, n=1536, sign=1,
               energy=150*probe.bg.WEAK, reserve=.08, flux=0.,
               trace=[[i/200, 0, 0, 0, 0, 0] for i in range(1201)])
    assert probe.monitor(row)["valid"]
    assert not probe.monitor(dict(row, matched=False))["valid"]
    assert not probe.monitor(dict(row, trace=row["trace"][:-1]))["valid"]
    row["trace"][3][4] = 1e-6
    assert not probe.monitor(row)["valid"]


def test_isolated_switch_and_control_veto():
    a = np.tile([-1, 1.5, .8, 2., 1., 0.], (2, 2, len(fan.Q), 1))
    a[:, 0, 2, 0] = 1
    ok = lambda s, q, side: [1.5, 2.]
    result = probe.decision(a, True, ok)
    assert result["any_switch"] and not result["passed"]
    assert probe.decision(a, False, ok)["any_switch"] is None
    assert probe.decision(a, True, lambda *args: [1.5002, 2.])["any_switch"] is None
    a[0, 1, 2, :2] = 0, -1
    assert probe.decision(a, True, ok)["any_switch"] is False


def test_increment_stencil_keeps_small_gradients():
    m = grid.Compensated(run.launch("matched", 1), 192)
    z = np.ones((8, m.n))
    a = m.odd[:, None].astype(int)+4
    t = grid.nodes(m.n)
    inc = 1e-17*np.cos(a*t)
    assert np.array_equal(z+inc, z)
    k = m.launch.coord.speed*a
    w = m.width
    for weights, target in ((m.first, -1e-17*k*np.sin(a*t)), (m.second, -k*k*inc)):
        got = grid.correlate1d(m.differences(inc), weights, axis=1)[:, w:1-w]
        np.testing.assert_allclose(got, target, atol=2e-27)


def test_higher_order_integrator_and_off_grid_monitor():
    model = run.History(run.launch("matched", 1), 384, radius=16, rate=40)
    model.optical = np.empty((6, 2, 384))
    model.trace = []
    model.integrate(1, 6, 1)
    assert len(model.trace) == 2
    assert model.trace[1][0] == .005
    assert 0 < max(model.trace[1][3:]) < 1e-7
    assert np.max(abs(model.optical[0, 0])) == 0
    assert np.max(abs(model.optical[-1, 0])) > 0
    assert np.max(abs(model.optical[0, 1])) > 0


def test_ignore_nonfinite_or_mismatched_cache(tmp_path):
    import json

    key = tmp_path/"matched_16_1"
    row = dict(case="matched", n=16, sign=1, original=False, rate=40, trace=[[]])
    key.with_suffix(".json").write_text(json.dumps(row))
    np.save(key, np.zeros((1, 2, 16)))
    assert probe.read(tmp_path, "matched", 16, 1)[0] == row
    with pytest.raises(ValueError, match="wrong solver"):
        probe.read(tmp_path, "matched", 16, 1, rate=0)
    np.save(key, np.full((1, 2, 16), np.nan))
    with pytest.raises(ValueError, match="invalid optical"):
        probe.read(tmp_path, "matched", 16, 1)


def test_access_requires_confirmed_through_and_never_crossed_return():
    from experiments.equal_stress.access import Q, classify

    a = np.tile([-1., 3., 2., 15., 1., 1e-12], (2, 2, len(Q), 1))
    a[:, 1, :, 0] = 1
    assert not classify(a).any()
    a[:, 1, :, 2] = -1
    assert classify(a).all()
    a[0, 0, 0, 2] += .003
    a[0, 0, 1, :2] = 0, -1
    assert not classify(a)[:2].any()
    a[:, 0, 1, 5] = np.nan
    with pytest.raises(ValueError):
        classify(a)


def test_recheck_both_archived_scores():
    from pathlib import Path
    import json
    from experiments.equal_stress.access import classify

    here = Path(probe.__file__).parent
    data = json.loads((here/"results.json").read_text())
    assert data["valid"] and data["any_switch"] and not data["passed"]
    assert data["off_difference"] == 0
    assert data["undamped"]["changed_sides"] == [0, 0]
    assert data["count"] == len(data["switches"]) == 7
    for s in data["switches"]:
        a = np.array(s["rays"])
        assert np.all(a[:, 0, 0]*a[:, 1, 0] == -1)
        np.testing.assert_array_equal(a[0, :, 0], a[1, :, 0])
        assert np.max(abs(a[0, :, 1]-a[1, :, 1])) <= .002
    extra = json.loads((here/"access.json").read_text())
    a = np.zeros((2, 2, len(extra["q"]), 6))
    a[..., :3] = extra["events"]
    a[..., 5] = extra["peak_balance"]
    np.testing.assert_array_equal(classify(a), extra["access"])
    assert extra["sampled_run"] == [.99905, .999061, 12]
    for side, c in zip([-1, 1], extra["checks"]):
        assert c["path"][-1][1] == pytest.approx(side*.30)
        assert c["exit"][0] == pytest.approx(a[1, (side+1)//2, 50, 1], abs=.0001)
