"""Live controls adapted from the #457 review. Exercise the monitors and the spatial solve."""
import numpy as np
import pytest

from experiments.incoming_neck import clock, exchange, probe, rim
from experiments.incoming_neck.evolve import Waves
from experiments.incoming_neck.launch import Launch


def test_windows_and_gates_on_made_up_traces():
    zero = np.zeros((2, 161, 11))
    zero[:, :, 0] = probe.FIRST

    def spoil(rows, column, value):
        z = zero.copy()
        z[0, rows, column] = value
        return probe.diagnostics(z)

    assert probe.diagnostics(zero)["quiet"] and probe.diagnostics(zero)["resolved"]
    assert not spoil(24, 1, 2e-9)["quiet"] and not spoil(24, 3, 2e-8)["quiet"]
    assert not any(spoil(100, column, 2e-7)["resolved"] for column in (8, 9, 10))
    assert spoil(25, 1, 1.)["quiet"]
    with pytest.raises(ValueError):
        spoil(40, 5, np.nan)
    split = zero.copy()
    split[0, 60:70, 1:3], split[1, 60:70, 1:3] = 1e-7, -1e-7
    found = probe.comparison([split, split])
    assert found["displacement_run"] == found["rate_run"] == 10
    split[:, 59:61, 1] = [[1e-6], [-1e-6]]
    split[:, 150:152, 2] = [[1e-6], [-1e-6]]
    found = probe.comparison([split, split])
    assert found["displacement_run"] == found["rate_run"] == 10
    assert found["peak"] == pytest.approx(2e-6)
    assert not probe.comparison([zero, split])["detected"]


@pytest.mark.parametrize("coupled", [True, False])
def test_observed_columns_and_constraints(coupled):
    w = Waves(Launch(coupled=coupled), 96)
    z = w.initial(1)
    assert max(w.observe(z, 0.)[8:]) < 1e-7
    z[0, 6, 2], z[0, 7, 0] = 2e-3, 1e-5
    z[1, 2, 0] += 1e-6
    row = w.observe(z, 0.)
    phi, pi = z[0, 6:].sum(axis=1)
    assert row[2] == pytest.approx(z[1, 2].sum()) and row[7] == pytest.approx(pi-w.launch.h*phi)
    # A change of the lapse rate alone breaks only the momentum constraint.
    z = w.initial(1)
    z[1, 0, 3] += 1e-6
    C, M = w.observe(z, 0.)[8:10]
    assert C < 1e-7 and M > 1e-6
    z = np.zeros((2, 8, 96))
    z[0, 0, 0], z[0, 2, 0] = 5e-3, 1e-3
    assert clock.Timed(w.launch, 96).observe(z, 0.)[-1] == pytest.approx(np.exp(2e-3), rel=1e-12)


def test_live_estimate_and_exchange():
    p, modes = exchange.prepare(exchange.CASES[0])
    row = rim.estimate(exchange.CASES[0], modes, 3e-5, 3e-8)
    assert row["action_over_b3"] == pytest.approx(2.1888e-4, rel=1e-3)
    row = exchange.compare(exchange.ReturnTrial(p, modes, 48, .038), .001, 1)
    assert row["peak_circle"] == pytest.approx(.061985, rel=1e-3)
    assert row["mean_tip"] == pytest.approx(-.013489, rel=1e-3)
    assert row["twice"]["circle"] == pytest.approx(row["peak_circle"], abs=2e-3)


def test_metric_constraint_and_compensator():
    l = Launch(metric=True)
    x = np.linspace(.01, l.X, 4096)
    q, v = l.data(x, 1)
    a, b = Launch().data(x, 1)
    np.testing.assert_array_equal(q[6:], a[6:])
    np.testing.assert_array_equal(v[6:], b[6:])
    assert not q[4, x <= .76].any()
    assert not q[0, (x <= .15) | (x >= .95)].any()
    assert np.max(q[0]) == pytest.approx(3.856e-7, rel=1e-3)
    assert abs(l.residual) < 1e-16
    assert l.k == pytest.approx(Launch(metric=True, cells=16384).k, rel=1e-8)

    # Use the full off-grid constraint monitor, independent of the launch quadrature.
    for sign in (-1, 1):
        m = Waves(l, 144)
        assert max(m.observe(m.initial(sign), 0.)[8:]) < 1e-7
    reverse = Launch(compensator=-1)
    c, d = reverse.data(x, 1)
    np.testing.assert_array_equal(a, c)
    np.testing.assert_array_equal(b[:, x <= .95], d[:, x <= .95])
    np.testing.assert_array_equal(b[:, x > .95], -d[:, x > .95])
    with pytest.raises(ValueError):
        Launch(compensator=0)


def test_live_metric_sign_window():
    z = probe.simulate(Launch(metric=True), 144, 6, 0, False, False)
    assert probe.diagnostics(z)['resolved']
    # Same packet and radial equation. The plus sign now closes throughout.
    assert np.all(z[0, 60:151, 1] < 0)
    assert np.all(z[1, 78:94, 1] > 0)
    assert np.max(z[1, 60:151, 1]) == pytest.approx(1.439e-6, abs=2e-9)


def test_exploratory_results():
    import json
    from pathlib import Path

    root = Path(probe.__file__).parent
    rows = json.loads((root/'controls.json').read_text())
    for name, count in [('metric', (16, 13)), ('half', (16, 13)), ('off', (0, 0))]:
        r = rows[name]
        assert all(c['resolved'] and c['quiet'] for c in r['checks'])
        assert (r['first']['displacement_run'], r['first']['rate_run']) == count
    assert rows['off']['first']['peak'] < 1e-12
    for r in rows['compensation']:
        assert r['first_change'] < 1e-12
        assert r['ranges']['positive'][1] < 0 < r['ranges']['negative'][0]
        assert r['ranges']['even'][0] < 0 < r['ranges']['even'][1]
    assert rows['even_refinement'] < 1e-10
    for space in json.loads((root/'slow.json').read_text()):
        for r in space['rows']:
            angle = 4*np.pi*space['T']/r['slow_period']
            assert 0 < angle < np.pi/2
            assert r['circle'] == pytest.approx(2*space['T']*r['speed']*np.sin(angle)/angle)
