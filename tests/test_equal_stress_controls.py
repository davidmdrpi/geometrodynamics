"""Regression checks proposed in review of #462."""
import numpy as np
import pytest

from experiments.equal_stress import access, grid, run
from experiments.neck_transmission.background import Stop, WEAK


def model(rate=40, n=192):
    m = run.History(run.launch("matched", 1), n, radius=16, rate=rate)
    m.trace, m.optical = [], np.empty((11, 2, n))
    return m


@pytest.mark.parametrize("column,value", [(1, 5.996), (1, 3.003), (5, 2e-5)])
def test_each_access_gate(column, value):
    a = np.tile([-1., 3., 2., 15., 1., 1e-12], (2, 2, len(access.Q), 1))
    a[:, 1, :, 0], a[:, 1, :, 2] = 1, -1
    if column == 5:
        a[0, 0, 7, 5] = value
        with pytest.raises(ValueError):
            access.classify(a)
        return
    a[:1 if value < 5 else 2, 0, 7, column] = value
    assert np.flatnonzero(~access.classify(a)).tolist() == [7]


def test_filter_damps_velocity_at_the_stated_rate():
    on, off = model(), model(rate=0)
    z = np.zeros((2, 8, on.n))
    k = np.where(on.odd, 2*on.n//3*2+1, 2*on.n//3*2)[:, None]
    z[1] = 1e-6*np.cos(k*grid.nodes(on.n))
    rate = 40*np.sin(k*np.pi/(4*on.n))**16
    got = (on.rhs(z)-off.rhs(z))[1]
    np.testing.assert_allclose(got, -rate*z[1], atol=1e-11)
    assert rate.min() > 1


def test_recorded_modes_and_stop(monkeypatch):
    m = model()
    z = m.initial(1)
    m.observe(z, 0.)
    a = m.modes(z)
    np.testing.assert_array_equal(m.optical[0], a[:, 0]-a[:, 2])
    monkeypatch.setattr(m, "diagnostics", lambda a: [0., 0., 0., 1.1e-6, 0.])
    with pytest.raises(Stop):
        m.observe(z, .005)


def test_registered_grids_and_control_energy():
    assert run.STEPS == {1280: 1, 1536: 2}
    assert run.launch("off", 1).energy == pytest.approx(150*WEAK, rel=1e-8)
    assert model().check.w.shape[-1] == 240


def test_compensation_keeps_updates_below_roundoff(monkeypatch):
    m = model()
    tiny = np.full((2, 8, m.n), 1e-17)
    z0 = np.ones_like(tiny)
    seen = []
    monkeypatch.setattr(m, "initial", lambda sign: z0.copy())
    monkeypatch.setattr(m, "stage", lambda z, low: tiny*1000)
    monkeypatch.setattr(m, "observe", lambda z, t: seen.append(z[0, 0, 0]))
    m.integrate(1, 101, 1)
    assert seen[-1]-1 == pytest.approx(100*1e-17, abs=2.3e-16) and seen[-1] > 1


def test_controls_need_the_correct_order_and_null_precision():
    from experiments.equal_stress.probe import controls_pass
    controls = [[4.57479], [3.15708]]
    assert controls_pass(1e-11, controls)
    assert not controls_pass(1e-10, controls)
    assert not controls_pass(0, controls[::-1])
    assert not controls_pass(0, controls[:1])
