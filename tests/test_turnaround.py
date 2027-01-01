"""Known waves, moving-grid consistency, the two energy balances and replay."""
import json
from types import SimpleNamespace

import numpy as np
import pytest

from experiments.turnaround import cones, currents, flux, score
from geometrodynamics.waves.vortex_packet import MU


def test_characteristic_flux_of_a_massive_plane_wave():
    # One point on each of the two massive free waves. Flat, A = 1.
    for sign in (-1, 1):
        phase, k, m = .8, 3., 2.
        omega = np.sqrt([k*k+MU, k*k+m*m])
        y = np.array([0., 0., 0., np.cos(phase), np.cos(phase)])
        v = np.r_[0., 0., 0., -omega*np.sin(phase)]
        dx = sign*k*np.sin(phase)
        e, out, inc, work, scalar, dual, proper = flux.density(y, v, dx, dx, 0., m*m)
        assert work == 0 and e > abs(proper)
        np.testing.assert_allclose([scalar, dual], sign*k*omega*np.sin(phase)**2/[1, m*m])
        assert out-inc == pytest.approx(proper)
        assert proper == pytest.approx(scalar+dual)


def test_time_interpolation_in_each_column():
    times = np.linspace(0, 2, 24)**2
    t = np.array([[.27, .8], [.7, 2.8]])
    table = np.stack([np.outer(times**i, [1, -2]) for i in range(4)])
    z = flux.interpolate(times, table, t)
    for i in range(4):
        np.testing.assert_allclose(z[i], t**i*[1, -2])
    with pytest.raises(ValueError, match="stencil"):
        flux.interpolate(times, table, t+5)


def test_metric_work_is_explicit_hamiltonian_derivative_at_fixed_momenta():
    y = np.array([-.3, -.5, .2, .17, .23])
    v = np.array([.72, -.25, .15, -.33, .24])
    args = (.1, -.24, .023, 7.)
    def state(t):
        a = y.copy()
        a[:3] += t*v[:3]
        b = v.copy()
        b[3:] *= np.exp(-t*(v[1]+np.array([3., -3.])*v[2]))
        return flux.density(a, b, *args)
    eps = 1e-5
    assert (state(eps)[0]-state(-eps)[0])/(2*eps) == pytest.approx(state(0)[3], rel=1e-8)


def test_sigma_null_slice_and_static_part():
    y = np.array([-.3, .4, .1, -.7])
    v = np.array([.1, .15, -.2, .5])
    grad, background, F = -.5, .12, 2.7
    density, work, cross = currents.sigma_density(y, v, grad, background, F)
    angular = 1.5*F*np.exp(y[1]+y[2]+2*y[0])*np.sin(y[3])**2
    assert density == pytest.approx(angular)
    assert work == pytest.approx((2*v[0]+v[1]+v[2])*angular)
    assert cross == pytest.approx(-F*np.exp(.7)*.5*background)


@pytest.mark.parametrize("alpha", [1., .88])
def test_receding_grid_on_exact_left_and_right_traveling_waves(alpha):
    # Manufactured area A=e^-t makes the numerical clock equal to t.
    mesh = cones.Cones.__new__(cones.Cones)
    mesh.eq = SimpleNamespace(sources=lambda y, v, d: np.zeros_like(y))
    mesh.z, mesh.D = cones.lobatto(16)
    mesh.mid, mesh.h0, mesh.alpha = 8, np.array([2.]), alpha

    def exact(t):
        width = 2*np.exp(-alpha*t)
        x = width*mesh.z
        q = np.zeros((3, 8, 1, 17))
        q[0, 1], q[1, 1] = -t, -width
        for j, sign in ((6, -1), (7, 1)):
            q[0, j] = np.sin(x+sign*t)
            q[1, j] = sign*width*np.cos(x+sign*t)
            q[2, j] = width*np.cos(x+sign*t)
        return q

    q, clocks = exact(0), 0.
    for i in range(100):
        q, dt = mesh.advance(i*.002, q, .002)
        clocks += dt
    np.testing.assert_allclose(q, exact(.2), atol=2e-10)
    np.testing.assert_allclose(clocks, .2, atol=1e-13)
    with pytest.raises(ArithmeticError, match="boundary"):
        mesh.stage(1., exact(1.))


def data():
    return json.loads((cones.HERE/"results.json").read_text())


def test_report_and_opposite_currents():
    d = data()
    result = score.score(d)
    assert [r["increased"] for r in result["transfer"]] == [False, True]
    for row in result["receivers"]:
        assert all(row.values())
    for i, net in ((1, -.0074669), (3, -.0048864)):
        m = d["transport"][i]["measures"][-1]
        assert m["windows"][1][-1]["net"] == pytest.approx(net, abs=1e-7)
        assert all(r["net"] < 0 for r in m["windows"][1])
        before, after = d["currents"][i]["measures"][-1]["windows"]
        parts = np.array(after["canonical"])
        assert np.min(parts.sum(0)) > 0 and np.max(parts[1]) < 0
        assert .71 < after["sigma"]["work"]/parts[0, -1] < .73
        assert parts[0, -1] < before["canonical"][0][-1]
        assert after["proper"][0][-1] > before["proper"][0][-1]


@pytest.mark.parametrize("key, value", [("shift", 5.), ("dt", 4.), ("lag", 0.),
                                        ("min_speed", .999), ("R", 0.),
                                        ("max_errors", [0., 0., .0001])])
def test_bad_receiver_rejected(key, value):
    d = data()
    d["map"][1]["rows"][-1][key] = value
    with pytest.raises(ValueError):
        score.score(d)


def test_energy_controls_detect_corruption():
    d = data()
    d["transport"][0]["measures"][0]["windows"][1][-1]["work"] += .001
    with pytest.raises(ValueError, match="balance"):
        score.score(d)
    d = data()
    d["currents"][1]["measures"][1]["windows"][0]["canonical"][1][0] *= -1
    with pytest.raises(ValueError, match="momentum"):
        score.score(d)
    assert score.decision(.001, .002) is None


def test_quadrature_and_refinement_are_required():
    d = data()
    r = d["transport"][0]["measures"][0]
    r["energy"] *= 1.01
    with pytest.raises(ValueError, match="refinement"):
        score.transport_tests(d["transport"])


def test_equatorial_change_of_rates_and_earlier_signal():
    d = data()
    for run in d["deep"]:
        events = run["rows"]
        assert events[1]["shift"] > 1 > events[2]["shift"]
        assert events[3]["rates"][1] > 0 > events[-1]["rates"][1]
        assert events[-1]["lag"] < -1.15
    for run in d["map"]:
        last = run["rows"][-10:]
        assert last[4]["lag"] > 0 > last[5]["lag"]
        assert last[0]["curvature"] > 3e11
