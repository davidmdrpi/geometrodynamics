"""Checks for equal local data, reduced dynamics and causal release."""
import json

import numpy as np
import pytest
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq

from experiments.causal_release import audit, meridian, run, score
from geometrodynamics.bulk.causal_release import Meridian, Placement, potential


def test_reduced_potential_and_magnetic_mass():
    v, f = potential(0.)
    assert v == 1 and f == 0
    assert potential(1j*1e-20)[1].imag/1.2e-19 == pytest.approx(2.)
    for x in [-.03, .03]:
        v, f = potential(x)
        assert f == pytest.approx(potential(x+1e-20j)[0].imag/1e-20)
        assert v > 1
    assert potential(.1)[0] < 1.  # only a local minimum


def test_cosine_derivatives_and_bending():
    g = Meridian(96)
    v = np.cos(12*g.x)
    a, b = g.derivatives(v[None])
    np.testing.assert_allclose(a[0], -12*np.sin(12*g.x), atol=1e-12)
    np.testing.assert_allclose(b[0], -144*v, atol=1e-10)
    h, slope, curve = meridian.bend(v+.4, g.x)
    np.testing.assert_allclose(h, v/144, atol=1e-13)
    np.testing.assert_allclose(slope, a[0]/144, atol=1e-13)
    np.testing.assert_allclose(curve, -v, atol=1e-13)


def test_identical_band_and_different_exterior():
    g = Meridian(1024)
    z = np.linspace(0, 1, 10001)
    profiles, bands = [], []
    for near in (True, False):
        launch = Placement(1.70, near)
        profiles.append(launch.profile(z))
        y, data = launch.initial(g)
        ell = data["lapse"]*(np.pi/2-g.x)
        W = np.exp(y[0])*g.sin
        bands.append(CubicSpline(ell[::-1], W[::-1])(np.linspace(0, .028, 100)))
        mask = ell < .028
        np.testing.assert_allclose(y[5:, mask]/np.exp(y[1, mask]),
                                   np.tile([[.06], [.06], [1.7], [.35], [0]], (1, mask.sum())))
        assert data["arrival"] == pytest.approx(.04020 if near else .27118, abs=1e-5)
    assert max(abs(profiles[0]-profiles[1])) > 1.5
    np.testing.assert_allclose(np.sort(profiles[0]), np.sort(profiles[1]), atol=1e-12)
    assert abs(z@(profiles[0]**2-profiles[1]**2)) < 1e-10
    np.testing.assert_allclose(bands[0], bands[1], atol=1e-10, rtol=0.)


def test_independent_homogeneous_patch_until_arrival():
    # Scalar charge and Maxwell flux determine the two velocities exactly
    # before signals enter the homogeneous central domain.
    launch = Placement(1.7, False)
    data, a = run.evolve(launch, 384, end=.20, stepper=audit.step8)

    def homogeneous(tau, z):
        scale, rate, r, j, t = z
        energy = .5*(launch.peak**2+np.exp(6*r)*launch.flux**2)/scale**4
        V, F = potential(r)
        return [scale*rate, V-energy-6*j*j-rate**2, j,
                -2*rate*j-F/12-np.exp(6*r)*launch.flux**2/(4*scale**4),
                1/(data["lapse"]*scale)]

    sol = solve_ivp(homogeneous, (0, .2), (1, .06, 0, 0, 0), dense_output=True,
                    method="DOP853", rtol=1e-12, atol=1e-14)
    tau = brentq(lambda t: sol.sol(t)[1], .08, .16)
    assert tau == pytest.approx(.121716018, abs=1e-8)
    assert run.crossings(a["t"], a["theta"])[0] == pytest.approx(sol.sol(tau)[4], abs=2e-6)
    np.testing.assert_allclose(a["Y"], sol.sol(a["tau"])[1], atol=3e-6)


def test_energy_balance_with_radiation():
    data, a = run.evolve(Placement(1.70, True), 384, end=.19, stepper=audit.step8,
                         observer=audit.observe)
    net = a["energy"]+a["export"]-run.integral(a["t"], a["work"])
    assert max(abs(net-net[0])) < 3e-5
    assert a["export"][-1] > .97*a["energy"][0]
    assert min(a["theta"]) > .03


def test_registered_score_and_audit():
    rows = score.archive()
    assert score.score(rows) == dict(splits=[1.62, 1.70], transport=True)
    for row in rows[1:]:
        repeat = json.loads((score.HERE/f"a{row['peak']:.2f}.json").read_text())
        for key in ("near", "late"):
            a, b = row["runs"][-1][key], repeat[key]
            assert b["balance"] < 1e-6 and b["errors"]["h"] < 1e-4
            assert a["minimum"] == pytest.approx(b["minimum"], abs=2e-6)
            assert a["eq_zeros"] == pytest.approx(b["eq_zeros"], abs=2e-6)
            at = b["at_control_zero"]
            assert at["energy"]+at["export"]-at["work"] == pytest.approx(
                b["initial_energy"], abs=1e-6)


@pytest.mark.parametrize("path,value", [
    (("near", "initial", "kinetic"), 1.), (("late", "end"), .4),
    (("near", "errors", "budget"), .01), (("late", "errors", "h"), 1.),
    (("late", "zeros"), []), (("before",), .01), (("near", "errors", "spread"), 0.),
    (("near", "minimum"), -.06), (("late", "minimum"), np.nan),
])
def test_corrupt_record(path, value):
    rows = score.archive()
    obj = rows[2]["runs"][-1]
    for k in path[:-1]:
        obj = obj[k]
    obj[path[-1]] = value
    with pytest.raises(ValueError):
        score.score(rows)


def test_no_export_no_transport_claim():
    rows = score.archive()
    rows[2]["runs"][-1]["comparison"]["export"] = -.1
    assert not score.score(rows)["transport"]


def test_hidden_meridian_in_scaled_family():
    rows = json.loads((score.HERE/"meridians.json").read_text())
    for n in (3072, 6144):
        record = rows[str(n)]["near"]
        assert record["orbit"] > .004 and record["tilt"] < .001
        assert max(record["maximum"], record["local_max"]) < -.001
        assert record["low"] > 0 and record["high"] < .027
