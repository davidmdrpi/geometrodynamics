"""Flux conservation, equilibrium controls and independent packet RHS checks."""
import json
from types import SimpleNamespace

import numpy as np
import pytest

from experiments.flux_activation import branch, launch, probe, witness
from geometrodynamics.bulk.flux_activation import closed_slice, margins

RUN = json.loads((probe.HERE/"results.json").read_text())


def test_uniform_margins_and_local_energy():
    C, low, high = margins()
    assert C > 58 and 39 < low < high < 40
    a, b = 1/16, 1/5
    ell = np.linspace(0, a*np.pi/2, 401)[1:-1]
    z = np.sin(ell/a)**2
    s = closed_slice(z, **witness.PARAMS)
    assert min(s["C"]) > float(C)
    assert float(low) < s["D"] < float(high)
    assert abs(s["B"]*a*a-witness.PARAMS["period"]) < 1.e-15
    # Hamiltonian of #432 in log radii, at zero extrinsic curvature.
    u = np.cos(ell/a)/s["W"]
    rx = .01*b*np.sin(ell/a)*np.cos(ell/a)/(a*s["R"])
    rxx = .01*b*np.cos(2*ell/a)/(a*a*s["R"])-rx**2
    F, v2 = witness.PARAMS["wound"], witness.PARAMS["vev2"]
    Cbare = (1/a**2-3*rxx-6*rx**2-3*u*rx+(3-1.5*F)/s['R']**2
             -witness.PARAMS["vacuum"]-.00014/s["R"]**6-s["B"]**2/2
             -.5*(v2*(1-z)/a**2+(s['g']/s['W'])**2)-900*v2*(1-z)**2/8)
    cost = launch.K/2*(s["scalar_rate"]**2+s["Pi"]**2/s["R"]**6)
    np.testing.assert_allclose(Cbare, cost, rtol=0, atol=3.e-13)
    with pytest.raises(ValueError):
        closed_slice(z, **dict(witness.PARAMS, period=.08))


@pytest.mark.parametrize("sign", [-1, 1])
def test_identical_stress_opposite_third_derivatives(sign):
    p = witness.background()
    coords = launch.Coordinate(p)
    grid, _ = launch.Samples.monitor(SimpleNamespace(p=p, n=32, coord=coords))
    tip = closed_slice(0., **witness.PARAMS, sign=sign)
    y, v = launch.initial(grid, tip['tip_fraction'], sign)
    assert np.max(abs(y[7]-tip["Pi"])) < 1e-14
    C, M = grid.rhs(y, v, True)
    assert max(abs(C)) < 1e-11 and max(abs(M)) < 1e-10
    acc = grid.rhs(y, v)
    assert abs(grid.tip[2]@acc[2]) < 1e-10
    # The other sign has the same initial metric evolution through order two.
    np.testing.assert_allclose(acc[:6], grid.rhs(-y, v)[:6], atol=1e-11)
    # Differentiate the independent original radial equations.
    eps = 1.e-20j
    jerk = grid.rhs(y+eps*v, v+eps*acc).imag/eps.imag
    assert grid.tip[2]@jerk[2] == pytest.approx(tip['tip_jerk'], abs=1e-8)
    assert -sign*tip['tip_jerk'] > 167
    with pytest.raises(ValueError):
        launch.initial(grid, 1.)


def test_explicit_launch_replay():
    result = witness.run()
    for sign in (-1, 1):
        coarse, fine = [r['samples'] for r in result['rows'] if r['sign'] == sign]
        for a, b in zip(coarse, fine, strict=True):
            assert abs(a['log_tip']-b['log_tip']) < 1e-12
            assert max(b['C'], b['M']) < 2e-8
        assert -sign*fine[-2]['log_tip'] > 1.e-5
        assert fine[-1]['tip_rate'] < 0
    # Take the sign-odd difference to remove the quartic term.
    neg, pos = [r['samples'][0] for r in result['rows'] if r['n'] == 48]
    estimate = 3*(pos['log_tip']-neg['log_tip'])/pos['time']**3
    assert estimate == pytest.approx(result['positive_Pi_jerk'], rel=1e-4)


def test_return_is_not_a_second_stable_state():
    for check in RUN['checks']:
        a, points = check['original'], check['points']
        s = points['return']
        assert .087 < branch.floor(RUN['parameters']['q2'], a['period']) < .088
        assert .0988 < s['b'] < points['minimum']['b'] < a['b']
        assert abs(s['period']/a['period']-1) < 1e-9
        assert 4.38e-8 < s['gap'] < 4.41e-8
        assert max(s['support'], s['constraint']) < 1e-8
        assert all(.0208 < r['max_growth'] < .0209 for r in s['spectrum'])
        assert all(r['max_growth'] < .001 for r in points['reference']['spectrum'])
        assert max(abs(d['measured']/d['predicted']-1) for d in check['derivatives']) < .0003
    assert branch.floor(.00007, .065) < branch.floor(.00007, .066)
    with pytest.raises(ValueError):
        branch.floor(0., .065)


def test_archived_equal_energy_threshold():
    sharp_errors = []
    for row in RUN['packet']['samples']:
        f, sign = row['fraction'], row['sign']
        assert row['normalized_acceleration'] == pytest.approx(-1+1.5*f, abs=1e-8)
        expected = -sign*3*np.sqrt(f*(1-f))
        if f == .9:
            sharp_errors.append(abs(row['normalized_jerk']-expected))
        else:
            assert row['normalized_jerk'] == pytest.approx(expected, abs=1e-5)
        assert row['relative_energy_error'] < 1e-12 and row['momentum'] < 1e-12
    assert len(sharp_errors) == 4 and sharp_errors[-1] < 1e-7
    assert all(y < x/5 for x, y in zip(sharp_errors, sharp_errors[1:]))
    for row in RUN['packet']['motions']:
        if row['fraction'] == 2/3:
            assert -row['sign']*row['samples'][-1]['log_tip'] > 1.e-11


def test_live_equilibrium_period_and_first_variation():
    ref = branch.reference()
    start = branch.measure(ref)
    assert start["period"] == pytest.approx(.065872553, rel=1e-7)
    # Change b, not q or the dimensional couplings other than F.
    ends = []
    for radius in (.09998, .10002):
        other = branch.Branch(ref, radius, ref, 3.e-8)
        assert (other.q2, other.Lambda, other.mass, other.v) == (
            ref.q2, ref.Lambda, ref.mass, ref.v)
        ends.append(branch.measure(other))
    left, right = ends
    assert left["period"] < start["period"] < right["period"]
    slope = (right["F"]-left["F"])/(right["period"]-left["period"])
    assert slope == pytest.approx(start["slope"], rel=.001)


@pytest.fixture(scope="module")
def nearby_launch():
    ref = branch.reference()
    near = branch.Branch(ref, .0988570511, ref, 3e-9)
    p = launch.geometry(ref, near, probe.setup()[1].mass)
    assert p["fields"](np.array([.2]))["wound"] == ref.wound
    return p


@pytest.mark.parametrize("fraction, sign", [(0, 1), (.5, -1), (2/3, 1)])
def test_live_launch_beside_the_reference(nearby_launch, fraction, sign):
    p = nearby_launch
    row = launch.check(p, 96, fraction, sign)
    assert row["normalized_acceleration"] == pytest.approx(-1+1.5*fraction, abs=1e-6)
    jerk = -sign*3*np.sqrt(fraction*(1-fraction))
    assert row["normalized_jerk"] == pytest.approx(jerk, abs=1e-4)
    assert max(row["relative_energy_error"], row["momentum"]) < 1e-10
    late = launch.evolve(p, 48, fraction, sign, (.05,))["samples"][0]
    assert max(late["C"], late["M"]) < .01*p["scale"]


@pytest.mark.parametrize("wound", [2.969999, 2.980001])
def test_closed_slice_respects_proved_interval(wound):
    with pytest.raises(ValueError):
        closed_slice(0., **dict(witness.PARAMS, wound=wound))
