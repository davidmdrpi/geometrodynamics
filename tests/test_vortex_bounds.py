"""Source identities, local projections, conservative costs and failure cases."""

import json
from copy import deepcopy
from dataclasses import replace

import numpy as np
import pytest
from scipy.integrate import quad

from experiments.closure_ledger import vortex_bounds_probe as probe
from geometrodynamics.bulk.neck_focus import Patch
from geometrodynamics.bulk.vortex_bounds import Axis, Envelope, balance, evaluate, invariants, tail
from geometrodynamics.waves.vortex_packet import K, MU

DATA = probe.ROOT/"runs/20261226_vortex_bounds_probe/probe.json"


@pytest.fixture(scope="module")
def archive():
    return json.loads(DATA.read_text())


def test_balance_is_derivative_even_with_axis_slip():
    rng = np.random.default_rng(436)
    for _ in range(32):
        du, dr, E, dE, W, R, J, slip = rng.normal(size=8)
        P, c = np.exp(rng.normal(size=2))
        push = P*(1+E*E)/2
        rates = np.array([W-push, R+push, dE, J-c*c*P*E, P*(4*du+2*slip)])
        z = np.array([du, dr, E, dE, P])
        deriv = np.imag(invariants(*(z+1.e-25j*rates), c))/1.e-25
        expected = balance(du, E, dE, P, c, W, R, J, slip)
        np.testing.assert_allclose(deriv, expected, rtol=1e-12, atol=1e-12)
        A = np.sqrt(invariants(*z, c)[1])
        cost = 2*abs(W)+abs(R)+abs(J)/(2*c)+abs(slip)*A
        assert abs(deriv[0])+abs(deriv[1])/(2*A) <= cost+1e-12


def test_smooth_nonstationary_axis_against_full_radial_rhs():
    p, _ = probe.focus.opening.setup()
    m = Patch(p, .0005, .04)
    # Excite gradients, magnetic shift, vortex, Pi momentum and both potentials.
    y0 = np.array([.12, .12, -.19, .05, .16, .33, .17, -.004])
    v0 = np.array([.05, .05, -1., .1, .12, .2, .3, .001])
    bends = np.array([4., -5., -7., 1., 3., 1., -2., .03])
    y = y0[:, None]+.5*bends[:, None]*m.ell**2
    v = np.broadcast_to(v0[:, None], y.shape)
    acc = m.rhs(y, v)@m.tip[0]
    result = evaluate(Axis.background(p), y0[:, None], v0[:, None],
                      (p["lapse"]**2*bends)[:, None], acc[:, None])
    assert result["numerical"][0] < 2e-5
    assert result["force"][0] > 1
    assert abs(result["J"][0]) > 1.e-3


def test_tail_majorant_by_integration(archive):
    a = Axis(**archive["axis"])
    x = dict(archive["phases"][1]["runs"][1]["start"], radius=.23, T=.13, N=.31,
             E=.74, Y=-.19, phi=-.23)
    env = Envelope(spatial=1.3, flux=.09, growth=.13, norm=.9, rate=.26)
    ans = tail(a, x, env)
    d, L = env.rate, env.norm
    T, N, R = x["T"], x["N"], x["radius"]

    def impulse(s):
        f = env.flux*np.exp(-(d-env.growth)*s)
        e = abs(x["E"])+2*a.c*L*s
        return T/R**3*(f+2*a.Q*a.m*T*N**2*e*np.exp(-7*d*s))

    ymax = abs(x["Y"])+quad(impulse, 0, np.inf)[0]
    assert ans["Y_bound"] == pytest.approx(ymax, rel=1e-10)
    mix = a.m/(2*a.Q*a.c)*R**3*ymax

    def masses(s):
        f = np.sqrt(K)*abs(x["phi"])+mix/(3*d)+2*L*s
        e = abs(x["E"])+2*a.c*L*s
        return (T*N)**2*np.exp(-10*d*s)*(.75*MU*f*f+MU*f/2+a.m**2*e/(2*a.c))

    assert ans["costs"]["masses"] == pytest.approx(quad(masses, 0, np.inf)[0], rel=1e-9)
    assert ans["costs"]["kinetic"] == pytest.approx(1.75*ymax**2/(3*d))
    assert not ans["closes"]


def test_archive_and_tail_hypotheses(archive):
    a, env = Axis(**archive["axis"]), Envelope(**archive["envelope"])
    for phase in archive["phases"]:
        rows = phase["runs"]
        assert probe.score(rows, env) == phase["checks"]
        assert all(phase["checks"][k] for k in ("finite_pass", "samples_inside", "conditional_close"))
        for r in rows:
            assert r["initial"] > .22
            assert r["direct"] <= r["source"] < 2.4e-7
            assert sum(r["terms"].values()) == pytest.approx(r["source"], rel=1e-10)
            assert r["source"]+r["projection"]+r["closure"] == pytest.approx(r["loss"])
            assert r["loss"] == pytest.approx(sum(b["loss"] for b in r["bins"]))
            assert r["final"] >= r["initial"]-r["loss"]
            assert sum(b["samples"] for b in r["bins"]) == r["steps"]
            assert r["observed"]["source_integral"] < r["tail"]["total"]
            bound = tail(a, r["start"], env)
            assert bound["closes"] and bound["inward"] > .22
            assert bound["total"] == pytest.approx(r["tail"]["total"], rel=1.e-12)
            assert not tail(a, r["start"], replace(env, flux=1.))["closes"]
            assert not tail(a, dict(r["start"], du=.2), env)["closes"]
            with pytest.raises(ValueError):
                tail(a, r["start"], replace(env, growth=env.rate))


def test_score_distinguishes_observation_and_hypothesis(archive):
    rows = deepcopy(archive["phases"][1]["runs"])
    rows[0]["observed"]["flux"] = .1
    checks = probe.score(rows, Envelope())
    assert checks["conditional_close"] and not checks["samples_inside"]
    rows[-1]["loss"] = .003
    assert not probe.score(rows, Envelope())["finite_pass"]
    with pytest.raises(ValueError):
        probe.score(rows[:-1], Envelope())


def test_uniform_tail_box_with_rational_upper_bounds(archive):
    """Allow slack around all eight starts. Future spatial bounds remain hypotheses."""
    from fractions import Fraction as F

    a = Axis(**archive["axis"])
    assert .008 <= a.Q <= .009 and 0 < a.m <= 3 and 1 <= a.c <= 2
    assert 0 < K <= 1 and 0 < MU <= 3 and a.b == .1 and 0 < a.lapse <= 1
    assert abs(a.F) <= 3 and abs(a.potential) <= 1
    assert abs(a.winding) <= 1 and abs(a.magnetic) <= 10
    for group in archive["phases"]:
        for row in group["runs"]:
            x = row["start"]
            assert x["B"] >= .6 and x["A"] <= .4 and x["du"] <= -.25
            assert 0 < x["T"] <= 1e-19 and x["T"]/x["radius"]**3 <= 15
            assert 1.8e-7 <= x["radius"] <= 2e-7 and 0 < x["N"] <= .2
            assert abs(x["phi"]) <= 7 and abs(x["E"]) <= 4 and abs(x["Y"]) <= 1e-10

    d, gamma, T, N = F(1, 10), F(1, 20), F(1, 10**19), F(1, 5)
    # Worst exponential moments, using |E| <= 4+4s.
    Y = (F(1, 10**10)+15*F(1, 10**5)/(d-gamma)
         + 2*F(9, 1000)*3*15*T*N**2*(4/(7*d)+4/(7*d)**2))
    assert Y < F(31, 10000)
    mix = 3/(2*F(8, 1000))*F(2, 10**7)**3*Y
    assert 7+mix/(3*d) < 8
    static = (6*F(9, 1000)**2*10**6+F(3, 2)*(1+N**2)+175+2
              + 5*((N/F(18, 10**8))**2+100))
    masses = F(9, 4)*(64+32+8)+F(3, 2)*10+F(9, 2)*8
    cost = (100*T/(4*d-gamma)+T*T*static/(8*d)+(T*N)**2*masses
            + F(7, 4)*Y*Y/(3*d)+mix)
    assert cost < F(6, 100000)
    assert F(1, 5)-cost > d and F(1, 4)-cost/2 > d and F(2, 5)+cost < 1
