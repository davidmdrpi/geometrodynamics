"""Replay the visibility bounds and check the independent patch equations."""
from fractions import Fraction as Q
import json

import numpy as np
import pytest

from experiments.closure_ledger import vortex_closed_probe as closed
from experiments.vortex_enclosure import run as enclosure
from experiments.vortex_visibility import run
from geometrodynamics.bulk import vortex_visibility as bounds
from geometrodynamics.bulk.vortex_receiver import K, Receiver


def test_exact_core_data_and_belt_lifetime():
    early = json.loads(enclosure.SOURCE.read_text())["runs"]
    late = json.loads(closed.SOURCE.read_text())["local"]
    assert len(early) == 8 and len(late) == 2
    for r in early:
        scale2 = bounds.belt_scale_squared(enclosure.closed_core(r["data"]), True)
        assert scale2 < (Q(".000152")*bounds.DECAY)**2
    for r in late:
        for slow, limit in ((False, "8e-20"), (True, "1.1e-11")):
            scale2 = bounds.belt_scale_squared(r["data"], slow)
            assert scale2 < (Q(limit)*bounds.DECAY)**2
    bad = late[0]["data"]
    with pytest.raises(ValueError, match="clock"):
        bounds.belt_scale_squared(dict(bad, T=".01"), True)
    bad["positions"][5][0] = "1"
    with pytest.raises(ValueError, match="data"):
        bounds.belt_scale_squared(bad, False)


def test_rational_bootstrap_and_screen():
    costs = bounds.belt_bounds()
    for name, limit in dict(initial_phi_squared="7", metric="1.64e-6", vortex="2.48e-5",
                            scalar="2.73e-9", weighted_momentum="7e-11", displacement="1e-7",
                            lifetime=".000157", proper=".00000109").items():
        assert isinstance(costs[name], Q) and 0 < costs[name] < Q(limit)
    ray = bounds.ray_bounds()
    assert 0 < ray["y"] < Q("3e-16")
    assert ray["scaled_outgoing"] < -Q(".55")
    assert 0 < ray["area_factor"] < Q(".28")


@pytest.fixture(scope="module")
def patch():
    p, _ = run.focus.opening.setup()
    return Receiver(p, 120, .48)


def test_static_solution_on_a_bent_slice(patch):
    m = patch
    g = m.bg
    z = np.zeros((2, 8, len(m.f)))
    z[0, :3] = np.log([g["N"], g["W"], g["R"]])
    z[0, 3] = g["chi"]-np.pi/2
    z[0, 5] = g["g"]
    z[0, 3, 0] = 0
    assert abs(m.rhs(.1, z)[:, :, :100]).max() < 1e-6
    assert abs(m.rhs(.1, z, True)[:, :100]).max() < 1e-6
    with pytest.raises(ValueError, match="spacelike"):
        m.rhs(1., z)


def test_moving_slice_chain_rule(patch):
    """Exact samples of functions quadratic in t with both equatorial parities."""
    m, eta = patch, .09
    t = eta*m.f
    d = m.ell-m.p["end"]
    speed, slope = m.bg["N"], m.bg["dN"]
    f = np.array([d if odd else 1+d*d for odd in run.Packet.odd])
    df = np.array([np.ones_like(d) if odd else 2*d for odd in run.Packet.odd])
    ddf = np.array([np.zeros_like(d) if odd else 2+0*d for odd in run.Packet.odd])
    y, v = f*t*t, 2*f*t
    dx = df*speed*t*t
    dxx = (ddf*speed**2+df*speed*slope)*t*t
    dx[4] += m.ax
    dxx[4] += m.axx
    # The wave residual in the tilted formulation is scaled by (1-tilt²).
    a = m.rhs(eta, np.array([y, v]))[1]
    residual = (a-2*m.f*f)*(1-(eta*m.fx)**2)
    exact = m.f*(dxx+m.sources(y, v, dx)-2*f)
    np.testing.assert_allclose(residual[:, :100], exact[:, :100], atol=1e-8, rtol=1e-10)


def test_null_focusing_identity_off_constraint_surface(patch):
    m = patch
    y, v, dx, dxx, vx = np.random.default_rng(61).normal(size=(5, 8, 20))*.25
    C, M = m.constraints(y, v, dx, dxx, vx)
    for sign in (-1, 1):
        s, w, r, chi, a, g, phi, pi = v+sign*dx
        second = 2*(dxx+sign*vx)+m.sources(y, v, dx)
        ricci = (m.F*chi**2+np.exp(-2*y[1])*a**2+g**2
                 +K*(phi**2+np.exp(-6*y[2])*pi**2/m.m2))
        optical = second[1]+3*second[2]-2*s*(w+3*r)+w**2+3*r**2
        assert np.min(ricci) > 0
        np.testing.assert_allclose(optical+ricci, -2*(C+sign*M), atol=1e-10)


def test_homogeneous_lapse_equation(patch):
    """Eliminate scalar kinetic energy using C, retaining a free electric velocity."""
    m = patch
    y, v = np.random.default_rng(84).normal(size=(2, 8, 15))*.3
    y[3] = v[3] = v[4] = 0.
    zero = np.zeros_like(y)
    C = m.constraints(y, v, zero, zero, zero)[0]
    rates = m.sources(y, v, zero)+v*(v[1]+3*v[2])
    # Off-shell, the lapse equation differs from the circle equation by C and winding.
    np.testing.assert_allclose(rates[0]-rates[1], C-np.exp(2*(y[0]-y[1]))*y[5]**2,
                               atol=1e-9)


def archived():
    return json.loads((run.HERE/"results.json").read_text())


def test_replay_and_no_extrapolation():
    data = archived()
    checks = run.score(data["runs"])
    assert checks == data["checks"] and checks["area"] and checks["early"]
    for r in data["runs"]:
        last = r["rows"][-1]
        assert .1104 < last["eta"] < .1106
        assert 2.23 < last["shift"] < 2.24
        assert 119 < last["curvature"] < 121
    with pytest.raises(ValueError, match="outside"):
        run.retarded(run.emission_history(96), 2., 1.)


@pytest.mark.parametrize("field,value", [("emission", 1.903), ("shift", 0.95),
                                          ("proper", 0.), ("factor", 99),
                                          ("sphere", .01), ("expansion", .1)])
def test_reject_bad_event(field, value):
    rows = archived()["runs"]
    rows[0]["rows"][-1][field] = value
    with pytest.raises(ValueError):
        run.score(rows)


@pytest.mark.parametrize("key,value", [("n", 112), ("max_tilt", 1.), ("buffer", .01),
                                        ("peaks", [0., .0001]), ("max_curvature", 90.)])
def test_reject_bad_receiver(key, value):
    rows = archived()["runs"]
    rows[0][key] = value
    with pytest.raises(ValueError):
        run.score(rows)


def test_receiver_initial_slice_and_sampling_checks():
    rows = archived()["runs"]
    rows[0]["rows"][0]["expansion"] *= 2
    with pytest.raises(ValueError, match="handoff"):
        run.score(rows)
    rows = archived()["runs"]
    rows[0]["rows"].pop(1)
    with pytest.raises(ValueError, match="missing"):
        run.score(rows)
