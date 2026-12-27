"""Check the moving energy, axis trace, sufficient constants and sampling limits."""

import json
from dataclasses import asdict
from fractions import Fraction as Q
from math import log, pi, sqrt

import numpy as np
import pytest
from scipy.integrate import quad

from experiments.closure_ledger import vortex_characteristic_probe as probe
from geometrodynamics.bulk.vortex_characteristic import (
    ELL, TRACE, Hypotheses, boundary_flux, diagnostic, estimate, even_polynomial,
    tensor_bounds, trace_bound,
)
from geometrodynamics.waves.vortex_packet import K, pull

DATA = probe.ROOT/"runs/20261226_vortex_characteristic_probe/probe.json"


def disk(f, radius):
    return 2*pi*quad(lambda r: r*f(r), 0., radius)[0]


def test_moving_energy_identity_for_free_radial_wave():
    # Exact 2D wave with displacement r^4 and no initial velocity.
    def fields(t, r):
        return r**4+8*t*t*r*r+8*t**4/3, 16*t*r*r+32*t**3/3, 4*r**3+16*t*t*r

    t, L, speed = .23, .64, 1.2

    def integral(dt):
        return disk(lambda r: sum(x*x for x in fields(t+dt, r))/2, L-speed*dt)

    u, ut, ur = fields(t, L)
    edge = boundary_flux(ut, ur, 0., u, speed)
    source = disk(lambda r: np.prod(fields(t, r)[:2]), L)
    h = 1.e-6
    assert (integral(h)-integral(-h))/(2*h) == pytest.approx(2*pi*L*edge+source, rel=1.e-8)
    assert edge < 0
    assert boundary_flux(2, 2, 0, 0, 1) == 0
    assert boundary_flux(2, 2, 3, 4, 1) == -12.5
    assert boundary_flux(2, 2, 0, 0, .99) > 0


def test_green_kernel_and_trace_for_quartic_wave():
    L = .84
    T, t = L/3, .31

    def kernel(r):
        return log(L/r)-(1-(r/L)**2)/2

    assert disk(lambda r: kernel(r)**2, L) == pytest.approx(5*pi*L**2/24)
    mean = disk(lambda r: 16*r*r+32*t*t, L)/(pi*L**2)
    assert mean-disk(lambda r: 64*kernel(r), L)/(2*pi) == pytest.approx(32*t*t)
    # On the x-axis the Hessian is diagonal. The third derivative has
    # xxx and three xyy components, the fourth has xxxx, yyyy and six xxyy.
    first = sqrt(disk(lambda r: (4*r**3+16*t*t*r)**2+(32*t*r)**2
                      +(12*r*r+16*t*t)**2+(4*r*r+16*t*t)**2, L))
    third = sqrt(disk(lambda r: (24*r)**2+3*(8*r)**2+2*24**2+6*8**2, L))
    assert T*16*t*t < trace_bound(T, first, third) <= TRACE*(first+T*T*third)
    # With t = 0 and displacement (1-r^2/L^2)^6 the mean Laplacian
    # vanishes. The fourth-derivative term in the identity is essential.
    def lap2(r):
        z = (r/L)**2
        return 16*30*(1-z)**2*(2-20*z+30*z*z)/L**4

    assert -disk(lambda r: kernel(r)*lap2(r), L)/(2*pi) == pytest.approx(-24/L**2)


def test_sufficient_box_by_rational_majorants():
    T, ell, C = Q(1, 10**19), Q(1, 10**10), 10**7
    assert 3*T*C < Q(1, 10)
    growth = T*(2+6*C)+11*ell*C
    assert growth < Q(1, 20)
    cost = 24*T*10**8/(Q(4, 10)+Q(1, 20)-Q(1, 10))
    # Both squared trace coefficients with pi replaced by 3 from below.
    assert max(Q(1, 54), Q(45, 288)) < Q(2, 5)**2
    bound = Q(2, 5)*(Q(1, 10**5)+cost)
    assert bound < Q(1, 10**5) and Q(125, 2)*bound < Q(1, 1000)
    assert 3*Q(59994, 100000)-4*Q(40006, 100000) > Q(1, 10)
    ans = estimate()
    # A separate calculation by integrating the saturating comparison ODE.
    g = float(growth)
    def integrand(x):
        a = 1.e-5*np.exp(-(0.1-g)*x)
        b = 24.e-11*(np.exp(-(0.1-g)*x)-np.exp(-.4*x))/(.3+g)
        return TRACE*(a+b)

    impulse = quad(integrand, 0., np.inf, epsabs=1.e-17)[0]
    assert ans["weighted_flux"] == pytest.approx(impulse, rel=1.e-12)
    assert impulse < 4.35e-5
    assert ans["sufficient"] and ans["curvature"] < float(bound)
    assert ans["growth"] == pytest.approx(float(growth), rel=1.e-14)
    assert ans["drive_cost"] == pytest.approx(float(cost), rel=1.e-14)


@pytest.mark.parametrize("kwargs", [dict(floor=.08), dict(drive_growth=.46),
                                    dict(coefficients=1.e8), dict(T0=ELL, coefficients=1.e10),
                                    dict(drive=-1), dict(energy=np.nan)])
def test_invalid_inequality(kwargs):
    with pytest.raises(ValueError):
        estimate(Hypotheses(**kwargs))


def test_insufficient_budget():
    for h in (Hypotheses(energy=3.e-5), Hypotheses(drive=1.e14), Hypotheses(exponent=.06)):
        assert not estimate(h)["sufficient"]


@pytest.mark.parametrize("width", probe.WIDTHS)
def test_reconstruction_and_no_later_flux_input(width):
    ratio = .4
    z = (ratio**-1*(np.arange(width)+.5))**2
    coeff = even_polynomial((2-3*z+z*z)[None, None, :], np.array([ratio]))[0, 0]
    np.testing.assert_allclose(coeff[:3], [2, -3, 1], atol=1.e-9)
    # Cartesian tensor norms at the origin for this quartic, T = 1.
    sizes = tensor_bounds(coeff, 4)
    assert sizes[2] >= sqrt(2)*6/9
    assert sizes[4] >= sqrt(2*24**2+6*8**2)/81
    p = dict(lapse=.2, mass_vector=2.5, q2=.008**2)
    T = np.array([1.e-19, 4.e-20])
    h = 3*T*p["lapse"]/ratio
    data = np.zeros((2, 8, width))
    data[:, 3] = 4
    data[:, 4] = .25
    data[:, 7] = .75
    terms, C, drive, inverse = diagnostic(p, T, h, data, width)
    assert terms[0] == pytest.approx(3*sqrt(pi)*T[0]*np.hypot(.25, .75)/ELL, rel=1.e-13)
    assert not np.any(terms[1:]) and not C.any()
    np.testing.assert_allclose(drive, pull(p))
    np.testing.assert_allclose(inverse, 1/ratio)
    data[1, [4, 7]] = z
    for a, b in zip(diagnostic(p, T, h, data, width), (terms, C, drive, inverse)):
        np.testing.assert_array_equal(a, b)


def test_scaled_metric_derivatives_and_drive():
    p = dict(lapse=.5, mass_vector=2., q2=.008**2)
    T = np.array([1.e-19])
    # b_vec comes from Z=T*z^2 and a=2*z^2, with z=x/(3T).
    # The largest derivative sum is at k=1. V=1 and phi=1+z^2.
    z2 = ((np.arange(6)+.5)/.25)**2
    data = np.zeros((1, 8, 6))
    data[0, 1] = T[0]*z2
    data[0, 5] = 2*z2
    data[0, 3] = 1+z2
    _, C, drive, _ = diagnostic(p, T, 3*T*p["lapse"]/.25, data, 6)
    assert C[0] == pytest.approx(4*sqrt(2)/3+4/9, rel=1.e-10)
    assert drive[0] == pytest.approx(2*pull(p), rel=1.e-10)


def test_archive_and_invisible_smooth_bump():
    data = json.loads(DATA.read_text())
    assert not data["continuum_verified"]
    assert data["hypotheses"] == asdict(Hypotheses())
    assert data["bound"] == pytest.approx(estimate(), rel=1.e-14)
    rows = data["reconstructions"]
    assert len({(r["n"], r["variant"]) for r in rows}) == len(rows) == 8
    for row in rows:
        assert row["samples"] > 400 and row["T0"] <= Hypotheses().T0
        assert tuple(d["width"] for d in row["diagnostics"]) == probe.WIDTHS
        for d in row["diagnostics"]:
            assert d["inside"] and d["initial_energy"] <= 1.e-5
            assert sum(d["initial_terms"]) == pytest.approx(d["initial_energy"], rel=1.e-14)
            assert d["max_coeff"] <= 1.e7 and d["max_drive"] <= 1.e8
    ratio = min(row["min_cell_over_disk"] for row in rows)
    assert ratio > 3.e7

    # Pi/T as a function of z=x/(3T). Smooth and flat at z=1.
    def bump(z):
        return 1.e-3*np.exp(-z*z/(1-z*z)) if abs(z) < 1 else 0.

    assert all(bump((i+.5)*ratio) == 0 for i in range(10))
    h = 1.e-4
    curvature = 2*(bump(0)-bump(h))/(9*h*h)
    assert curvature == pytest.approx(2.e-3/9)
    assert (2*sqrt(K)/3)*curvature > 1.e-5
