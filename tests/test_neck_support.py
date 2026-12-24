"""Supports of the neck that follow from an action: how they answer to sliding, and which shapes of the neck grow."""

import math

import numpy as np
import pytest
import sympy as sp
from scipy.integrate import solve_ivp

from geometrodynamics.bulk import neck_support as ns
from geometrodynamics.bulk.gauss_bonnet import _riemann

FLUX, RATE, HERE = 0.42, 0.8, np.array([0.1, 1.7, 0.9, 1.1, 0.3])         # t, r, chi, theta, phi


def perturbed(kind, index, size, start, begin=HERE[1]):
    """The perturbed metric and form field as functions of the point, from the equations of the module."""
    q = math.sqrt(FLUX)
    rates = ns.vector_rates if kind == "vector" else ns.scalar_rates
    parts = [solve_ivp(lambda r, y: rates(r, y, RATE, FLUX, index), (begin, begin + d), start, method="DOP853",
                       max_step=0.005, rtol=1e-13, atol=1e-15, dense_output=True).sol for d in (-0.02, 0.02)]

    def harmonic(x):                                        # and its derivative
        if kind == "vector":                                # l = 2
            return math.sin(x) ** 2 * math.cos(x), 2 * math.sin(x) * math.cos(x) ** 2 - math.sin(x) ** 3
        y = math.sin((index + 1) * x) / math.sin(x)
        return y, ((index + 1) * math.cos((index + 1) * x) - y * math.cos(x)) / math.sin(x)

    def metric(point):
        t, r, x, th, _ = point
        f, y, e = ns.hole(r, FLUX)[0], parts[int(r > begin)](r), size * math.exp(RATE * t) * harmonic(x)[0]
        g = np.diag([-f, 1 / f, r * r, (r * math.sin(x)) ** 2, (r * math.sin(x) * math.sin(th)) ** 2])
        if kind == "vector":
            g[0, 4] = g[4, 0] = y[0] * e * math.sin(th) ** 2
            g[1, 4] = g[4, 1] = y[1] * e * math.sin(th) ** 2
        else:
            g[0, 0] -= f * y[0] * e
            g[0, 1] = g[1, 0] = y[1] * e
            g[1, 1] -= (y[0] + y[2]) * e / f
            g[2:, 2:] *= 1 + y[2] * e
        return g

    def field(point):
        """The three-form, or for the vector harmonics the two-form dual to it."""
        t, r, x, th, _ = point
        y, e, (Y, dY) = parts[int(r > begin)](r), size * math.exp(RATE * t), harmonic(x)
        if kind == "vector":
            F, ring = np.zeros((5, 5)), math.sin(th) ** 2
            F[0, 1], F[0, 4], F[1, 4] = -q / r ** 3, RATE * y[2] * e * ring * Y, y[3] * e * ring * Y
            F[2, 4], F[3, 4] = y[2] * e * ring * dY, y[2] * e * math.sin(2 * th) * Y
            return F - F.T
        H, sphere = np.zeros((5, 5, 5)), math.sin(x) ** 2 * math.sin(th)
        for (a, b, c), value in {(2, 3, 4): q - index * (index + 2) * y[3] * e * Y, (1, 3, 4): y[4] * e * dY,
                                 (0, 3, 4): RATE * y[3] * e * dY}.items():
            H[a, b, c] = H[b, c, a] = H[c, a, b] = value * sphere
            H[b, a, c] = H[a, c, b] = H[c, b, a] = -value * sphere
        return H
    return metric, field


def left_over(kind, index, size, start):
    """Einstein's equations and the form field's own equation, from numerical derivatives of the full metric.

    Two steps are combined so that the error of the derivatives, which goes as the step squared, drops out.
    """
    fine, coarse = (equations(kind, index, size, start, step) for step in (1e-3, 2e-3))
    return [(4 * a - b) / 3 for a, b in zip(fine, coarse)]


def equations(kind, index, size, start, step):
    metric, field = perturbed(kind, index, size, start)
    g, F = metric(HERE), field(HERE)
    up = np.linalg.inv(g)
    ricci = np.einsum("mamb->ab", _riemann(metric, HERE, step))
    if kind == "vector":
        square = np.einsum("ac,bd,cd->ab", F, F, up)
        source = 6 * square - g * np.sum(up * square)
    else:
        square = np.einsum("acd,bef,ce,df->ab", F, F, up, up)
        source = 3 * square - 2 / 3 * g * np.sum(up * square)

    def raised(point):
        g = metric(point)
        up, F = np.linalg.inv(g), field(point)
        F = np.einsum("ab,ai,bj->ij", F, up, up) if kind == "vector" else np.einsum("abc,ai,bj,ck->ijk", F, up, up, up)
        return math.sqrt(-np.linalg.det(g)) * F
    flow = sum((raised(HERE + step * u) - raised(HERE - step * u))[i] / (2 * step) for i, u in enumerate(np.eye(5)))
    return ricci - source, flow


def allowed(index, r, *fixed):
    """Random start values that satisfy the constraint, with the given entries zero."""
    y = np.random.default_rng(index).normal(size=5)
    c = ns.scalar_constraint(r, np.array(RATE), FLUX, index)
    c[list(fixed)] = y[list(fixed)] = 0
    return y - c * (c @ y) / (c @ c)


@pytest.mark.parametrize("kind, index", [("scalar", 2), ("scalar", 3), ("scalar", 5), ("vector", 2)])
def test_the_shape_equations_solve_einsteins_equations(kind, index):
    """Checked with the full Riemann tensor of the perturbed metric, which shares no algebra with the module."""
    start = np.array([1.0, -0.7, 0.4, 0.9]) if kind == "vector" else allowed(index, HERE[1])
    size = 1e-4                                                     # the third order is then below 1e-5
    rest, plus, minus = (left_over(kind, index, e, start) for e in (0.0, size, -size))
    for a, b, c in zip(rest, plus, minus):
        assert np.max(np.abs(a)) < 1e-7
        assert np.max(np.abs(b - c)) / (2 * size) < 1e-5            # first order in the perturbation
    if kind == "scalar":                                            # a violated constraint is seen
        wrong = [left_over(kind, index, e, start + [0, 0, 0.1, 0, 0])[0] for e in (size, -size)]
        assert np.max(np.abs(wrong[0] - wrong[1])) / (2 * size) > 1e-2


@pytest.mark.parametrize("k", [2, 3, 6])
def test_the_mirror_conditions_are_the_junction_conditions_of_pure_tension(k):
    """With B = 0 and W' = 0 at r = 1 the extrinsic curvature stays the same multiple of the metric."""
    metric, _ = perturbed("scalar", k, 1e-4, allowed(k, 1.0, 1, 4), begin=1.0)
    point, h = np.array([0.1, 1.0, 0.9, 1.1, 0.3]), 1e-4
    out, along = np.array([0, h, 0, 0, 0]), [0, 2, 3, 4]
    bend = (metric(point + out) - metric(point - out)) / (4 * h) * math.sqrt(np.linalg.inv(metric(point))[1, 1])
    g = metric(point)
    tension = math.sqrt(ns.hole(1.0, FLUX)[0])
    assert np.allclose(bend[np.ix_(along, along)], tension * g[np.ix_(along, along)], atol=2e-7)
    assert abs(np.diff(ns.hole(1.0, FLUX))) < 1e-15                 # the brane sits where light can circle


def test_only_the_antipodal_neck_has_growing_shapes():
    assert ns.growing_modes(FLUX, 3, "antipodal") == pytest.approx(2, abs=1e-6)
    for k in (2, 3, 4):
        assert ns.growing_modes(FLUX, k) == pytest.approx(0, abs=1e-6)
    assert ns.growing_modes(FLUX, 2, "vector") == pytest.approx(0, abs=1e-6)


@pytest.mark.parametrize("flux", [0.42, 0.47])
def test_a_passage_with_this_brane_has_growing_shapes_of_even_degree(flux):
    """The same condition for a brane between two different sides, where every degree can bend it."""
    for k in (2, 4, 6):
        assert ns.growing_modes(flux, k, "antipodal") == pytest.approx(2, abs=1e-6)


def test_the_count_sees_a_mode_that_is_there():
    """The found mode is a zero, does not depend on the outer radius, and lies inside the counted region."""
    s = ns.bending_mode(FLUX, 3)
    beside = ns.at_the_neck([s, s + 0.05], FLUX, 3, "antipodal")
    assert abs(beside[0]) < 1e-6 * abs(beside[1])
    assert s == pytest.approx(ns.bending_mode(FLUX, 3, far=20.0), abs=2e-3)
    assert 0.05 < s.real < 0.08 and s.imag < 6
    assert ns.growing_modes(FLUX, 3, "antipodal", margin=s.real + 0.02) == pytest.approx(0, abs=1e-6)


def test_a_ghost_scalar_answers_with_half_of_the_pull():
    """rho^3 N' is constant for any static massless scalar, because R_tt = 0."""
    assert ns.push_over_pull(ns.scalar_lag()) == pytest.approx(0.5, abs=1e-15)
    run = solve_ivp(lambda s, y: [y[1], 2 / y[0] ** 5, 1 / y[0] ** 3], (0, 4000), [1, 0, 0], rtol=1e-11, atol=1e-13)
    assert 2 * run.y[2, -1] == pytest.approx(ns.scalar_lag(), rel=1e-6)


def test_a_fluid_with_a_radial_flux_pushes_harder_but_not_hard_enough():
    lags = [ns.fluid_response(c)["lag"] for c in (0.01, 0.1, 0.5, 1.0, 100.0)]
    k = [ns.push_over_pull(lag) for lag in lags]
    assert k == sorted(k, reverse=True) and 0.80 < k[-1] and k[0] < 0.93
    for sound2 in (0.1, 1.0):
        r = ns.fluid_response(sound2)
        assert r["slide"] == pytest.approx(0.25, abs=1e-4)          # demanded by the ts equation, which is not used
        assert r["at_centre"] < 0                                   # the push that an evenly dense fluid cannot give


def test_the_fluid_and_the_flux_hold_the_neck_at_rest():
    """Field equations of rho'^2 = 1 - 1/rho^4 with N = 1: e_q = 3 / rho^6 = -e_fluid / 2 and no fluid pressure."""
    r = sp.symbols("rho", positive=True)
    turn2 = 1 - 1 / r ** 4
    bend = sp.diff(turn2, r) / 2
    tt, ss = 3 * (1 - turn2 - r * bend) / r ** 2, 3 * (turn2 - 1) / r ** 2
    sphere = 2 * bend / r + (turn2 - 1) / r ** 2
    assert sp.simplify(tt - (3 - 6) / r ** 6) == 0 == sp.simplify(ss + 3 / r ** 6) == sp.simplify(sphere - 3 / r ** 6)


def test_runaway():
    s = ns.runaway(1.0, 3.3)
    assert s * math.tanh(s * math.pi / 2) == pytest.approx(2 * 3.3 / 8)
    assert ns.runaway(-1.0, 3.3) == 0
    assert ns.brane_lag(0.4) == pytest.approx(1 / ns.hole(1.0, 0.4)[0])
