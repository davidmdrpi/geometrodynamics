"""Checks behind docs/egb_neck_breathing.md."""

import math

import numpy as np
import pytest

from geometrodynamics.bulk import egb_neck as egb
from geometrodynamics.bulk.negative_egb import linearised_field_equation
from geometrodynamics.waves.antipodal_complex_structure import handle_geometry
from geometrodynamics.waves.neck_restoring import neck_acceleration as einstein_acceleration

POINT = np.array([0.3, 0.0, 0.7, 1.1, 0.4])


def _warped(lapse, radial, radius):
    def metric(x):
        t, s, p, q, _ = x
        r2 = radius(t, s) ** 2
        return np.diag([-lapse(t, s) ** 2, radial(t, s) ** 2, r2, r2 * math.sin(p) ** 2,
                        r2 * (math.sin(p) * math.sin(q)) ** 2])
    return metric


@pytest.mark.parametrize("coupling", [0.0, 0.13, -0.21])
def test_centre_equations_against_the_full_tensor(coupling):
    """A moving neck with varying lapse and radial metric, even in s."""
    def lapse(t, s):
        return 1 + t / 5 + s * s * (1 + t) / 3

    def radial(t, s):
        return 1 + t * t / 2 + s * s / 4 + t / 7

    def radius(t, s):
        return 1 + t / 3 + 0.6 * t * t + s * s * (2 + t) / 5

    t, n, lam, b = 0.3, lapse(0.3, 0), radial(0.3, 0), radius(0.3, 0)
    rate, speed = 1 / 3 + 1.2 * t, (1 / 3 + 1.2 * t) / n
    acceleration = (1.2 - rate * 0.2 / n) / n ** 2
    metric = _warped(lapse, radial, radius)
    mixed = np.linalg.inv(metric(POINT)) @ linearised_field_equation(metric, POINT, coupling)
    assert egb.neck_acceleration(b, speed, mixed[1, 1], coupling) == pytest.approx(
        acceleration, rel=2e-5)
    # The energy equation fixes the flare with the same factor.
    flare = 0.4 * (2 + t) / lam ** 2 - (t + 1 / 7) / (n * lam) * speed
    density = 3 / b ** 3 * (b * (1 + speed ** 2) - flare * egb.inertia_factor(b, speed, coupling))
    assert -mixed[0, 0] == pytest.approx(density, rel=2e-5)


@pytest.mark.parametrize("coupling", [0.0, 0.05, -0.1])
def test_static_neck_stress_and_null_energy(coupling):
    b, flare = 0.8, 1.3
    metric = _warped(lambda t, s: 1 + 0.2 * s * s, lambda t, s: 1.0,
                     lambda t, s: b + b * s * s / (2 * flare ** 2))
    mixed = np.linalg.inv(metric(POINT)) @ linearised_field_equation(metric, POINT, coupling)
    assert mixed[1, 1] == pytest.approx(egb.static_pressure(b), rel=1e-5)
    assert mixed[1, 1] - mixed[0, 0] == pytest.approx(egb.null_energy(b, flare, coupling), rel=1e-5)


def test_einstein_limit_and_vacuum_mass():
    assert egb.neck_acceleration(0.7, 0.2, -1.1, 0) == pytest.approx(
        einstein_acceleration(0.7, 0.2, -1.1))
    # Without matter F B^2 + 2 alpha F^2 is conserved, with F = 1 + speed^2.
    b, v, alpha, h = 0.7, 0.4, 0.09, 1e-6

    def mass(radius, speed):
        f = 1 + speed ** 2
        return f * radius ** 2 + 2 * alpha * f ** 2

    a = egb.neck_acceleration(b, v, 0, alpha)
    assert (mass(b + v * h, v + a * h) - mass(b - v * h, v - a * h)) / (2 * h) == pytest.approx(
        0, abs=1e-8)


@pytest.mark.parametrize("coupling", [-0.03, 0, 0.02, 0.16])
@pytest.mark.parametrize("response", [0, 2, 6])
def test_coupling_rescales_the_frequency_and_keeps_the_neutral_point(coupling, response):
    b, dq = 0.2, 1e-6
    if b * b + 4 * coupling == 0:
        pytest.skip("degenerate")
    slope = sum(sign * egb.neck_acceleration(
        b + sign * dq, 0, egb.static_pressure(b) * (1 + sign * dq / b) ** -response, coupling)
        for sign in (1, -1)) / (2 * dq)
    expected = egb.frequency_squared(b, response, coupling)
    assert -slope == pytest.approx(expected, rel=1e-5, abs=1e-4)
    assert (expected == 0) == (response == 2)
    # Frequency squared times the null-energy deficit does not see the coupling.
    assert expected * egb.null_energy(b, 0.5, coupling) == pytest.approx(
        -3 * (response - 2) / (b * 0.5) ** 2)


def _field_equation(riemann, coupling):
    """G + alpha H from a lower-index Riemann tensor in an orthonormal frame."""
    g = np.diag([-1.0, 1, 1, 1, 1])
    ricci = np.einsum("ac,abcd->bd", g, riemann)
    scalar = np.einsum("ab,ab", g, ricci)
    up = np.einsum("abcd,be,cf,dh->aefh", riemann, g, g, g)
    ricci_up = g @ ricci @ g
    gauss_bonnet = (scalar ** 2 - 4 * np.sum(ricci * ricci_up)
                    + np.einsum("aefh,ab,befh", up, g, riemann))
    lanczos = 2 * (scalar * ricci - 2 * ricci @ g @ ricci
                   - 2 * np.einsum("acbd,cd->ab", riemann, ricci_up)
                   + np.einsum("acde,bcde->ab", riemann, up)) - 0.5 * g * gauss_bonnet
    return ricci - 0.5 * scalar * g + coupling * lanczos


def _wave_response(planes, coupling, axis, polarisation):
    """Field-equation matrix for a unit wave, divided by its diagonal GR size."""
    g = np.diag([-1.0, 1, 1, 1, 1])
    background = np.zeros((5,) * 4)
    for a in range(5):
        for b in range(5):
            if a != b:
                background[a, b, a, b] += planes[a, b] * g[a, a] * g[b, b]
                background[a, b, b, a] -= planes[a, b] * g[a, a] * g[b, b]
    k, h = np.zeros(5), np.zeros((5, 5))
    k[axis] = 1
    h[polarisation] = h[polarisation[::-1]] = 1
    wave = -0.5 * (np.einsum("bc,a,d->abcd", h, k, k) + np.einsum("ad,b,c->abcd", h, k, k)
                   - np.einsum("ac,b,d->abcd", h, k, k) - np.einsum("bd,a,c->abcd", h, k, k))
    # The equation is quadratic in curvature, so a unit central difference is exact.
    return (_field_equation(background + wave, coupling)
            - _field_equation(background - wave, coupling))


@pytest.mark.parametrize("coupling", [-0.3, 0.0, 0.1, 0.9])
def test_shear_symbol_from_the_full_field_equation(coupling):
    """Axes: 0 time, 1 along the neck, 2 to 4 on the sphere."""
    b, flare = 0.8, 1.3
    planes = np.zeros((5, 5))
    planes[2:, 2:] = 1 / b ** 2
    planes[1, 2:] = planes[2:, 1] = -1 / flare ** 2
    planes[0, 1] = planes[1, 0] = 0.77  # a static lapse gradient, which must drop out
    along_sphere, along_neck = egb.tensor_time_coefficients(b, flare, coupling)
    for polarisation, axis, expected in (((1, 3), 2, along_sphere), ((2, 3), 1, along_neck)):
        time = _wave_response(planes, coupling, 0, polarisation)
        space = _wave_response(planes, coupling, axis, polarisation)
        assert time[polarisation] == pytest.approx(-expected)
        assert space[polarisation] == pytest.approx(1)
        for matrix in (time, space):  # no other component is sourced
            matrix[polarisation] = matrix[polarisation[::-1]] = 0
            assert np.abs(matrix).max() < 1e-12


def test_window_and_slowest_neck():
    for b, flare in ((0.2, 0.2), (0.2, 0.9)):
        low, high = egb.coupling_window(b, flare)
        for fraction in (0.01, 0.5, 0.99):
            alpha = low + fraction * (high - low)
            assert min(egb.tensor_time_coefficients(b, flare, alpha)) > 0
            assert egb.null_energy(b, flare, alpha) < 0
            assert egb.frequency_squared(b, 6, alpha) > egb.slowest_frequency_squared(b, flare, 6)
        for alpha in (low * 1.01, high * 1.01):
            assert min(egb.tensor_time_coefficients(b, flare, alpha)) < 0
        assert egb.slowest_frequency_squared(b, flare, 6) == pytest.approx(4 / (b * b + flare ** 2))


@pytest.mark.parametrize("a, excess", [(0.085, 6.494e-4), (0.115, 2.1671e-3)])
def test_registered_necks(a, excess):
    b = handle_geometry(a)[0]
    # The bulk-sized coupling that would give 5/2 with n = 6 lies far outside the window.
    needed = (4 / 6.25 - b * b) / 4
    assert egb.frequency_squared(b, 6, needed) == pytest.approx(6.25)
    assert needed > 700 * egb.coupling_window(b, b)[1]
    assert egb.tensor_time_coefficients(b, b, needed)[1] < -3000
    # Largest departure from neutrality that still allows 5/2 inside the window.
    assert 6.25 * 2 * b * b == pytest.approx(excess, rel=1e-3)
    assert egb.slowest_frequency_squared(b, b, 2 + excess) == pytest.approx(6.25, rel=1e-3)
