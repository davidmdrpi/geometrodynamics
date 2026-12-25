"""Shapes of the smooth neck: the equations against numerical derivatives, and what the count of growing modes sees."""

import math

import numpy as np
import pytest
from scipy.linalg import expm

from geometrodynamics.bulk import neck_shapes as ns
from geometrodynamics.waves.flux_exchange import MovingNeck

HERE = np.array([0.2, 0.3, 0.8, 0.21, -0.13, 0.32])        # z, theta, x, and three coordinates u of the sphere
STEP, SIZE = 4e-3, 1e-3


def slopes(f, X):
    """All first derivatives, to fourth order"""
    out = []
    for step in STEP * np.eye(6):
        out.append((f(X - 2 * step) - 8 * f(X - step) + 8 * f(X + step) - f(X + 2 * step)) / (12 * STEP))
    return np.array(out)


def frame(X, flux):
    """The frame of the neck at rest. On the sphere it is left-invariant, with U = sqrt(1 - u^2) - i u.sigma."""
    x, u = X[2], X[3:]
    R, w = math.sqrt(x * x + 1), math.sqrt(1 - u @ u)
    N = math.sqrt(1 - flux / R ** 2)
    e = np.diag([N, x / R / math.sqrt(1 - flux), 1 / N, 0, 0, 0])
    e[3:, 3:] = R * (w * np.eye(3) + np.outer(u, u) / w - np.einsum("ljm,l->mj", ns.EPSILON, u))
    return e


def disturbance(X, k, m, q, profile, basis):
    """h_ab and B_ab in this frame, for a function of degree k and any profile along x"""
    u, d = X[3:], X[2] - HERE[2]
    s = math.sqrt(u @ u)
    Y = expm(-2j * math.asin(s) / s * np.einsum("i,iab->ab", u, ns._spin(k / 2)))[0]
    v = (basis @ (profile[0] + profile[1] * d + profile[2] * d * d / 2)).reshape(36, k + 1) @ Y
    t = np.einsum("p,pab->ab", v * np.exp(1j * (q * X[0] + m * X[1])), ns.TENSORS)
    return (t + t.T) / 2, (t - t.T) / 2


def by_hand(k, m, q, flux, profile, basis, size):
    """The equations with the gauge terms, for the full metric and three-form with a disturbance of this size.

    ``R_ab - (H_acd H_b^cd - g_ab H^2 / 6) / 4 - nabla_(a W_b)`` with W from the difference of the two connections, and
    ``-(nabla^c H_cab + d(div B)_ab) / 2``.
    """
    def rest(X):
        return frame(X, flux).T @ frame(X, flux)

    def g(X):
        return frame(X, flux).T @ (np.eye(6) + size * disturbance(X, k, m, q, profile, basis)[0]) @ frame(X, flux)

    def B(X):
        return frame(X, flux).T @ (size * disturbance(X, k, m, q, profile, basis)[1]) @ frame(X, flux)

    def H(X):
        d = slopes(B, X)
        out = (d + np.einsum("abc->cab", d) + np.einsum("abc->bca", d)).astype(complex)
        sphere = frame(X, flux)[3:, 3:] / math.sqrt(X[2] ** 2 + 1)
        out[3:, 3:, 3:] += math.sqrt(8 * flux) * np.linalg.det(sphere) * ns.EPSILON
        return out

    def connection(X, g):
        d = slopes(g, X)
        return np.einsum("ad,bdc->abc", np.linalg.inv(g(X)), d + d.transpose(2, 1, 0) - d.transpose(1, 0, 2)) / 2

    def W(X):
        return g(X) @ np.einsum("abc,bc->a", connection(X, g) - connection(X, rest), np.linalg.inv(g(X)))

    def raised(X):
        up = np.linalg.inv(g(X))
        return np.sqrt(np.linalg.det(g(X))) * np.einsum("def,da,eb,fc->abc", H(X), up, up, up)

    def divergence(X):
        G, d, b = connection(X, rest), slopes(B, X), B(X)
        d = d - np.einsum("dca,db->cab", G, b) - np.einsum("dcb,ad->cab", G, b)
        return np.einsum("ca,cab->b", np.linalg.inv(rest(X)), d)

    G, dG = connection(HERE, g), slopes(lambda X: connection(X, g), HERE)
    ricci = (np.einsum("aabc->bc", dG) - np.einsum("caba->bc", dG) + np.einsum("aae,ebc->bc", G, G)
             - np.einsum("ace,eba->bc", G, G))
    up, field = np.linalg.inv(g(HERE)), H(HERE)
    square = np.einsum("acd,bef,ce,df->ab", field, field, up, up)
    gauge = slopes(W, HERE) - np.einsum("abc,a->bc", G, W(HERE))
    metric = ricci - (square - g(HERE) * np.sum(up * square) / 6) / 4 - (gauge + gauge.T) / 2
    curl, back = slopes(divergence, HERE), np.linalg.inv(frame(HERE, flux))
    current = np.einsum("ccab->ab", slopes(raised, HERE)) / np.linalg.det(frame(HERE, flux))
    form = rest(HERE) @ current @ rest(HERE) + curl - curl.T
    return np.array([back.T @ metric @ back, -back.T @ form @ back / 2])


@pytest.mark.parametrize("k, two_J, m, flux", [(0, 0, 0, 0.44), (2, 2, 1, 0.44), (3, 1, 1, 0.58), (4, 0, 2, 0.72)])
def test_the_equations_are_those_of_the_full_theory(k, two_J, m, flux):
    """For arbitrary fields, not only for solutions. The two sides share no algebra."""
    q, rng = 0.7, np.random.default_rng(k)
    g = ns.background(HERE[2:3], flux)
    N, dN = g["N"][0], g["dN"][0]
    for part in ns.sector(k, two_J):
        n = part["size"]
        f = rng.normal(size=(3, n)) + 1j * rng.normal(size=(3, n))
        scale = (1j * q) ** part["odd"]
        zero, first, second = (c[0] for c in ns._equations(part, g, flux, m, q))
        value = scale * (zero @ f[0] + first @ (N * f[1]) + second @ (N * N * f[2] + dN * f[1]))
        module = np.array(disturbance(HERE, k, m, q, [value, 0 * value, 0 * value], part["basis"]))
        up, down = (by_hand(k, m, q, flux, scale * f, part["basis"], size) for size in (SIZE, -SIZE))
        assert np.abs((up - down) / (2 * SIZE) - module).max() < 1e-4 * np.abs(module).max()


def test_without_flux_it_is_the_unstable_black_string():
    """This neck is a Euclidean black hole times time. Its one growing mode is the critical wave number 1.269."""
    out = ns.growing(0.0, 0, 0)
    assert len(out["shapes"]) == 1 and out["shapes"][0].real == pytest.approx(1.269, abs=1e-3)


@pytest.mark.parametrize("flux", [0.05, 0.2, 0.28])
def test_the_radius_runs_away_as_in_the_moving_model(flux):
    """Two separate derivations: this one in the gauge of the module, the other from the energy of the moving neck."""
    rate, = ns.growing(flux, 0, 0)["shapes"]
    b = 0.01
    assert b * math.sqrt(-MovingNeck(b, flux).swing[0]) == pytest.approx(rate.real, rel=0.01)


@pytest.mark.parametrize("grid", [{}, dict(points=60, scale=2.0, turn=0.3)])
def test_the_count_sees_even_a_slow_mode(grid):
    """Just below the flux 1/3 the radius runs away at a rate of only 0.0019 / b."""
    out = ns.growing(0.33333, 0, 0, least=0.001, **grid)
    assert len(out["shapes"]) == 1 and out["shapes"][0].real == pytest.approx(0.0019, abs=1e-4)
    assert not ns.growing(0.33334, 0, 0, least=0.001, **grid)["shapes"]


@pytest.mark.parametrize("flux", [0.44, 0.72])
def test_no_shape_grows(flux):
    """Four of the cases of the registered scan. k + m is odd in the last two, which BAM's map does not allow."""
    for k, m in ((0, 0), (3, 1), (3, 0), (2, 1)):
        out = ns.growing(flux, k, m, least=0.001)
        assert out["shapes"] == [] and out["unmatched"] == 0


def test_growing_coordinates_are_taken_out():
    """A solution that only moves the coordinates grows here. The shapes contain it exactly twice, and nothing else."""
    out = ns.growing(0.8, 5, 1)
    assert out["shapes"] == [] and out["unmatched"] == 0
    assert out["coordinates"][0] ** 2 == pytest.approx(-11.7186 - 0.3211j, abs=1e-3)
