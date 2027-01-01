"""Compare the reduction with a direct six-index-frame curvature calculation."""
import itertools

import numpy as np
import pytest
from scipy.linalg import eigvals

from geometrodynamics.bulk import lovelock_core as core

SIGNS = np.array([-1, 1, 1, 1, 1, 1])
ETA = np.diag(SIGNS)


def riemann(x, y, z, u, v, tx=0., ty=0., base=0.):
    # Indices 0,1 span the Lorentzian base, 2 the circle, 3..5 the sphere.
    r = np.zeros((6,)*4)

    def put(i, j, k, l, value):
        r[i, j, k, l] = r[k, l, i, j] = r[j, i, l, k] = r[l, k, j, i] = value
        r[j, i, k, l] = r[i, j, l, k] = r[k, l, j, i] = r[l, k, i, j] = -value

    put(0, 1, 0, 1, -base)
    for i in range(2, 6):
        put(0, i, 0, i, -u if i == 2 else -v)
        put(0, i, 1, i, tx if i == 2 else ty)
        put(1, i, 1, i, x if i == 2 else y)
        for j in range(2, i):
            put(j, i, j, i, y if j == 2 else z)
    return r


def equations(r, alpha):
    """No symmetry or diagonal curvature assumed in the contractions."""
    ric = np.einsum("ac,abcd->bd", ETA, r)
    scalar = np.trace(ETA@ric)
    raised = ETA@ric@ETA
    three = r*SIGNS[:, None, None]*SIGNS[:, None]*SIGNS
    gb = scalar**2-4*np.sum(raised*ric)+np.sum(three*r*SIGNS[:, None, None, None])
    h = 2*(scalar*ric-2*ric@ETA@ric-2*np.einsum("acbd,cd->ab", r, raised)
           +np.einsum("acde,bcde->ab", r, three))-ETA*gb/2
    return ric-ETA*scalar/2+alpha*h


def symbol(r, alpha, k, i, j):
    h = np.zeros((6, 6))
    h[i, j] = h[j, i] = 1
    # Principal variation of R_abcd up to a common factor.
    z = np.einsum("a,c,bd->abcd", k, k, h)
    dr = z-z.swapaxes(0, 1)-z.swapaxes(2, 3)+z.swapaxes(0, 1).swapaxes(2, 3)
    return (equations(r+dr, alpha)-equations(r-dr, alpha))/2


@pytest.mark.parametrize("alpha", [-.018, 0., .014])
def test_all_nine_polarizations(alpha):
    x, y, z = .63, .4, .37
    u, v = core.accelerations(x, y, z, .61, .39, alpha)
    r = riemann(x, y, z, u, v, base=u)
    expected = [core.constraint(x, y, z, alpha), .61, .61, .39, .39, .39]
    np.testing.assert_allclose(equations(r, alpha), np.diag(expected), atol=2e-14)
    # Spatial block in synchronous gauge. Six nonpropagating roots.
    pairs = list(itertools.combinations_with_replacement(range(1, 6), 2))

    def matrix(axis):
        k = np.eye(6)[axis]
        return np.stack([symbol(r, alpha, k, *p)[tuple(zip(*pairs))] for p in pairs], axis=1)

    kinetic = -matrix(0)
    radial = core.principal(x, y, z, u, v, alpha)
    angular = core.angular(x, y, z, u, v, alpha)
    for axis, speeds in [(1, np.repeat(radial[4:]/radial[1:4], [3, 5, 1])),
                         (3, np.repeat(angular[4:]/angular[:4], [2, 4, 2, 1]))]:
        values = eigvals(matrix(axis), kinetic)
        values = values[abs(values) > 1e-6]
        np.testing.assert_allclose(np.sort(values), np.sort(speeds), atol=2e-10)


def test_inhomogeneous_null_identity():
    rng = np.random.default_rng(468)
    for _ in range(15):
        x, y, z, u, v, tx, ty, base, alpha = rng.normal(size=9)
        r = riemann(x, y, z, u, v, tx, ty, base)
        # Independent mixed circle-sphere sectional curvature.
        mixed = rng.normal()
        for i in range(3, 6):
            r[2, i, 2, i] = r[i, 2, i, 2] = mixed
            r[2, i, i, 2] = r[i, 2, 2, i] = -mixed
        for sign in (-1, 1):
            n = np.array([1, sign, 0, 0, 0, 0])
            f = symbol(r, alpha, ETA@n, 2, 3)[2, 3]
            g = symbol(r, alpha, ETA@n, 3, 4)[3, 4]
            da, db = x-u+2*sign*tx, y-v+2*sign*ty
            assert f == pytest.approx(-8*alpha*db)
            assert g == pytest.approx(-4*alpha*(da+db))
            assert f+g == pytest.approx(-4*alpha*(n@equations(r, 0)@n))
            t = (1+12*alpha*z)*da+3*(1+4*alpha*(2*mixed+z))*db
            assert n@equations(r, alpha)@n == pytest.approx(t)


def test_isotropic_stiff_fluid():
    for t in (-.04, 0., .02, .07):
        density = 10+60*t
        assert core.constraint(1., 1., 1., t) == pytest.approx(density)
        u, v = core.accelerations(1., 1., 1., density, density, t)
        assert u == pytest.approx(1-5*(1+6*t)/(1+12*t))
        radial = core.principal(1., 1., 1., u, v, t)
        speed = (1-16*t-96*t*t)/(1+12*t)**2
        np.testing.assert_allclose(radial[4:]/radial[1:4], speed)


def test_matter_conservation_and_constraint_propagation():
    from experiments.core_screen.gravity import cases, opening

    p, _ = opening.setup()
    for d, alpha in cases():
        m, y = core.Core.project(p, d, alpha)
        assert abs(m.geometry(y)[3]) < 1e-14 and y[7] > 0
        # Move off the special initial data to exercise the potential and dual.
        y[9] = .22
        y[8] += .4
        y[1] -= .18
        rho, plane, sphere = m.stress(y)
        volume = 2*y[2]+3*y[3]
        tangent = m.rhs(0, y)*(-volume)
        slope = np.imag(m.stress(y+1e-20j*tangent)[0])/1e-20
        assert slope == pytest.approx(-2*y[2]*(rho+plane)-3*y[3]*(rho+sphere))
        constraint = core.constraint(*m.planes(y), alpha)
        rate = core.constraint(*m.planes(y+1e-20j*tangent), alpha).imag/1e-20
        assert rate-slope == pytest.approx(-volume*(constraint-rho))
