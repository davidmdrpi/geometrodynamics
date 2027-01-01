"""Checks independent of the event archive, including the local matter action."""
import numpy as np
import pytest
import sympy as sp
from scipy.integrate import solve_ivp

from experiments.palatini import run, score
from geometrodynamics.bulk import palatini_core as pc


@pytest.fixture(scope="module")
def inputs():
    return run.opening.setup()[0], list(run.cases())


def test_deformation_power_and_einstein_limit():
    stress = np.array([.86, -.55, -.8])
    for eps in (-.7, -1e-15, 0., 1e-15, .86):
        d, omega, ricci = pc.deformation(stress, eps)
        c = np.sqrt(np.prod(omega**pc.MULT))
        np.testing.assert_allclose(c/omega, d, atol=1e-14)
        np.testing.assert_allclose(1/omega, 1-eps*ricci, atol=1e-14)
        if abs(eps) < 1e-10:
            np.testing.assert_allclose(ricci, pc.MULT@stress/4-stress, atol=1e-14)
    with pytest.raises(ValueError):
        pc.deformation(stress, -2)


def test_projection_and_physical_derivatives(inputs):
    p, cases = inputs
    for entry, eps in cases:
        model, y = pc.Palatini.project(p, entry, eps)
        assert y[7] > 0
        initial = model.diagnostics(y)
        assert initial["error"] < 1e-12
        v = [float(x[0]) for x in entry["velocities"]]
        np.testing.assert_allclose(model.physical(y), v[1:3], atol=1e-13)
        if eps == 0:
            np.testing.assert_allclose(model.rhs(0., y)[:10], model.matter.rhs(0., y[:10]))
        # Exercise all terms away from the initial values.
        y[9] = .24
        y[8] += .12
        y[1] -= .2
        terms, deriv, _ = model.terms(y)
        rho, pa, pb = model.matter.stress(y[:10])
        np.testing.assert_allclose(pc.STRESS@terms, [rho, -pa, -pb])
        dy = model.flow(y)
        h, j = dy[:2]
        slope = deriv@[h, j, 1.]
        numeric = model.terms(y+1e-18j*dy)[0].imag/1e-18
        np.testing.assert_allclose(numeric, slope, atol=1e-15)
        assert pc.STRESS[0]@slope == pytest.approx(-2*h*(rho+pa)-3*j*(rho+pb))
        omega = model.map(y)[2]
        log_shift = model.map(y+1e-18j*dy)[2].imag[1:]/(2e-18*omega[1:])
        np.testing.assert_allclose(dy[:2]+log_shift, np.sqrt(omega[0])*y[2:4])
        if eps == 0:
            # Off constraint, the Ricci and pressure evolutions differ by C/4.
            residual = model.constraint(y, omega, model.map(y)[3])[0]
            expected = model.matter.rhs(0., y[:10])
            expected[2:4] += residual/(4*(2*h+3*j))
            np.testing.assert_allclose(model.rhs(0., y)[:10], expected)


@pytest.mark.parametrize("u", [-.4494, -.3, 0., .35, .999])
def test_stiff_limit(u):
    d, _, _ = pc.deformation(np.array([1., -1., -1.]), u)
    k, b = np.array([0., np.sqrt(2.), 0., 0.]), np.zeros(4)
    m = pc.hessian(d, u, k, b, np.zeros(3))
    a, g, mix = pc.matter_blocks(m, u, k, b)
    target = (1+1.5*u*u)/(1+2*u-u*u/2)
    np.testing.assert_allclose(a, np.diag([1., target, 1., 1.]))
    assert g[1, 1] == pytest.approx((1-u)/(1+u))
    assert pc.speeds(a, g, mix)[4]**2 == pytest.approx(g[1, 1]/target)


def test_local_action_by_second_variation():
    # Independent ADM ansatz. Variables are four logarithms and the shift,
    # then field time and space derivatives in orthonormal entry units.
    k, b = np.array([.5, .2, -.17, 0.]), np.array([0., 0., 0., .4])
    vacuum, sigma, wall = .14, .22, .08
    eps = -.15
    kinetic, magnetic, dual = k[:2]@k[:2]/2, b@b/2, k[2]**2/2
    rho = kinetic+magnetic+dual+vacuum+sigma+wall
    pa = kinetic+magnetic+dual-vacuum-sigma-wall
    pb = kinetic-magnetic-dual-vacuum-sigma/3+wall
    d = 1+eps*np.array([rho, -pa, -pb])

    def action(z):
        n, x, y, r = np.exp(z[:4])
        shift = z[4]
        v, w = k+z[5:9], b+z[9:]
        terms = ((v-shift*w)**2/n**2-w*w/x**2)/2
        matter = (terms[0]+terms[1]+terms[2]/r**6+terms[3]/y**2
                  -vacuum-sigma/r**2-wall/r**6)
        trace = d[0]*(n*n-shift**2*x*x)+d[1]*(x*x+y*y)+3*d[2]*r*r
        return n*x*y*r**3*(matter-1/eps)+trace/(2*eps)

    def grad(z):
        return np.array([action(z+1e-18j*e).imag/1e-18 for e in np.eye(13)])

    np.testing.assert_allclose(grad(np.zeros(13))[:5], 0., atol=1e-13)
    dz = 1e-5*np.eye(13)
    h = np.stack([(grad(z)-grad(-z))/2e-5 for z in dz])
    m = pc.hessian(d, eps, k, b, np.array([vacuum, sigma, wall]))
    np.testing.assert_allclose(m, eps*h[:5, :5], atol=2e-8)
    target = h[5:, 5:]-h[5:, :5]@np.linalg.solve(h[:5, :5], h[:5, 5:])
    a, g, j = pc.matter_blocks(m, eps, k, b)
    np.testing.assert_allclose(np.block([[a, j], [j.T, -g]]), target, atol=1e-8)


def test_focusing_square():
    p, z = sp.symbols("p z")
    lower = (2*(1-5*z)+2*p**2+(1-2*p)**2/3-z)/3-p
    square = sp.Rational(10, 9)*(p-sp.Rational(13, 20))**2
    assert sp.expand(lower-square-sp.Rational(37, 120)+11*z/3) == 0
    with pytest.raises(ValueError):
        score.horizon(3, 1, 1, 1)


def test_sphere_turn_in_independent_clock(inputs):
    p, cases = inputs
    entry, eps = cases[1]
    m, y = pc.Palatini.project(p, entry, eps)
    ref = score.read()[1]["fine"]["turns"][0]

    def turn(t, z):
        return m.physical(z)[1]

    turn.terminal = True
    solution = solve_ivp(lambda t, z: m.flow(z), (0., 2.), y, events=turn, method="RK45",
                         rtol=2e-10, atol=1e-32)
    assert solution.status == 1
    state = solution.y[:, -1]
    result = m.diagnostics(state)
    for key in ("plane", "radius", "elapsed", "curvature", "auxiliary", "light", "graviton"):
        assert result[key]/ref[key] == pytest.approx(1., rel=2e-7)
    # Check physical curvature without the complex-step derivative.
    delta = 1e-6
    plus = state+delta*m.flow(state)
    minus = state-delta*m.flow(state)
    h, j = m.physical(state)
    u, v = (m.physical(plus)-m.physical(minus))/(2*delta)+[h*h, j*j]
    curvature = (m.matter.length/m.matter.radius)**2*np.exp(-2*state[1])
    assert pc.kretschmann(h, j, u, v, curvature) == pytest.approx(result["curvature"], rel=1e-6)


def test_archive_and_bounds():
    data = score.read()
    result = score.score(data)
    assert all(result[f"P{i}"] for i in range(1, 5))
    assert max(x["total"] for x in result["bounds"]) < 8e-20
    assert sum(len(r["fine"]["turns"]) for r in data) == 7
    for row in data:
        if row["eps"] < 0:
            assert row["fine"]["max_gravity"] > 1.6
        elif row["eps"] > 0:
            assert row["fine"]["max_gravity"] < 1.
    data[1]["fine"]["primary_min_gravity"] = .6
    assert not score.score(data)["P3"]


@pytest.mark.parametrize("field", ["d", "radius", "rates", "gradient", "gravity", "hessian"])
def test_reject_damage(field):
    data = score.read()
    event = data[1]["fine"]["stops"][0]
    if isinstance(event[field], list):
        event[field][0] = -1.
    else:
        event[field] = -1.
    with pytest.raises(ValueError):
        score.score(data)
