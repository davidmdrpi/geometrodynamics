"""Independent contractions, algebraic identities and direct tests of the new clock."""
import numpy as np
import pytest
import sympy as sp
from scipy.linalg import sqrtm

from geometrodynamics.bulk import auxiliary_focusing as aux
from geometrodynamics.bulk.palatini_core import Palatini
from experiments.auxiliary_focusing import run, score


@pytest.mark.parametrize("null_flow", [False, True])
@pytest.mark.parametrize("quadratic", [-.05, .05])
def test_quadratic_ricci_action_in_moving_frame(null_flow, quadratic):
    # Manufacture a Ricci endomorphism, evaluate the action and infer T.
    # For null flow the radial block has a Jordan chain, not a rest frame.
    g = np.diag([-1., 1., 1., 1., 1., 1.])
    eye = np.eye(6)
    if null_flow:
        k = np.array([1., 1., 0, 0, 0, 0])
        p = .3*eye+.4*np.outer(k, g@k)
    else:
        boost = eye.copy()
        boost[:2, :2] = [[1.25, .75], [.75, 1.25]]
        p = boost@np.diag([-.6, .5, .3, .7, .1, .2])@np.linalg.inv(boost)
    f = np.trace(p)+.03*np.trace(p)**2+quadratic*np.trace(p@p)
    sigma = (1+.06*np.trace(p))*eye+2*quadratic*p
    stress = g@(p@sigma-.5*f*eye)
    omega = np.linalg.inv(sigma)*np.linalg.det(sigma)**.25
    q = g@omega
    root = np.real_if_close(sqrtm(omega))
    c = np.sqrt(-np.linalg.det(q))
    np.testing.assert_allclose(c*np.linalg.inv(q), sigma@g, atol=1e-12)
    for sign in (-1, 1):
        for v in np.eye(5):
            n = np.r_[1., sign*v]
            ray = np.linalg.solve(root, n)
            assert abs(ray@q@ray) < 1e-12
            assert n@stress@n > -1e-12
            assert ray@g@p@ray == pytest.approx(n@stress@n/c, abs=1e-12)


def test_flux_limits():
    for s in ([1., 1., 1.], [4., .001, 5.], [.2, 70., 1e-4]):
        t, a, r = s
        tq, tg, xq, xg = aux.weights(s)
        np.testing.assert_allclose([tg, xg], [r**.5/t**(1/3), (r**3/t**5)**(1/12)])
        assert xq == pytest.approx(tq*tq)
    with pytest.raises(ValueError):
        aux.weights([1., 0., 1.])
    with pytest.raises(ValueError):
        aux.Sheet(1., 0., 1.)
    sheet = aux.Sheet(1., 2., 3.)
    with pytest.raises(ValueError):
        sheet.budgets(2.)
    assert np.all(sheet.budgets(7.) < sheet.budgets())


def test_sharp_algebraic_minima():
    # Minimize the proper time and coordinate versions before integrating.
    m, j, a = sp.symbols("m j a", positive=True)
    rhs = a*j*j/4+m*m/a**5
    for f, power, coefficient, expected in (
            (rhs, 6, 20, 6*m**sp.Rational(1, 3)*j**sp.Rational(5, 3)/20**sp.Rational(5, 6)),
            (a*rhs, 6, 8, 3*m**sp.Rational(2, 3)*j**sp.Rational(4, 3)/4)):
        arg = (coefficient*m*m/j**2)**sp.Rational(1, power)
        assert sp.simplify(f.diff(a).subs(a, arg)) == 0
        assert sp.simplify(f.subs(a, arg)-expected) == 0
        assert f.diff(a, 2).is_positive


def test_stiff_flux_determinant():
    d, t = sp.symbols("d t", positive=True)
    z = d*(t-1)/2
    k = 1-d-z
    # Variation at fixed fields. The stiff density scales as the inverse
    # square of five-volume, the flux density as R^-6.
    u, v = sp.symbols("u v")
    stiff, wall = k*sp.exp(-4*u-6*v), z*sp.exp(-6*v)
    logs = sp.Matrix([sp.log(x) for x in (1+stiff+wall, 1-stiff+wall, 1-stiff-wall)])
    omega = sp.ones(2, 1)*(logs[0]+2*logs[1]+3*logs[2])/4-logs[1:, :]
    matrix = sp.eye(2)+omega.jacobian([u, v]).subs({u: 0, v: 0})/2
    assert sp.factor(d*matrix.det()-aux.stiff_wall_determinant(d, t)) == 0
    assert sp.solve(sp.limit(d*matrix.det(), d, 0), t) == [sp.Rational(8, 3)]


@pytest.fixture(scope="module")
def inputs():
    return run.opening.setup()[0], list(run.cases())


def test_scaled_clock_and_focusing(inputs):
    p, cases = inputs
    for entry, eps in cases:
        if eps <= 0:
            continue
        m, y = Palatini.project(p, entry, eps)
        f = run.Fold(m)
        d, _, _, _ = m.algebra(y)
        z = np.r_[y[:10], np.log(d[2]), np.zeros(8)]
        dy = f.evaluate(z)
        out = m.diagnostics(y)
        assert dy[14] == pytest.approx(d[2]*out["det_rate"])
        np.testing.assert_allclose(np.r_[dy[:10], dy[11:14]]/dy[11], m.flow(y), atol=1e-13)
        assert f.curvature(z) == pytest.approx(out["curvature"], rel=1e-8)
        # Differentiate -theta/a_q in q time directly and compare with stress.
        a, b = y[2:4]
        omega = m.map(y)[2]
        rho, pa, _ = m.matter.stress(y[:10])
        c = np.sqrt(omega[0]*omega[1]**2*omega[2]**3)
        derivative = -(m.flow(y)[2:4]@[1, 3])/np.sqrt(omega[0])+a*(a+3*b)
        assert derivative == pytest.approx(a*a+3*b*b+(rho+pa)/c)


def test_reintegrate_second_turn(inputs):
    p, cases = inputs
    m, y = Palatini.project(p, *cases[1])
    result = run.Fold(m).solve(y, False)
    assert len(result["turns"]) == 2
    assert result["turns"][1]["radius"] == pytest.approx(.56903635, abs=1e-6)
    assert result["end"]["ratio"] == pytest.approx(8/3, abs=2e-8)
    assert result["law"]["coefficient"] == pytest.approx(30.393624, rel=1e-5)


def test_replay():
    rows = score.archive()
    assert score.score(rows)["largest_budget_fraction"] < 1e-6
    assert max(r["threshold"] for r in rows) < 1.001e-5
    assert [len(r["fine"]["turns"]) for r in rows if r["eps"]] == [2, 2, 0, 0, 0]


@pytest.mark.parametrize("field", ["ratio", "gravity", "integrals", "forcing", "pressure_error"])
def test_archive_mutations(field):
    rows = score.archive()
    rows[1]["fine"]["end"][field] = [1.]*4 if field == "integrals" else 1.
    with pytest.raises(ValueError):
        score.score(rows)
