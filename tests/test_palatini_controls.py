"""Cover what the two entries cannot see, and follow the reopened sphere to its second turn."""
import numpy as np
import pytest
import sympy as sp
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

from experiments.palatini import run, score
from geometrodynamics.bulk import palatini_core as pc
from geometrodynamics.bulk.lovelock_core import Core


def generic(eps):
    """All matter terms and the sphere curvature of order one, on the constraint."""
    matter = Core(1.3, .9, .8, .7, .35, .06, .6, .25, 0.)
    model = pc.Palatini(matter, eps, .7)
    y = np.array([.1, -.15, -1.6, -1.2, .8, .35, .5, .3, .7, .45, 0., 0., 0.])

    def residual(pt):
        y[7] = pt
        _, _, omega, ricci, _, _ = model.map(y)
        return model.constraint(y, omega, ricci)[0]

    grid = np.linspace(0, np.sqrt(1.2/abs(eps)/pc.K), 81)
    values = [residual(q) for q in grid]
    i = np.flatnonzero(np.diff(np.sign(values)))[0]
    y[7] = brentq(residual, grid[i], grid[i+1], xtol=1e-15)
    return model, y


def lagrangian():
    """The two-metric action, reduced with both lapses. Nothing is taken from the module."""
    t = sp.Symbol("t")
    names = "nq aq rq n a r chi phi pi".split()
    f = [sp.Function(k)(t) for k in names]
    nq, aq, rq, n, a, r, chi, phi, pi = f
    con = sp.symbols("F K Mu L2 vac Mg q2 mm hh R0 ep")
    F, K, Mu, L2, vac, Mg, q2, mm, hh, R0, ep = con
    dot = [x.diff(t) for x in f]
    ricci = -((dot[1]/aq)**2+6*dot[1]*dot[2]/aq/rq+3*(dot[2]/rq)**2)/nq**2+3*L2/(R0*rq)**2
    total = nq*aq**2*rq**3*(ricci+((n/nq)**2+2*(a/aq)**2+3*(r/rq)**2-4)/(2*ep))
    R = R0*r
    total += n*a**2*r**3*(-1/ep+(F*dot[6]**2+K*dot[7]**2+K*dot[8]**2/(mm**2*R**6))/(2*n**2)
                          -L2*(vac+K*Mu*phi**2/2)-3*F*L2*sp.sin(chi)**2/(2*R**2)-Mg**2/(2*a**4)
                          -L2*(4*q2+K*(pi-hh*phi)**2)/(2*R**6))
    slots = [sp.symbols([k+str(i) for k in names]) for i in range(3)]
    change = ([(x.diff(t, 2), s) for x, s in zip(f, slots[2])]
              +[(x, s) for x, s in zip(dot, slots[1])]+[(x, s) for x, s in zip(f, slots[0])])
    res = [(total.diff(x)-total.diff(v).diff(t)).doit().subs(change) for x, v in zip(f, dot)]
    return sp.lambdify([*slots, con], res, "numpy")


def test_field_equations_from_the_action():
    equations = lagrangian()
    for eps in (.03, -.03):
        m, y = generic(eps)
        c = m.matter

        def fields(z):
            omega = m.map(z)[2]
            plane, radius = np.exp(z[:2])
            return np.array([np.sqrt(omega[0]), plane*np.sqrt(omega[1]), radius*np.sqrt(omega[2]),
                             1+0*plane, plane, radius, z[4], z[6], z[8]])

        def rate(z):
            return fields(z+1e-20j*m.flow(z)).imag/1e-20

        h = 2e-5
        second = (rate(y+h*m.flow(y))-rate(y-h*m.flow(y)))/(2*h)
        out = equations(fields(y), rate(y), second,
                        [c.F, pc.K, pc.MU, c.length**2, c.vacuum, c.magnetic, c.q2, c.m, c.h,
                         c.radius, eps])
        np.testing.assert_allclose(np.array(out, float), 0, atol=3e-5)


@pytest.mark.parametrize("eps", [.03, -.006])
def test_diagnostics(eps):
    m, y = generic(eps)
    d, hess, k, b = m.algebra(y)
    terms = m.terms(y)[0]
    assert (k@k+b@b)/2 == pytest.approx(terms[0]+terms[5]+terms[3])
    np.testing.assert_allclose(hess, pc.hessian(d, eps, k, b, [terms[1], 3*terms[2], terms[4]]))
    blocks = pc.matter_blocks(hess, eps, k, b)
    kin, grad, mix = blocks
    assert abs(mix).max() > 1e-4
    for c in pc.speeds(*blocks):
        assert np.linalg.det(c*c*kin-c*(mix+mix.T)-grad) == pytest.approx(0, abs=1e-9)
    out, dy = m.diagnostics(y), m.flow(y)
    step = 1e-5
    omega = m.map(y)[2]

    def sizes(t):
        z = y+t*dy
        return np.exp(z[:2]), np.exp(z[:2])*np.sqrt(m.map(z)[2][1:])

    h, j = m.physical(y)
    assert out["rates"] == pytest.approx([h, j, h+3*j, y[2]+3*y[3]])
    volume = [np.log(sizes(t)[1])@[2, 3] for t in (-step, step)]
    assert out["contraction"] == pytest.approx(-(volume[1]-volume[0])/(2*step)/np.sqrt(omega[0]),
                                               rel=1e-7)
    assert out["q_plane"] == pytest.approx(.7*sizes(0)[1][0])
    curvature = (1.3/.9)**2*np.exp(-2*y[1])
    u, v = (m.physical(y+step*dy)-m.physical(y-step*dy))/(2*step)+[h*h, j*j]
    assert out["null"] == pytest.approx(h*h-u+3*(h*j-v), rel=1e-5)
    rates = y[2:4]
    uq, vq = dy[2:4]/np.sqrt(omega[0])+rates**2
    a, z = rates
    kq = 4*(a**4+6*a*a*z*z+3*(z*z+curvature/omega[2])**2+2*uq*uq+3*vq*vq)
    assert out["auxiliary"] == pytest.approx(kq)
    assert out["hessian"] == pytest.approx(np.linalg.svd(hess, compute_uv=False)[-1])
    assert out["det_rate"] == pytest.approx(np.linalg.det(m.map(y)[4]))
    assert np.square(out["gravity"]) == pytest.approx(d[1:]/d[0])
    assert dy[12]/dy[11] == pytest.approx(out["gravity"][0])
    y[2:4] *= -1
    with pytest.raises(ValueError):
        m.rhs(0, y)


@pytest.fixture(scope="module")
def inputs():
    return run.opening.setup()[0], list(run.cases())


@pytest.mark.parametrize("i", [1, 2])
def test_rerun(inputs, i):
    p, cases = inputs
    model, y = pc.Palatini.project(p, *cases[i])
    out, ref = run.measure(model, y, False), score.read()[i]["base"]
    for key in ("max_area_rate", "primary_min_gravity", "max_gravity", "max_matter"):
        assert out[key] == pytest.approx(ref[key], rel=1e-3)
    for key in ("stops", "turns"):
        for a, b in zip(out[key], ref[key], strict=True):
            assert a.get("cause") == b.get("cause") and a.get("field") == b.get("field")
            assert a.get("minimum") == b.get("minimum")
            for k in ("clock", "radius", "plane", "light", "graviton", "hessian"):
                assert a[k] == pytest.approx(b[k], rel=1e-6, abs=0.)
    y[7] *= 1.001
    with pytest.raises(ValueError, match="Hamiltonian"):
        run.measure(model, y, False)


@pytest.mark.parametrize("case, first_radius, second_radius, depth", [
    (1, .466945, .56903, 2e-9), (3, .316194, .3944, 2e-10)])
def test_second_sphere_turn(inputs, case, first_radius, second_radius, depth):
    """Carry log D for both pressures, so 1-e*p is not a difference of near-equal numbers."""
    p, cases = inputs
    m, y = pc.Palatini.project(p, *cases[case])
    size = m.matter.length/m.matter.radius

    def parts(z):
        terms, rates, forces = m.terms(z)
        stress = pc.STRESS@terms
        logs = np.array([np.log1p(m.eps*stress[0]), z[10], z[11]])
        d, log_c = np.exp(logs), pc.MULT@logs/4
        omega = np.exp(log_c)/d
        ricci = (np.expm1(log_c)/m.eps-stress)*np.exp(-log_c)
        logd = m.eps*(pc.STRESS@rates)/d[:, None]
        shift = (pc.MULT@logd/4-logd[1:])/2
        lapse = np.sqrt(omega[0])
        h, j = np.linalg.solve(np.eye(2)+shift[:, :2], lapse*z[2:4]-shift[:, 2])
        return h, j, lapse, omega, ricci, logd, forces

    def rhs(t, z):
        h, j, n, omega, ricci, logd, f = parts(z)
        a, b = z[2:4]
        th, drag = 2*a+3*b, 2*h+3*j
        bend = 2*size**2*np.exp(-2*z[1])/omega[2]
        rate = np.r_[h, j, n*(ricci[1]-th*a), n*(ricci[2]-th*b-bend), z[5], f[0]-drag*z[5],
                     z[7], f[1]-drag*z[7], f[2], f[3]-2*h*z[9], logd[1:]@[h, j, 1.]]
        return rate/(-th*n)

    def turn(t, z):
        return parts(z)[1]

    def deep(t, z):
        return z[11]-np.log(depth)

    deep.terminal = True
    start = np.r_[y[:10], np.log(m.algebra(y)[0][1:])]
    sol = solve_ivp(rhs, (0., 60.), start, method="DOP853", events=(turn, deep), rtol=1e-9,
                    atol=1e-30, max_step=.05)
    first, second = sol.y_events[0]
    assert np.exp(first[1]) == pytest.approx(first_radius, abs=1e-6)
    assert np.exp(second[1]) == pytest.approx(second_radius, abs=1e-4)
    last = sol.y[:, -1]
    h, j = parts(last)[:2]
    assert j < 0 < h and last[1] < second[1]


def edit(i, key, where=None, level=("fine",), **values):
    def change(data):
        for name in level:
            item = data[i][name]
            if key:
                item = item[key] if where is None else item[key][where]
            for k, v in values.items():
                item[k] = v(item[k]) if callable(v) else v
    return change


BOTH = ("base", "fine")


@pytest.mark.parametrize("change", [
    edit(1, "stops", 0, hessian=-1.), edit(1, "stops", 0, q_plane=-1.),
    edit(1, "stops", 0, contraction=-1.), edit(1, "stops", 0, error=1e-5),
    edit(1, "stops", 0, waves=lambda w: [.1]*8),
    edit(1, "stops", 0, curvature=1e-9), edit(1, "stops", 0, auxiliary=1e-9),
    edit(1, "stops", 0, graviton=1.), edit(1, None, stops=lambda s: s[:2]),
    edit(1, None, level=BOTH, stops=lambda s: s[:2]),
    edit(1, None, min_kinetic=-1.), edit(1, "initial", elapsed=1e-9),
    edit(1, None, max_gravity=.5), edit(1, None, max_area_rate=-1e9),
    edit(1, "stops", 1, elapsed=.1), edit(0, "stops", 0, gravity=[1., .9999999]),
    edit(0, "stops", 0, auxiliary=lambda a: 1.01*a),
    edit(1, "stops", 0, level=BOTH, d=lambda d: [d[0], d[1], .02]),
    edit(1, "stops", 0, level=BOTH, cause="density"),
    edit(1, "turns", 0, rates=lambda r: [r[0], r[1]+1e-3, r[2]+3e-3, r[3]]),
    edit(1, "turns", 0, clock=1e3),
    edit(1, "initial", rates=lambda r: [r[0]*1.01, r[1], r[0]*1.01+3*r[1], r[3]]),
    edit(1, "turns", 0, minimum=False), edit(1, "stops", 0, radius=lambda r: 1.001*r),
    edit(1, "stops", 2, light=1e-18, graviton=1e-18),
    lambda d: d[1].update(length=1.),
])
def test_altered_archive(change):
    data = score.read()
    change(data)
    with pytest.raises(ValueError):
        score.score(data)


def test_predictions_can_fail():
    for prediction, change in [
            ("P1", edit(1, None, max_area_rate=1.)),
            ("P2", edit(2, "stops", 0, level=BOTH, cause="sphere"))]:
        data = score.read()
        change(data)
        if prediction == "P2":
            for level in BOTH:
                s = data[2][level]["stops"][0]
                s.update(hessian=.02, d=[s["d"][0], s["d"][1], .01],
                         gravity=np.sqrt([s["d"][1]/s["d"][0], .01/s["d"][0]]).tolist())
        assert not score.score(data)[prediction]
    data = score.read()
    for i in (1, 3):
        data[i]["fine"]["max_area_rate"] = 1.
        for t in data[i]["fine"]["turns"]:
            t["rates"][3] = .5
    assert not score.score(data)["P4"]
    data = score.read()
    for i in (1, 3):
        for level in BOTH:
            data[i][level]["turns"][0]["minimum"] = False
    assert not score.score(data)["P4"]


def test_lifetime_bound_is_reached_in_the_extreme_case():
    """S'=S^2-5/e is the limit of the estimate. Integrate it."""
    eps, s = .04, 30.
    out = score.horizon(s, 1., eps, 1.)
    sol = solve_ivp(lambda t, x: [x[0]*x[0]-5/eps], (0, .9999*out["lifetime"]), [s], rtol=1e-11,
                    atol=1e-9)
    assert sol.success and sol.y[0, -1] > 1e3*s
