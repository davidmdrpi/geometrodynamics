"""Order-one matter, a closed-space bounce, matter speeds at the fold and altered archives."""
import numpy as np
import pytest
from scipy.linalg import sqrtm
from scipy.optimize import brentq

from experiments.auxiliary_focusing import fold, run, score
from geometrodynamics.bulk import palatini_core as pc
from geometrodynamics.bulk.auxiliary_focusing import Sheet
from geometrodynamics.bulk.lovelock_core import Core


def generic():
    """All matter terms and the sphere curvature of order one, on the constraint."""
    model = pc.Palatini(Core(1.3, .9, .8, .7, .35, .06, .6, .25, 0.), .03, .7)
    y = np.array([.1, -.15, -1.6, -1.2, .8, .35, .5, .3, .7, .45, 0., 0., 0.])

    def residual(rate):
        y[7] = rate
        _, _, omega, ricci, _, _ = model.map(y)
        return model.constraint(y, omega, ricci)[0]

    grid = np.linspace(0, np.sqrt(1.2/.03/pc.K), 81)
    values = [residual(q) for q in grid]
    i = np.flatnonzero(np.diff(np.sign(values)))[0]
    y[7] = brentq(residual, grid[i], grid[i+1], xtol=1e-15)
    return model, y


def extend(model, y):
    return np.r_[y[:10], np.log(model.algebra(y)[0][2]), np.zeros(8)]


def test_scaled_equations_with_order_one_matter():
    m, y = generic()
    f, z = fold.Fold(m), extend(m, y)
    out, dz, flow = m.diagnostics(y), f.evaluate(z), m.flow(y)
    np.testing.assert_allclose(np.r_[dz[:10], dz[11:14]]/dz[11], flow, rtol=1e-11)
    # The evolved pressure margin follows the margin recomputed from the fields.
    margin = m.eps*(pc.STRESS@m.terms(y+1e-20j*flow)[0])[2].imag/1e-20/out["d"][2]
    assert dz[10]/dz[11] == pytest.approx(margin)
    assert dz[14] == pytest.approx(out["d"][2]*out["det_rate"])
    assert f.curvature(z) == pytest.approx(out["curvature"], rel=1e-9)
    rec = f.evaluate(z, True)
    assert rec["pressure_error"] < 1e-13 and rec["hamiltonian"] < 1e-12
    assert rec["inward"] == pytest.approx(-out["rates"][3]/out["q_plane"])
    assert rec["ratio"] == pytest.approx(out["d"][1]/out["d"][2])
    lapse = np.sqrt(m.map(y)[2][0])
    d = np.array(out["d"])
    power = (d[2]**.5/d[0]**(1/3), (d[2]**3/d[0]**5)**(1/12))
    assert dz[16]/dz[11] == pytest.approx(power[0])
    assert dz[15] == pytest.approx(dz[16]) and dz[17] == pytest.approx(dz[18])
    assert dz[18]/dz[12] == pytest.approx(power[1])
    # Focusing with every source, and the bound that uses only the plane field.
    step = 1e-6

    def inward(t):
        return f.evaluate(z+t*dz, True)["inward"]

    a, b = y[2:4]
    rho, pa, _ = m.matter.stress(y[:10])
    omega = m.map(y)[2]
    c = np.sqrt(omega[0]*omega[1]**2*omega[2]**3)
    scale = .7*np.exp(y[0])*np.sqrt(omega[1])
    rate = (inward(step)-inward(-step))/(2*step)/(dz[11]*lapse)
    assert rate == pytest.approx((a*a+3*b*b+(rho+pa)/c)/scale, rel=1e-6)
    sheet = Sheet.from_entry(m, out)
    assert sheet.field == pytest.approx(.49*m.matter.magnetic)
    assert sheet.inward == pytest.approx(inward(0.))
    field = (sheet.field*omega[1])**2/c/scale**4
    assert field == pytest.approx((m.matter.magnetic*np.exp(-2*y[0]))**2/c)
    assert rho+pa > (m.matter.magnetic*np.exp(-2*y[0]))**2
    time = 6*sheet.field**(1/3)*inward(0.)**(5/3)/20**(5/6)
    assert rate*dz[11]*lapse >= time*dz[15]
    wrong = z.copy()
    wrong[10] += .1
    assert f.evaluate(wrong, True)["pressure_error"] > 1e-3
    wrong = z.copy()
    wrong[2] *= 1.1
    assert f.evaluate(wrong, True)["hamiltonian"] > 1e-3


def test_domain():
    m, y = generic()
    z = extend(m, y)
    with pytest.raises(ValueError, match="positive"):
        fold.Fold(pc.Palatini(m.matter, -.006, .7)).evaluate(z)
    back = z.copy()
    back[2:4] *= -1
    with pytest.raises(ValueError, match="clock"):
        fold.Fold(m).evaluate(back)
    far = z.copy()
    far[10] = np.log(3.)
    with pytest.raises(ValueError, match="branch"):
        fold.Fold(m).evaluate(far)


def test_sign_identity_for_cubic_actions():
    rng = np.random.default_rng(3)
    g, eye, count, negative = np.diag([-1., 1, 1, 1, 1, 1]), np.eye(6), 0, 0
    while count < 200:
        a, c, v, w = rng.normal(size=(6, 6)), .15*rng.normal(size=4), *rng.normal(size=(2, 5))
        k = np.r_[1., v/np.linalg.norm(v)]
        p = .25*g@(a+a.T)/2 if count % 2 else .2*rng.normal()*eye+.3*np.outer(k, g@k)
        t = [np.trace(np.linalg.matrix_power(p, i)) for i in (1, 2, 3)]
        f = t[0]+c[0]*t[0]**2+c[1]*t[1]+c[2]*t[2]+c[3]*t[0]*t[1]
        s = (1+2*c[0]*t[0]+c[3]*t[1])*eye+2*(c[1]+c[3]*t[0])*p+3*c[2]*p@p
        values = np.linalg.eigvals(s)
        if max(abs(values.imag)) > 1e-9 or min(values.real) < .05:
            continue
        omega = np.linalg.inv(s)*np.linalg.det(s)**.25
        n = np.r_[1., w/np.linalg.norm(w)]
        ray = np.linalg.solve(np.real_if_close(sqrtm(omega), 1e6), n)
        stress = n@g@(p@s-f*eye/2)@n
        assert np.sqrt(np.linalg.det(omega))*ray@g@p@ray == pytest.approx(stress, abs=1e-10)
        negative += stress < 0
        count += 1
    assert 20 < negative < 180


def test_closed_space_can_bounce_with_the_same_sign():
    """R times S5, e=1, formal fluid p=-rho/2. Null energy holds and Einstein gravity collapses."""
    def state(a):
        x = (a/5)**-2.5
        d0, d = 1+x, 1+x/2
        c = (d0*d**5)**.25
        r0, r = (c-d0)/c, (c-d)/c
        return d0, d, (5*r-r0)/20-d/(c*a*a), r0, r

    def einstein(a):
        return (a/5)**-2.5/10-1/a**2

    sizes = np.geomspace(5, .01, 2000)
    assert min(einstein(a) for a in sizes) > 0
    turn = brentq(lambda a: state(a)[2], .5, 5)
    assert turn == pytest.approx(.8319, abs=2e-4)
    assert all(state(a)[2] > 0 for a in np.geomspace(5, 1.001*turn, 200))
    d0, d, _, r0, r = state(turn)
    assert 0 < d < d0 and r > r0 > 0  # sublight gravity, null convergence, timelike defocusing
    # With p_i>=0 the timelike convergence of the auxiliary metric stays positive as well.
    rng = np.random.default_rng(1)
    for _ in range(500):
        rho = 10**rng.uniform(-3, 2)
        p = rng.uniform(0, 1, 2)*min(rho, .999)
        _, _, ricci = pc.deformation(np.array([rho, *-p]), 1.)
        assert ricci[0] < 0 and min(ricci[1:]) > ricci[0]


@pytest.fixture(scope="module")
def inputs():
    return run.opening.setup()[0], list(run.cases())


@pytest.fixture(scope="module")
def solved(inputs):
    """The first 128 case with its dense solution."""
    p, cases = inputs
    i = next(i for i, (d, e) in enumerate(cases) if d["grid"] == 128 and e > 0)
    m, y = pc.Palatini.project(p, *cases[i])
    keep, solver, steps = {}, fold.solve_ivp, []

    def wrapped(*args, **kwargs):
        steps.append(kwargs["max_step"])
        keep["sol"] = solver(*args, **kwargs)
        return keep["sol"]

    with pytest.MonkeyPatch.context() as patch:
        patch.setattr(fold, "solve_ivp", wrapped)
        out = fold.Fold(m).solve(y, False)
        fold.Fold(m).solve(y, True)
    assert steps[1] < steps[0]
    keep["sol"] = solver(lambda t, z: fold.Fold(m).evaluate(z), (0, keep["sol"].t[-1]),
                         extend(m, y), method="DOP853", dense_output=True, max_step=.06,
                         rtol=2e-9, atol=1e-33)
    return i, m, out, keep["sol"]


def test_rerun(solved):
    i, _, out, _ = solved
    ref = next(r for r in score.archive() if r["index"] == i)["base"]
    for event in ("end", "primary"):
        for key in ("d", "ratio", "radius", "plane", "elapsed", "light", "gravity", "clock", "inward"):
            assert out[event][key] == pytest.approx(ref[event][key], rel=1e-6, abs=0.)
        assert out[event]["integrals"] == pytest.approx(ref[event]["integrals"], rel=1e-6, abs=0.)
    assert out["fractions"] == pytest.approx(ref["fractions"], rel=1e-6, abs=0.)
    assert out["max_error"] >= out["end"]["hamiltonian"]
    assert out["max_drift"] >= out["end"]["pressure_error"] and out["min_growth"] >= 0
    assert out["min_growth"] < 1


def test_matter_speed_passes_light_before_the_fold(solved):
    _, m, _, sol = solved
    f = fold.Fold(m)

    def coefficients(gap):
        z = sol.sol(sol.t[-1]-gap)
        ev, t = f.evaluate(z, True), m.terms(z)[0]
        _, _, k, b = m.algebra(z)
        pair = 2*m.eps*(t[1]+2*t[2]+t[3]+t[5])
        d = np.array([2-ev["d"]+pair, ev["d"]*ev["ratio"], ev["d"]])
        kin, grad, _ = pc.matter_blocks(pc.hessian(d, m.eps, k, b, [t[1], 3*t[2], t[4]]),
                                        m.eps, k, b)
        return ev["det"], np.linalg.eigvalsh(kin)[0], np.linalg.eigvalsh(grad)[0]

    det, kin, grad = np.array([coefficients(g) for g in (1e-2, 1e-4, 1e-5, 1e-6)]).T
    assert min(kin) > 0 and np.ptp(grad)/grad[0] < .02
    assert grad[2] < kin[2] and grad[3] > kin[3]
    np.testing.assert_allclose((kin/(1-kin)/det)[1:], 3317, rtol=.005)


def test_measure(monkeypatch, inputs):
    labels = []

    class Fake:
        def __init__(self, model):
            assert model.eps > 0

        def solve(self, y, fine):
            labels.append(fine)
            end = dict.fromkeys(("ratio", "radius", "elapsed", "forcing"), 1.)
            return dict(end=end, max_error=0., max_drift=0., turns=[])

    monkeypatch.setattr(run, "Fold", Fake)
    rows = run.measure()
    assert labels == [False, True]*5
    for a, b in zip(rows, score.archive(), strict=True):
        for key in ("index", "grid", "eps", "time", "distance", "threshold"):
            assert a[key] == pytest.approx(b[key], rel=1e-9, abs=0.)


def edit(*path, value, row=1):
    def change(rows):
        item = rows[row]
        for key in path[:-1]:
            item = item[key]
        item[path[-1]] = value(item[path[-1]]) if callable(value) else value
    return change


def times(factor):
    return lambda x: x*factor


@pytest.mark.parametrize("change", [
    edit("grid", value=97), edit("time", value=times(1.01)), edit("distance", value=times(1.01)),
    edit("threshold", value=times(1.01)), edit("fine", "max_error", value=1e-4),
    edit("fine", "max_drift", value=1e-5), edit("fine", "min_growth", value=-1.),
    edit("fine", "turns", 0, "light", value=-1.), edit("fine", "end", "limit_det", value=1.),
    edit("fine", "end", "hamiltonian", value=1e-4), edit("fine", "end", "det", value=1e-3),
    edit("fine", "turns", 0, "forcing", value=1e-3), edit("fine", "turns", 1, "clock", value=99.),
    edit("fine", "fractions", 0, value=times(1.01)), edit("fine", "law", "slope", value=1.),
    edit("fine", "law", "beta", value=-1.), edit("fine", "law", "checks", 1, "gap", value=.002),
    edit("fine", "law", "checks", 1, "remaining", value=-1.),
    edit("fine", "law", "checks", 1, "scaled", value=times(1.1)),
    edit("fine", "end", "radius", value=times(1.01)),
])
def test_altered_archive(change):
    rows = score.archive()
    change(rows)
    with pytest.raises(ValueError):
        score.score(rows)


def test_altered_pairs():
    def both(*path, value):
        def change(rows):
            for name in ("base", "fine"):
                edit(name, *path, value=value)(rows)
        return change

    def segments(i, j):
        def change(rows):
            r = rows[1]["fine"]
            for k in (i, j):
                r["fractions"][k] *= 1.1 if k == i else 1.
                r["end"]["integrals"][k] *= 1.1 if k == i else 1.
        return change

    for change in (both("primary", "radius", value=times(1.01)), segments(0, 1), segments(2, 3)):
        rows = score.archive()
        change(rows)
        with pytest.raises(ValueError):
            score.score(rows)
