"""Cover what the ten runs cannot see, and the rules for a turning sphere."""
from types import SimpleNamespace

import numpy as np
import pytest

from experiments.core_screen import boundary, gravity, score, sigma
from geometrodynamics.bulk import lovelock_core as core
from tests.test_lovelock_core import ETA, equations, riemann, symbol

NULL = np.array([1., 1., 0., 0., 0., 0.])


def frame(x, y, z, u, v, mixed, base=0.):
    r = riemann(x, y, z, u, v, base=base)
    for i in range(3, 6):
        r[2, i, 2, i] = r[i, 2, i, 2] = mixed
        r[2, i, i, 2] = r[i, 2, 2, i] = -mixed
    return r


def test_no_causal_turn():
    """A homogeneous sphere minimum needs a radial wave outside the metric cone."""
    rng = np.random.default_rng(1)
    n = 50000
    x = rng.uniform(0, 3, n)
    z = 10**rng.uniform(-3, 1, n)
    v = 10**rng.uniform(-4, 1.5, n)
    u = rng.normal(size=n)*10**rng.uniform(-2, 1.5, n)
    alpha = rng.choice([-1, 1], n)*10**rng.uniform(-5, 1, n)
    f = core.principal(x, 0*x, z, u, v, alpha)
    stress = f[0]*(x-u)-3*f[1]*v
    good = (f[:4].min(axis=0) > 0) & (stress >= 0)
    fast = np.maximum(f[4]/f[1], f[5]/f[2]) > 1
    for sign in (-1, 1):
        case = good & (sign*alpha > 0)
        assert case.sum() > 1000 and np.all(fast[case])


def test_no_causal_neck_at_smooth_axis():
    """Sphere smallest in space and time at a smooth axis, static necks included."""
    rng = np.random.default_rng(2)
    count = {-1: 0, 1: 0}
    while min(count.values()) < 50:
        rtt, rxx = rng.exponential(size=2)*rng.choice([[0, 1], [1, 1], [1, 0]])
        x, u, base = 3*rng.normal(size=3)
        z = 10**rng.uniform(-1, 1)
        sign = int(rng.choice([-1, 1]))
        a = sign*10**rng.uniform(-3, 0)
        r = frame(x, -rxx, z, u, rtt, -rxx, base)
        kinetic = [-symbol(r, a, np.eye(6)[0], *p)[p] for p in ((2, 3), (3, 4))]
        if min(kinetic) <= 0 or 1+12*a*z <= 0 or NULL@equations(r, a)@NULL < 0:
            continue
        assert max(symbol(r, a, ETA@NULL, *p)[p] for p in ((2, 3), (3, 4))) > 0
        count[sign] += 1


def generic(alpha=.01):
    m = core.Core(1.3, .9, .8, .7, .35, .06, .6, .25, alpha)
    y = np.array([.1, -.15, -.4, -.3, .8, .35, .5, .0, .7, .45])
    kinetic = core.constraint(*m.planes(y), alpha)-m.stress(y)[0]
    y[7] = np.sqrt(2*max(kinetic, .3)/core.K)
    return m, y


@pytest.mark.parametrize("alpha", [-.01, .02])
def test_matter_of_order_one(alpha):
    m, y = generic(alpha)
    rho, plane, sphere = m.stress(y)
    radius = m.radius*np.exp(y[1])
    l2 = m.length**2
    terms = [(m.F*y[5]**2+core.K*y[7]**2)/2, l2*(m.vacuum+core.K*core.MU*y[6]**2/2),
             3*m.F*l2*np.sin(y[4])**2/(2*radius**2), m.magnetic**2*np.exp(-4*y[0])/2,
             l2*(4*m.q2+core.K*(y[8]-m.h*y[6])**2)/(2*radius**6), core.K*y[9]**2/2]
    signs = np.array([[1]*6, [1, -1, -1, 1, -1, 1], [1, -1, -1/3, -1, 1, -1]])
    np.testing.assert_allclose([rho, plane, sphere], signs@terms)
    tangent = m.rhs(0, y)*(-2*y[2]-3*y[3])
    slope = m.stress(y+1e-20j*tangent)[0].imag/1e-20
    assert slope == pytest.approx(-2*y[2]*(rho+plane)-3*y[3]*(rho+sphere))
    factors, curve, null, residual, u, v = m.geometry(y)
    r = riemann(*m.planes(y), u, v, base=u)
    s = np.diag(ETA)
    full = np.sum(r*r*s[:, None, None, None]*s[:, None, None]*s[:, None]*s)
    assert curve == pytest.approx(full)
    assert null == pytest.approx(NULL@equations(r, 0)@NULL)
    assert residual == pytest.approx((core.constraint(*m.planes(y), alpha)-rho)/rho)
    y[2:4] *= -1
    with pytest.raises(ValueError):
        m.rhs(0, y)


def test_projection_units():
    p, _ = gravity.opening.setup()
    for d, alpha in gravity.cases():
        m, y = core.Core.project(p, d, alpha)
        pos, vel = ([float(r[0]) for r in d[k]] for k in ("positions", "velocities"))
        length = pos[0]*float(d["T"])
        assert m.length == length and m.radius == pos[2]
        assert m.magnetic == pytest.approx(2*length*pos[4]/pos[0]**2, rel=1e-12, abs=0.)
        bg = p["fields"](np.array([p["end"]]))
        assert m.vacuum == pytest.approx(bg["Lambda"]+p["mass"]**2*p["vev"]**2/8)
        # Recover the archived coordinate velocity of the displacement.
        assert y[9]*m.m*m.radius**3*pos[0]/length == pytest.approx(vel[7], rel=1e-12, abs=0.)
    with pytest.raises(ValueError):
        core.Core.project(p, d, -1.)


def test_entries_are_a_stiff_fluid():
    """Curvature, flux and potentials are negligible. Then j=0 is invariant."""
    p, _ = gravity.opening.setup()
    for d, alpha in gravity.cases():
        m, y = core.Core.project(p, d, alpha)
        rho = m.stress(y)[0]
        stiff = (m.F*y[5]**2+core.K*y[7]**2)/2
        assert 0 <= rho-stiff < 1.1e-3*rho
        assert 3*(m.length/m.radius)**2 < 1e-25*rho
    for beta in (-.05, .03, .2):
        rho = core.constraint(1., 0., 0., beta)
        assert core.accelerations(1., 0., 0., rho, rho, beta)[1] == 0


def turning():
    m = core.Core(1., 3., 0., 1., 0., .8*3.**6, 1., 0., 5e-4)
    y = np.array([0., 0., -.9, -.13, 0., 0., 0., 0., 0., 0.])
    y[7] = np.sqrt(2*(core.constraint(*m.planes(y), m.alpha)-m.stress(y)[0])/core.K)
    return m, y


def test_run_reports_a_turn():
    m, y = turning()
    out = gravity.run(m, y, False)
    assert out["stop"] == "turn" and abs(out["rate"]) < 1e-8 and out["acceleration"] > 0
    # Faster than light, with every kinetic and gradient coefficient positive.
    assert max(out["max_c2"]) > 1 and min(out["min_factors"]) > .9
    y[7] *= 1.01  # violates the Hamiltonian constraint
    with pytest.raises(ValueError):
        gravity.run(m, y, False)


def test_boundary_record():
    m, y = core.Core.project(gravity.opening.setup()[0], *list(gravity.cases())[1])
    out = boundary.locate(m, y, False)
    ref = score.read()["boundary"][0]["fine"]
    for key in ("strength", "null", "acceleration", "rate"):
        assert out[key] == pytest.approx(ref[key], rel=1e-5)
    assert out["slope"] == pytest.approx(ref["slope"], rel=1e-3)
    out, ref = gravity.run(m, y, False), score.read()["gravity"][1]["base"]
    for key in ("min_null", "last_null", "acceleration", "strength", "min_c2", "max_c2"):
        assert out[key] == pytest.approx(ref[key], rel=1e-5)


def test_sigma_background():
    p, _ = sigma.opening.setup()
    grid, m = sigma.Grid(p), sigma.Packet(p, 80)
    x = np.linspace(0., .7, 701)
    states = np.zeros((2, 2, 8, m.n))
    states[:, 0, :3] = np.array([.11, -.07, .05])[:, None]
    states[:, 1, :3] = np.array([.3, .2, -.4])[:, None]
    good = dict(err=np.zeros(6), n=m.n, period=20., turn=sigma.turn_time(m.n, 20.), states=states)
    table = sigma.background(grid, m, good, x)[:, 0]
    bg = p["fields"](grid.inverse(x))
    np.testing.assert_allclose(table[0, 1:], np.log(bg["W"]*bg["R"]**3)[1:]-np.log(x[1:])+.08,
                               atol=1e-7)
    np.testing.assert_allclose(table[1], np.log(bg["N"]/bg["R"])+.06, atol=1e-7)
    np.testing.assert_allclose(table[2], bg["chi"], atol=1e-12)
    np.testing.assert_allclose(table[3:5], np.array([[-1.], [.7]])*np.ones((2, len(x))), atol=1e-7)
    h = x[1]
    for field, offset in ((0, 1/x[1:-1]), (2, 0.)):
        slope = (table[field, 2:]-table[field, :-2])/(2*h)+offset
        np.testing.assert_allclose(table[6+field, 1:-1], slope, atol=2e-3)
    assert np.all(table[6:, 0] == 0)
    for change in (dict(err=np.ones(6)), dict(n=96), dict(turn=good["turn"]+1e-6)):
        with pytest.raises(ValueError):
            sigma.background(grid, m, good | change, x)


def synthetic(t, x):
    """An analytic solution of the sigma equation, by choice of N/R."""
    l, lt, lx = .4*x*x-.8*t*(1+x*x)-.3*t*t, -.8*(1+x*x)-.6*t, .8*x-1.6*t*x
    c, ct, cx = .5+.2*x*x+.1*t, .1+0*x, .4*x
    source = .8+lx*cx-lt*ct
    s = np.log(source/(1.5*np.sin(2*c)))/2
    return l, s, c, lt, ct, lx, cx


def test_controls_against_direct_evolution(monkeypatch):
    """Evolve each control itself on a changed metric, without a difference equation."""
    def table(grid, m, data, x):
        t = data["times"][:, None]
        l, s, c, lt, ct, lx, cx = np.broadcast_arrays(*synthetic(t, x))
        st = (synthetic(t+1e-5, x)[1]-synthetic(t-1e-5, x)[1])/2e-5
        rim = np.divide(1, x, out=0*x, where=x > 0)
        return np.array([l, s, c, lt, st, ct, lx+rim, 0*l, cx,
                         -1.6*x*np.ones_like(t), 0*l, 0*l])

    monkeypatch.setattr(sigma, "background", table)
    m = SimpleNamespace(F=.7, n=80)
    data = dict(times=np.linspace(-.05, .55, 301))
    out = sigma.measure(None, m, data, 200)["rows"]
    cells = 200
    dx, dt = 1/cells, 1/(4*cells)
    x = np.arange(5*cells//4+1)*dx
    z = np.clip((x-.05)/.05, 0, 1)
    mask = 1-35*z**4+84*z**5-70*z**6+20*z**7
    start = synthetic(0., x)
    rate = (synthetic(1e-5, x)[1]-synthetic(-1e-5, x)[1])/2e-5
    for control, drift in ((0, 1.), (1, 0.)):
        def metric(t, drift=drift):
            l, s = synthetic(t, x)[:2]
            return (l+mask*(start[0]+drift*t*start[3]-l), s+mask*(start[1]+drift*t*rate-s))

        def force(t, c, v, metric=metric):
            l, s = metric(t)
            lt = (metric(t+1e-5)[0]-metric(t-1e-5)[0])/2e-5
            q = np.r_[c[2:0:-1], c, 2*c[-1]-c[-2:-4:-1]]
            lq = np.r_[l[2:0:-1], l, 2*l[-1]-l[-2:-4:-1]]
            g, lx = ((a[:-4]-a[4:]+8*(a[3:-1]-a[1:-3]))/(12*dx) for a in (q, lq))
            lap = (-q[:-4]-q[4:]+16*(q[1:-3]+q[3:-1])-30*c)/(12*dx*dx)
            lap[1:] += g[1:]/x[1:]
            lap[0] *= 2
            a = lap+lx*g-lt*v-1.5*np.exp(2*s)*np.sin(2*c)
            a[-3:] = 0
            return a, g

        c, v = start[2].copy(), start[4].copy()
        flows = []
        for k in range(9*cells//5+1):
            t = k*dt
            a, g = force(t, c, v)
            exact = synthetic(t, x)
            area = -m.F*x*np.exp(exact[0])
            flows.append([area*exact[4]*exact[6], area*v*g,
                          area*(exact[4]-v)*(exact[6]-g)])
            a2, _ = force(t+dt/2, c+dt/2*v, v+dt/2*a)
            a3, _ = force(t+dt/2, c+dt/2*v+dt*dt/4*a, v+dt/2*a2)
            a4, _ = force(t+dt, c+dt*v+dt*dt/2*a2, v+dt*a3)
            c, v = c+dt*v+dt*dt/6*(a+a2+a3), v+dt/6*(a+2*a2+2*a3+a4)
        flows = np.array(flows)
        for row in out:
            i, lo = round(row["x"]/dx), round(row["x"]/dt)
            w = flows[lo:lo+round(row["width"]/dt)+1, :, i]
            actual, passive, square = sigma.simpson(w, dx=dt, axis=0)
            assert row["actual"] == pytest.approx(actual, rel=1e-6)
            bound = 5e-4*max(abs(out[-1]["excess"][control]), abs(actual-passive))
            assert row["excess"][control] == pytest.approx(actual-passive, abs=bound)
            assert row["quadratic"][control] == pytest.approx(square, abs=bound)
            assert row["excess"][2] == row["quadratic"][2] == 0
            assert row["early"] < 1e-4*row["peak"]


@pytest.mark.parametrize("change", [
    lambda d: d["gravity"][0].update(grid=128),
    lambda d: d["gravity"][0].update(length=1.),
    lambda d: [d["boundary"][0][k].update(radius=1.2) for k in ("base", "fine")],
    lambda d: d["boundary"][0]["fine"]["factors"].__setitem__(6, 1e-3),
    lambda d: [d["boundary"][0][k].update(event="tensor_gradient") for k in ("base", "fine")],
    lambda d: d["boundary"][0]["fine"].update(error=1e-5),
    lambda d: d["gravity"][1]["fine"]["min_factors"].__setitem__(0, 1e3),
    lambda d: d["gravity"][1]["fine"]["min_factors"].__setitem__(0, 0.),
    lambda d: d["gravity"][1]["fine"]["last_c2"].__setitem__(0, .017),
    lambda d: d["gravity"][1]["fine"]["min_c2"].__setitem__(0, 2.),
    lambda d: d["gravity"][1]["fine"]["max_c2"].__setitem__(0, 0.),
    lambda d: d["gravity"][1]["fine"].update(strength=.7),
    lambda d: d["gravity"][0]["fine"].update(clock=18.),
    lambda d: [d["gravity"][1][k].update(stop="turn") for k in ("base", "fine")],
    lambda d: [d["gravity"][1][k].update(rate=1.) for k in ("base", "fine")],
    lambda d: d["gravity"][2]["fine"].update(stop="volume", clock=score.LIMIT),
    lambda d: d["gravity"][1]["fine"]["last_factors"].__setitem__(6, .0101),
    lambda d: [d["gravity"][0][k].update(stop="turn", rate=0.) for k in ("base", "fine")],
    lambda d: d["sigma"][0]["rows"][0].update(width=.06),
    lambda d: [r.update(actual=r["actual"]*1.01) for r in d["sigma"][0]["rows"]],
    lambda d: d["sigma"][1]["rows"][-1]["excess"].__setitem__(0, 1e-3),
])
def test_altered_archive(change):
    data = score.read()
    change(data)
    with pytest.raises(ValueError):
        score.score(data)


def test_undecided():
    data = score.read()
    for i, run in enumerate(data["sigma"][:4]):
        row = run["rows"][-1]
        row["excess"][0] = (.5+.001*(i-3))*row["actual"]
        run["rows"][0]["quadratic"][0] *= (-1)**i*(1+i)
    row = score.score(data)["sigma"][0]
    assert row["S1"] is None and row["signs"][0][2] == 0
