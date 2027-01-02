"""Equations from the metric, an independent evolution, the free internal radius and altered archives."""
import itertools

import numpy as np
import pytest
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

from experiments.prevent_trapping import barrier, parent, run, score
from geometrodynamics.bulk.closed_pulse import B, C, DENSITY, EPS, TENSION, Grid, Launch


def spectral(launch, end, count=24):
    """Second solver: cosine collocation away from both ends, adaptive steps."""
    j = np.arange(count)
    x = (j+.5)*np.pi/2/count
    modes = np.cos(2*np.outer(x, j))
    back = np.linalg.inv(modes)
    d1, d2 = -2*j*np.sin(2*np.outer(x, j))@back, -4*j*j*modes@back
    ends = np.cos(np.pi*np.outer([0, 1], j))@back

    def profile(z):
        return launch.mean+launch.amplitude*np.cos(np.pi*z)

    def slope(z):
        a = launch.amplitude
        return -(z*(1-launch.expansion**2+launch.mean**2/2+a*a/4)
                 + launch.mean*a*np.sin(np.pi*z)/np.pi+a*a*np.sin(2*np.pi*z)/(8*np.pi))

    def stop(t, y):
        return y[0]

    stop.terminal = True
    ray = solve_ivp(lambda t, y: (y[1], slope(y[0])), (0, 9), (1., 0.), events=stop,
                    dense_output=True, rtol=1e-12, atol=1e-13)
    lapse = 2*ray.t_events[0][0]/np.pi
    z, dz = ray.sol(lapse*x)
    area = 1/(1-launch.expansion**2+launch.mean**2/2+launch.amplitude**2/4)
    one = np.ones(count)
    start = np.concatenate((np.log(-area*dz/np.sin(x)), np.log(lapse)*one, 0*one,
                            launch.expansion*lapse*one, launch.expansion*lapse*one,
                            lapse*profile(z)))

    def flow(t, y):
        w, s, f, u, v, p = y.reshape(6, -1)
        n2, lx, fx = np.exp(2*s), d1@w+1/np.tan(x), d1@f
        return np.concatenate((u, v, p, d2@w-1/np.sin(x)**2+lx**2-u*u+2*n2,
                               d2@s+n2+(fx**2-p**2)/2, d2@f+fx*lx-u*p))

    def equator(t, y):
        y = y.reshape(6, -1)
        return ends[1]@y[3]*np.exp(-ends[1]@y[1])

    sol = solve_ivp(flow, (0, end), start, method="DOP853", events=equator, rtol=1e-9, atol=1e-11)
    return sol, equator, ends


def test_second_solver():
    for sign in (1, -1):
        launch = Launch(1.05, sign*.95)
        sol, equator, ends = spectral(launch, .3)
        grid = Grid(128)
        y = launch.initial(grid)
        for _ in range(60):
            y = grid.step(y, .005)
        last = sol.y[:, -1].reshape(6, -1)
        np.testing.assert_allclose(y[:, [0, -1]], last@ends.T, atol=2e-5)
        d = grid.diagnostics(y)
        assert d["equator"] == pytest.approx(equator(0, sol.y[:, -1]), abs=1e-5)
        if sign > 0:
            archived = score.archive()[8]["runs"][-1]["first"]
            assert sol.t_events[0][0] == pytest.approx(archived, abs=1e-5)


def test_trapped_equators_expand_again():
    """With the internal radius fixed, trapping is no sign of a later collapse."""
    for launch in (Launch(.8, .95), Launch(1.25, 1.2)):
        sol, equator, _ = spectral(launch, 2.)
        values = np.array([equator(0, y) for y in sol.y.T])
        assert values.min() < -.005 and values[-1] > .5


def sphere_mass(eps):
    """Squared mass of a small uniform change of the internal radius, external unit one."""
    b, c = 1-2*eps, 1-4*eps
    d = (b*c)**1.5
    tension, density = (b+c)/(2*d), (b-c)/(2*eps*d)

    def ricci(s):
        """Sphere eigenvalue from the metric equation at q=(q3, exp(2s) q_S)."""
        y, h = np.exp(2*s), 1e-7

        def f(v):
            rho, volume = density*(c/v[1])**3, (v[0]*v[1])**1.5
            return np.array([y**1.5-volume*(tension+eps*rho)/v[0],
                             y**.5-volume*(tension-eps*rho)/v[1]])

        v = np.array([b, c])
        for _ in range(8):
            jac = np.array([(f(v+h*e)-f(v-h*e))/(2*h) for e in np.eye(2)]).T
            v = v-np.linalg.solve(jac, f(v))
        assert max(abs(f(v))) < 1e-13
        return (1-v[1]/y)/eps

    assert ricci(0.) == pytest.approx(4)
    return -8-(ricci(1e-4)-ricci(-1e-4))/2e-4


def test_internal_radius_is_unstable():
    """The fixed sphere is a maximum of its potential at the registered coupling."""
    assert sphere_mass(1e-4) == pytest.approx(-2, abs=.002)
    assert sphere_mass(EPS) == pytest.approx(-1.3585, abs=1e-3)
    assert brentq(sphere_mass, .06, .1) == pytest.approx(.09585, abs=1e-4)


def test_constants():
    d = (B*C)**1.5
    assert d*(TENSION+EPS*DENSITY) == pytest.approx(B)
    assert d*(TENSION-EPS*DENSITY) == pytest.approx(C)


def test_diagnostics_on_generic_fields():
    """Compare every output with formulas written for W, N and phi on a generic state."""
    grid = Grid(256)
    x = grid.x
    c2, s2 = np.cos(2*x), np.sin(2*x)
    w, s, f = .1+.2*c2, .1+.2*c2+.15*np.sin(x)**2, .3*c2
    u, v, p = .1*c2-.05, .2+.1*c2, .7-.4*c2
    d = grid.diagnostics(np.array([w, s, f, u, v, p]))
    lapse, big = np.exp(s), np.sin(x)*np.exp(w)
    lx = np.zeros_like(x)
    lx[1:] = 1/np.tan(x[1:])-.4*s2[1:]
    low = ((u+abs(lx))/lapse)[1:].min()
    assert d["minimum"] == pytest.approx(low, abs=1e-7)
    assert d["equator"] == pytest.approx(u[-1]/lapse[-1])
    assert d["budget"] == pytest.approx(big[-1]*u[-1]/lapse[-1]**2)
    assert d["source"] == pytest.approx(big[-1]*(1-(p[-1]**2/2+u[-1]*v[-1])/lapse[-1]**2))
    fx = -.6*s2
    assert d["margin"] == pytest.approx((1-EPS*(fx**2-p**2)/(B*lapse**2)).min(), abs=1e-7)
    assert d["slice_margin"] == pytest.approx((1-EPS*fx**2/(B*lapse**2)).min(), abs=1e-7)
    assert d["convexity"] == pytest.approx((np.minimum(u, v)/lapse).min())
    assert d["axis"] == pytest.approx(abs(w[0]-s[0]), abs=1e-12)
    i = len(x)//2
    assert d["flow"] == pytest.approx(-big[i]*p[i]*fx[i], rel=1e-6)
    assert d["charge"] == pytest.approx(np.trapezoid(big*p, x) if hasattr(np, "trapezoid")
                                        else np.trapz(big*p, x), rel=1e-12)
    wx, sx = -.4*s2, -.4*s2+.15*s2
    wxx, cw = -.8*c2, -.8*np.cos(x)**2
    cs = -.5*np.cos(x)**2
    h = wxx+2*cw+wx**2-1-cs-sx*wx-u*v+lapse**2+.5*(p**2+fx**2)
    assert d["h"] == pytest.approx(abs(h).max(), rel=1e-6)
    sin, cos = np.sin(x), np.cos(x)
    mom = sin*(-.2*s2)+(u-v)*(cos+sin*wx)-sin*sx*u+sin*p*fx
    assert d["momentum"] == pytest.approx(abs(mom).max(), rel=1e-6)


def test_measure_and_registered_cases():
    launches = list(run.cases())
    assert [(c.mean, c.amplitude) for c in launches] == [
        (m, s*d) for m, d, s in itertools.product((.8, 1.05, 1.25), (.65, .95, 1.2), (1, -1))]
    assert all(c.expansion == .06 for c in launches)
    a = run.measure(launches[8], 128)
    b = score.archive()[8]["runs"][0]
    for key, value in b.items():
        assert a[key] == pytest.approx(value, rel=1e-4, abs=1e-12)
    polar = run.evolve(launches[9], 128)
    assert polar["time"][-1] == pytest.approx(1.65)
    assert len(polar["time"]) == np.ceil(4*1.65/(np.pi/128))+1
    for bad in (7, 6):
        with pytest.raises(ValueError):
            Grid(bad)


def test_lost_branch(monkeypatch):
    launch = Launch(.8, -.95)
    for key, value in (("margin", 0.), ("slice_margin", -1.), ("h", np.nan)):
        with monkeypatch.context() as patch:
            old = Grid.diagnostics
            patch.setattr(Grid, "diagnostics", lambda self, y, k=key, v=value: {**old(self, y), k: v})
            with pytest.raises(ArithmeticError):
                run.evolve(launch, 16)


def test_parent_entries():
    rows = np.array(list(parent.entries()))
    assert len(rows) == 7 and min(rows[:, 1]) == 0
    np.testing.assert_allclose([min(rows[:, 2]), max(rows[:, 2])], [-1.3146, -1.1086], atol=1e-4)
    np.testing.assert_allclose([min(rows[:, 3]), max(rows[:, 3])], [.8572, .9853], atol=1e-4)
    np.testing.assert_allclose([min(rows[:, 4]), max(rows[:, 4])], [-2.0686, -1.6302], atol=1e-4)


def test_barrier_against_quadrature():
    z = np.linspace(0, 1, 20001)
    u = .8-.95*np.cos(np.pi*z)
    step = z[1]
    k = 1+u*u/2
    inner = np.concatenate(([0], np.cumsum(k[1:]+k[:-1])*step/2))
    outer = np.concatenate(([0], np.cumsum(inner[1:]+inner[:-1])*step/2))
    lapse = 1-.3*z**2+.05*z**4
    angular = lapse*(1-u*u/2)+(.6*z-.2*z**3)*inner
    radial = angular+(-.6+.6*z*z)*2*(outer[-1]-outer)
    coarse, fine = ([float(v) for v in barrier.bounds(n)] for n in (128, 256))
    for exact, a, b in zip((radial.min(), angular.min()), coarse, fine):
        assert a < b < exact < b+.03
    with pytest.raises(ValueError):
        barrier.bounds(16)


@pytest.mark.parametrize("row,run_,key,value", [
    (1, 2, "slice_margin", 1.1), (1, 2, "min_equator", .07),
    (1, 2, "axis", -1e-9), (1, 1, "h", 1e-9), (1, 1, "momentum", 1e-12), (1, 0, "axis", 1e-13),
    (1, 2, "drift", 1e-3), (1, 0, "minimum", .001), (2, 1, "first", .19), (2, 2, "first", None),
    (1, 2, "end", 1.7), (2, 2, "first", .9), (0, 1, "minimum", .05)])
def test_altered_archive(row, run_, key, value):
    rows = score.archive()
    rows[row]["runs"][run_][key] = value
    with pytest.raises(ValueError):
        score.score(rows)


def test_altered_order():
    rows = score.archive()
    with pytest.raises(ValueError):
        score.score(rows[:-1])
    rows[0], rows[1] = rows[1], rows[0]
    with pytest.raises(ValueError):
        score.score(rows)
