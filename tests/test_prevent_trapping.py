"""Equation checks, analytic controls and independent checks on the archive."""
from fractions import Fraction
from itertools import islice

import numpy as np
import pytest
from scipy.integrate import quad, simpson
from scipy.optimize import brentq

from experiments.prevent_trapping import barrier, run, score, tilt
from geometrodynamics.bulk.closed_pulse import B, C, EPS, FLUX, TENSION, Grid, Launch


def test_full_metric_variation_and_cones():
    # Differentiate both determinants, the form norm and scalar coupling
    # at fixed Ricci using complex steps in arbitrary directions.
    rng = np.random.default_rng(470)
    q = np.diag([-1., 1., 1., .5, .5, .5])
    for v in ([1.4, .7], [.2, 1.1], [.9, -.9]):
        p = np.r_[v, np.zeros(4)]
        ric = np.diag([2.]*3+[4.]*3)@q+np.outer(p, p)
        g = q-EPS*ric

        def action(metric, field):
            h = metric+EPS*np.outer(field, field)
            rho = .5*FLUX**2*np.linalg.det(np.linalg.inv(h)[3:, 3:])
            return (np.sqrt(-np.linalg.det(metric+EPS*ric))
                    - np.sqrt(-np.linalg.det(h))*(TENSION+EPS*rho))/EPS

        for _ in range(12):
            d = rng.normal(size=(6, 6))
            w = rng.normal(size=6)
            h = 1e-20j
            assert abs(action(g+h*(d+d.T), p).imag/h.imag) < 5e-13
            current = -np.sqrt(-np.linalg.det(q))*w@np.linalg.solve(q, p)
            assert action(g, p+h*w).imag/h.imag == pytest.approx(current, abs=1e-13)
            k = np.r_[np.sqrt(w[1:]@q[1:, 1:]@w[1:]), w[1:]]
            assert k@g@k <= 1e-14
            assert k@ric@k >= -1e-14


def test_launch_constraints_and_matching():
    grid = Grid(256)
    for launch in run.cases():
        y = launch.initial(grid)
        d = grid.diagnostics(y)
        assert max(d["axis"], d["h"], d["momentum"]) < 3e-6
        assert d["minimum"] == pytest.approx(.06)
        w, s, _, _, _, p = y
        area = np.exp(w+s)*grid.sin
        for v, expected in [(1., 1.), (p*np.exp(-s), launch.mean),
                            ((p*np.exp(-s))**2, launch.mean**2+launch.amplitude**2/2)]:
            assert simpson(area*v, x=grid.x) == pytest.approx(launch.area*expected, abs=1e-7)


@pytest.mark.parametrize("mean", [.8, 1.8])
def test_closed_homogeneous_exact(mean):
    launch = Launch(mean, 0.)
    grid = Grid(64)
    y = launch.initial(grid)
    for _ in range(80):
        y = grid.step(y, .005)

    def squared(tau):
        return (.5+(launch.area-.5)*np.cosh(2*tau)
                + launch.area*launch.expansion*np.sinh(2*tau))

    tau = brentq(lambda t: quad(lambda r: squared(r)**-.5, 0, t)[0]-.4, 0, .4)
    np.testing.assert_allclose(np.exp(2*y[:2]), squared(tau), atol=1e-9, rtol=0)
    np.testing.assert_allclose(y[5], mean*launch.area/np.sqrt(squared(tau)), rtol=1e-9)
    assert (grid.diagnostics(y)["minimum"] < 0) == (mean > 1.5)


def test_rational_initial_barrier():
    radial, angular = barrier.bounds()
    assert isinstance(radial, Fraction) and isinstance(angular, Fraction)
    assert radial > Fraction(8, 100) and angular > Fraction(14, 100)


def test_tilted_foliation_and_charge_transport():
    a = tilt.check(128)
    assert a["tilt"] < .38 and min(a["radial"], a["angular"]) > .059
    assert a["balance"] < 1e-7 and a["raw"] < -.1
    assert a["outward"] > .2 and a["inward"] < -.05


def test_matched_replay_and_scores():
    rows = score.archive()
    result = score.score(rows)
    assert result["splits"] == 7
    assert result["pairs"][3] == ("unresolved", "clear")
    for i, launch in enumerate(islice(run.cases(), 2, 4), 2):
        saved = rows[i]["runs"][0]
        measured = run.measure(launch, 128)
        for key in ("first", "minimum", "margin", "end", "min_equator"):
            if saved[key] is None:
                assert measured[key] is None
            else:
                assert measured[key] == pytest.approx(saved[key], abs=1e-8)


@pytest.mark.parametrize("key,value", [("margin", 0.), ("first", .1), ("budget", 1e-3),
                                       ("drift", np.nan), ("end", 1.), ("n", 511),
                                       ("h", 1e-3), ("minimum", .02)])
def test_score_rejects_corruption(key, value):
    rows = score.archive()
    rows[1]["runs"][-1][key] = value
    with pytest.raises(ValueError):
        score.score(rows)
