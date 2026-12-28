"""Tests of the full-field expansion, trace evolution and replay criteria."""

from copy import deepcopy
import json

import numpy as np
import pytest

from experiments.closure_ledger import vortex_regularity_probe as probe
from geometrodynamics.bulk.vortex_regularity import (
    Disk, acceleration, delay, exponential, fit, profiles, scaled_curvature,
)

ARCHIVE = probe.ROOT/"runs/20261227_vortex_regularity_probe"


@pytest.fixture(scope="module")
def setup():
    return probe.focus.opening.setup()[0]


@pytest.fixture(scope="module")
def archive():
    return json.loads((ARCHIVE/"probe.json").read_text())


def test_analytic_composition_and_clock():
    q = np.zeros(7, dtype=complex)
    q[1] = 2j
    y = exponential(q)
    np.testing.assert_allclose(y[:5], [1, 2j, -2, -4j/3, 2/3])
    T, sigma = 1.e-19, .37
    state = np.zeros((2, 8, 7))
    state[1, [1, 2, 6], 0] = v = np.array([.1, -.6, 2.])
    state[0, [1, 2, 6], 1] = -9*T*sigma*v/2
    assert delay(state, T) == pytest.approx(sigma)
    np.testing.assert_allclose(scaled_curvature(state, T), -sigma*v)


def test_insufficient_samples_rejected():
    with pytest.raises(ValueError, match="insufficient"):
        fit((np.arange(10), np.zeros((8, 10)), np.zeros((8, 10))), .5, 4)


def test_absolute_equations_against_background_subtracted_solver(setup):
    # Deliberately off the constraint surface. Exercise all sources,
    # especially the magnetic term which is tiny at the actual handoff.
    grid = probe.focus.Patch(setup, .00025, .04)
    y0 = np.array([.12, .12, -.19, .05, .16, .33, .17, -.004])
    v0 = np.array([.05, .05, -1., .1, .12, .2, .3, .001])
    bends = np.array([4., -5., -7., 1., 3., 1., -2., .03])
    y = y0[:, None]+.5*bends[:, None]*grid.ell**2
    v = v0[:, None]-.2*bends[:, None]*grid.ell**2
    T = .005
    profile = profiles(setup, grid.spacing, y, v)
    initial, _, _ = fit(profile, T, 6)
    disk = Disk(setup, initial, T)
    x, _, fd = profiles(setup, grid.spacing, y, grid.rhs(y, v))
    z = (x[:10]/(3*T))**2
    acc = acceleration(disk, initial)
    constraints = disk.rhs(initial, True)
    # Restoring the unconstrained lapse acceleration adds the axis Hamiltonian.
    assert abs(constraints[0, 0]) > 1.e-4
    acc[0, 0] += constraints[0, 0]
    predicted = np.polynomial.polynomial.polyval(z, acc.T)
    # Avoid the innermost cell where the static g/x quotient loses precision.
    np.testing.assert_allclose(predicted[:, 1:], T*T*fd[:, 1:10], atol=2.e-8, rtol=1.e-6)
    residual = np.polynomial.polynomial.polyval(z, constraints.T)
    residual[1] *= np.sqrt(z)
    np.testing.assert_allclose(residual[:, 1:], T*T*np.array(grid.rhs(y, v, True))[:, 1:10],
                               atol=1.e-9, rtol=1.e-6)


def test_zero_extension_and_principal_part(setup):
    data = json.loads((ARCHIVE/"slices_96.json").read_text())
    incoming, _ = probe.inputs(setup, data, probe.parent(96))
    state, _, _ = fit(*incoming, 4)
    disk = Disk(setup, state, incoming[1])
    extended = np.pad(state, ((0, 0), (0, 0), (0, 1)))
    full = Disk(setup, extended, incoming[1])
    reference = full.rhs(extended)
    np.testing.assert_allclose(disk.rhs(state), reference[:, :, :-1], atol=1.e-14)
    # A neglected z^5 coefficient feeds back into z^4 via the 2D Laplacian.
    trial = extended.copy()
    trial[0, 7, 5] = 1.
    difference = full.rhs(trial)-reference
    assert difference[1, 7, 4] == pytest.approx(100/9)
    np.testing.assert_allclose(difference[:, :, :4], 0., atol=1.e-14)


def test_actual_handoff_and_independent_overlap(setup, archive):
    data = json.loads((ARCHIVE/"slices_80.json").read_text())
    ref = probe.parent(80)
    incoming, overlap = probe.inputs(setup, data, ref)
    initial, _, cells = fit(*incoming, 4)
    assert cells == 26
    disk = Disk(setup, initial, incoming[1])
    # One short evolution to the independently saved 2b crossing.
    from scipy.integrate import solve_ivp

    def rhs(t, y):
        return disk.rhs(y.reshape(initial.shape)).ravel()

    def crossing(t, y):
        return y.reshape(initial.shape)[0, 2, 0]-np.log(2*setup["b"])

    crossing.terminal = True
    sol = solve_ivp(rhs, [0, 1], initial.ravel(), events=crossing, method="DOP853",
                    rtol=1.e-10, atol=1.e-18)
    state = sol.y_events[0][0].reshape(initial.shape)
    T = overlap[1]
    measured = scaled_curvature(state, disk.clock(state))*T/disk.clock(state)
    wanted = scaled_curvature(fit(*overlap, 4)[0], T)
    assert probe.compare(measured, wanted) < .01
    assert archive["runs"][0]["cells"] == cells
    with pytest.raises(ValueError):
        probe.inputs(setup, data[::-1], ref)


@pytest.mark.parametrize("fine", [96, 128])
def test_all_criteria_and_failure_injection(archive, fine):
    rows = deepcopy([r for r in archive["runs"] if r["n"] in (fine-16, fine)])
    expected = archive["summary"][int(fine == 128)]
    assert not archive["continuum_verified"]
    assert probe.score(rows, fine) == expected
    assert all(expected["checks"].values())
    for r in rows:
        for p in r["late"]:
            error = probe.compare(np.array(p["predicted"]), np.array(p["measured"]))
            assert error == pytest.approx(p["delay_error"], rel=1.e-10)
            assert p["fourth_error"] < .001
    with pytest.raises(ValueError, match="resolution"):
        probe.score(rows[:-1], fine)
    rows[0]["late"][0]["energy"] = 1.e-4
    rows[0]["late"][1]["delay_error"] = .06
    rows[1]["constraints"][1] = .001
    rows[2]["start"]["Y"] = 1.
    checks = probe.score(rows, fine)["checks"]
    assert not any(checks[k] for k in ("budgets", "variation", "delay", "constraints", "initial"))
    rows[1]["late"].pop()
    with pytest.raises(ValueError, match="late"):
        probe.score(rows, fine)


def test_rescaled_series_and_sufficient_constants(archive):
    # For n>=1, n^4(9T)^(n-1) decreases since the ratio is <=16*9T.
    T = 1.e-19
    assert 16*9*T < 1
    factor = 16*9
    # V=m²N² and F=h_c V phi, absolute coefficient norms.
    V = 9*.2**2*np.exp(2)
    assert V < 3 and .036*V*101 < 11
    assert factor*(1+4+T*V) < 721
    assert 14*(2+T*1.e4)+2+1 < 32
    for r in archive["runs"]:
        for point in r["late"]:
            levels = point["levels"]
            assert len(levels) == r["degree"]
            assert all(c >= 0 for c in levels) and sum(levels) < .14
            assert abs(point["phi"]) < 14 and point["support"] < 1
            assert point["C"] < 721 and point["TL_rest"] < 32 and point["drive"] < 11
