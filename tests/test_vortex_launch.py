"""Analytic launch constraint bounds and numerical time-refinement controls."""
import json
import shutil
from types import SimpleNamespace

import numpy as np
import pytest
from scipy.interpolate import make_interp_spline

from experiments.vortex_launch import certificate as cert, replay
from experiments.vortex_launch.compare import profiles
from geometrodynamics.bulk.vortex_closed import constraints


def read(name):
    return json.loads((cert.HERE/name).read_text())


@pytest.fixture(scope="module")
def verifier(tmp_path_factory):
    if not shutil.which("g++"):
        pytest.skip("C++20 required for the interval replay")
    return cert.build(tmp_path_factory.mktemp("initial"))


@pytest.mark.parametrize("phase", (0, 1))
def test_initial(verifier, phase):
    result = cert.verify(verifier, read("data.json"), phase)
    archive = read("bounds.json")[phase]
    assert result["proof"] == archive["proof"]
    assert result["proof"]["lip"] < .012
    assert result["proof"]["image"] < 1.4e-6
    assert result["proof"]["speed2_low"] > 0
    for key in ("kinetic_min", "packet", "residual_prefix", "momentum"):
        with pytest.raises(ValueError, match=key):
            cert.contraction(dict(result["bounds"], **{key: 0 if key.endswith("_min") else 1}), phase)


def test_broken_geometry_rejected(verifier):
    data = read("data.json")
    data["base"][2][0] = str(float(data["base"][2][0])+1.e-6)
    with pytest.raises(ValueError):
        cert.verify(verifier, data, 0)


@pytest.mark.parametrize("phase", (0, 1))
def test_physical_constraints(phase):
    # Independent physical constraints in a local chart assigned x=1 at
    # each test point. Differentiate the actual initial fields with splines.
    data = read("data.json")
    ell, y, v, fit = profiles(data, phase)
    record = read("bounds.json")[phase]
    assert fit["derivative"] <= record["proof"]["image"]
    assert record["proof"]["speed2_low"] < fit["speed"]**2 < record["proof"]["speed2_high"]
    for item, key in (("residual_C", "hamiltonian"), ("residual_M", "momentum"), ("linear", "linear")):
        assert fit[item] <= record["bounds"][key]
    omega = np.pi/(2*ell[-1])
    t = omega*ell
    c = np.zeros((5, 241))
    for i, row in enumerate(data["base"]):
        c[i, (2 if i == 1 else int(i == 3))::2] = row
    c[1, 0] = -c[1].sum()
    l, w, r, chi, G = c@np.cos(np.outer(np.arange(241), t))
    W = np.sin(t)*np.exp(w)/omega
    N = np.exp(l)
    v[4] *= W**2
    v[5] *= W
    W[0] = 1.  # excluded from the local stencils
    values = np.array([l+y[0], np.log(W)+y[1], r+y[2], np.pi/2+chi,
                       np.zeros_like(t), np.sin(t)*G, y[6], y[7]])
    f = make_interp_spline(ell[::4], values[:, ::4], k=7, axis=1)
    dN = make_interp_spline(ell, N, k=5).derivative()
    u = make_interp_spline(ell, v, k=5, axis=1)
    model = SimpleNamespace(F=2.976083726075489, lam=.022779176649979804, q2=.00007,
                            hc=np.sqrt(.00056), m2=7.094728915022598,
                            alpha=2480888.1301937094, vev2=.000045346663813985004)
    for i in range(301, len(ell)-15, 139):
        x = ell[i]
        dx = N[i]*f(x, 1)
        dx[4] = .005335967691207192*W[i]*np.exp(-3*r[i])
        dxx = N[i]**2*f(x, 2)+dN(x)*dx
        jets = np.stack([f(x), dx, dx+dxx], axis=1)
        jets[1, 1] -= 1
        rates = np.stack([u(x), N[i]*u(x, 1)], axis=1)
        C, M = constraints(model, 1., 1., jets, rates)
        assert abs(C) < 1.e-7 and abs(M) < 1.e-10


def test_filter_symbol():
    L = np.diag([-1., -1.e4])
    model = SimpleNamespace(matrix=L, rhs=lambda y, v: (L@y.ravel()).reshape(y.shape))
    h = .0145
    damped = replay.Damped(model, h)
    y, v = np.ones((1, 2)), np.ones((1, 2))
    base = replay.Radau5(model, h).advance(y, v)
    z = -(.65*h)**2*L.diagonal()
    factor = (1-(z/(1+z))**6)**2
    np.testing.assert_allclose(damped.advance(y, v), np.array(base)*factor, atol=1.e-13)
    assert factor[1] < .99 and factor[0] == 1.


def test_saved_refinements():
    for row in read("replay.json"):
        phase = row["phase"]
        original = [r for r in json.loads(replay.late.SOURCE.read_text())["runs"]
                    if r["n"] in replay.late.GRIDS[phase]]
        base, plain, damped = row["gains"]
        assert max(base["log10_gain"], damped["log10_gain"]) < 1.e-8
        assert plain["log10_gain"] > 22
        for fit in row["fits"]:
            assert replay.misses(original, fit["data"]) == fit["misses"]
            assert fit["misses"]["phi_0"] > 0
        for result in row["expanded"]:
            assert result["bridge"] < .975 and result["entry"] < .993


def archived_slow(model, phase):
    """The slow velocity rows of data.json on the grid, before any constraint solve."""
    data = read("data.json")
    k = np.arange(241)
    c = np.zeros((6, len(k)))
    for i, row in enumerate(data["launches"][phase]["slow"]):
        c[i, (2 if i == 0 else int(i in (3, 4)))::2] = row
    c[0, 0] = c[1].sum()-c[0].sum()  # f_s = f_w at the axis
    slow = np.zeros_like(model.modes[0])
    slow[:6] = c@np.cos(np.outer(k, np.pi*model.ell/(2*float(data["end"]))))
    return slow


def test_grid_projection():
    p, modes = replay.opening.setup()
    for n in (96, 128):
        m = replay.opening.ReturnTrial(p, modes, n, .02).model
        phase = int(n == 128)
        # The archived direction must be the slow mode. Rounding the matrix entries
        # alone moves the computed mode by up to 1.2e-7 of each field. That error
        # differs between machines, so launch along the archived direction below.
        slow = archived_slow(m, phase)
        mode = m.modes[0].copy()
        mode[0] -= m.axis(mode)
        size = np.max(abs(slow[:6]), axis=1)
        assert np.all(np.max(abs(mode-slow)[:6], axis=1) < 1.e-6*size)
        m.modes[0] = slow
        raw = replay.sampled_initial(m)
        original = m.launch(modes, .01*p["b"]**3, phase*np.pi/2, -1)
        corrected = replay.projected_initial(m)
        assert max(m.residual(*corrected)) < 1.e-12
        assert max(m.residual(*raw)) > 1.e-11
        assert np.max(abs(np.array(corrected)-original)) < 1.e-10

        def momenta(state):
            y, v = state
            return np.exp([y[1]+3*y[2], y[1]-3*y[2]])*v[6:]
        np.testing.assert_allclose(momenta(corrected), momenta(raw), atol=1.e-16, rtol=1.e-13)


def test_sampling_archive():
    controls = read("controls.json")
    assert [r["phase"] for r in controls] == [0, 1]
    for row in controls:
        diag = row["diagnostics"]
        assert diag["projected"]["misses"] == [{}, {}]
        assert [r["power"] for r in row["combined"]] == [5, 6]
        for r in row["combined"]:
            assert r["entry"] < .993 and r["bridge"] < .975
            assert len(r["cases"]) == (8 if row["phase"] else 10)
    assert "misses" not in controls[1]["diagnostics"]["sampled"]
    assert controls[0]["diagnostics"]["sampled"]["misses"][0]["Pi_0"] > 5.e-6
