"""Independent PDE, work, transfer, and interval checks for the incoming solver."""
import json
from pathlib import Path

import mpmath as mp
import numpy as np
import pytest

from experiments.vortex_energy import bound, handoff, run
from experiments.vortex_energy.interval import Box, product
from geometrodynamics.bulk.neck_focus import Patch
from geometrodynamics.waves.vortex_energy import Galerkin, Samples, apply, change, source


@pytest.fixture(scope="module")
def background():
    return run.setup()


@pytest.fixture(scope="module", params=[False, True])
def model(request, background):
    return Galerkin(background[0], 32, sine=request.param)


def test_source_against_packet(model):
    a = model
    m, T = Samples.monitor(a)
    y, v = apply(T, np.random.default_rng(41).normal(size=(2, 8, a.n))*1.e-4)
    d, dd = m.derivatives(y)
    value = change(m.rhs(*change(np.stack([y, v]), -1)))
    u, r = m.w, m.r
    b = u+3*r
    drift = np.array([0*b, 2*b, b, b, 3*(u+r), 3*(u+r), b, u-3*r])
    if a.sine:
        theta = a.coord.theta(m.ell)
        powers = np.array([0, 2, 1, 1, 3, 3, 1, 1])[:, None]
        bare = powers*a.coord.speed/np.tan(theta)
        m.extra = drift-bare
        drift = bare
    expected = dd+drift*d+source(m, y, d, v)
    np.testing.assert_allclose(value, expected, atol=2.e-11, rtol=1.e-12)
    np.testing.assert_allclose(m.integral.sum(), model.coord.speed**-1*np.pi/2
                               * np.mean(m.W*m.R**3), atol=2.e-5)


def test_work_identity(model):
    a = model
    y, v = np.random.default_rng(19).normal(size=(2, 8, a.n))*1.e-4
    rate = np.sum(v*apply(a.mass, a.rhs(y, v)) + y*apply(a.stiffness, v))
    input_work = np.sum(a.weights*apply(a.T, v)*a.force(y, v))
    loss = np.sum(apply(a.factor, v)**2)
    assert loss > 0
    assert abs(rate-input_work+loss) < 1.e-13
    assert np.count_nonzero(a.rhs(0*y, 0*v)) == 0
    np.testing.assert_allclose(apply(a.project, apply(a.T, y)), y, atol=1.e-11)


def test_launch_and_transfer(model, background):
    p, modes = background
    for phase in (0, 1):
        state = run.initial(model, phase, modes)
        assert abs(model.axis(state[1])) < 1.e-6
        patch = Patch(p, .00025, .04)
        y, v = patch.transfer(model, *state)
        np.testing.assert_allclose(y[:3], np.broadcast_to(y[0], y[:3].shape), atol=1.e-11)
        assert max(abs(v[6])) > 0 if phase else max(abs(y[6])) > 0
        # At the equator odd fields vanish, including after modal transfer.
        assert np.max(abs(model.sample_modes(np.array([p["end"]]), state)[:, 3:5])) < 1.e-14


def test_elementary_ranges():
    with mp.workdps(70):
        for fun in ("sin", "cos", "expm1", "exp"):
            cap = .125 if fun.startswith("exp") else 4.
            x = np.linspace(-cap, cap, 21)
            out = getattr(Box(x[:-1], x[1:]), fun)()
            for k in range(len(x)-1):
                for val in (x[k], (x[k]+x[k+1])/2, x[k+1]):
                    exact = getattr(mp, fun)(mp.mpf(val))
                    assert out.lo[k] <= exact <= out.hi[k]
    with pytest.raises(ArithmeticError):
        Box(.126).exp()
    with pytest.raises(ArithmeticError):
        1/Box(-1, 0)
    with pytest.raises(ValueError):
        product(np.zeros((1, 2049)), np.zeros((2049, 1)))


def test_radius_transport(model, background):
    state = run.initial(model, 0, background[1])
    proof = bound.Tube(model)
    h = 2.**-15
    r = np.full(8, 1.e-14)
    q, v = state
    g = model.grid
    args = apply(model.T, q), apply(model.D, q), apply(model.T, v)
    enclosure = bound.evaluate(proof.grid, *(Box(x-1.e-8, x+1.e-8) for x in args))
    f = np.array(source(g, *(x+1.e-9 for x in args)))
    assert np.all((enclosure.lo <= f) & (f <= enclosure.hi))
    new, end, tube, distance = proof.slab(state, h, r, r, forcing=1.e-6)
    assert np.all(end >= r+h*1.e-6)
    assert np.all(tube > r)
    assert np.all(distance <= end)
    _, last, _, _ = proof.slab(new, h, end, distance)
    assert np.all(last >= end)
    with pytest.raises(ArithmeticError):
        proof.slab(state, h, r, r, forcing=1.e12)
    with pytest.raises(ValueError):
        proof.slab(state, h, -r, r)


def test_frame_rejects_wrong_weights(background):
    a = Galerkin(background[0], 16)
    a.weights *= 1.1
    with pytest.raises(ArithmeticError, match="frame"):
        bound.frame(a, True)


def test_archive(background):
    here = Path(run.__file__).parent
    rows = json.loads((here/"handoff.json").read_text())
    for phase in (0, 1):
        ref = handoff.previous(background[0], phase)
        group = [r for r in rows if r["phase"] == phase]
        assert {(r["cap"], r["damping"]) for r in group} >= {(.012, 5.), (.006, 5.)}
        for row in group:
            assert run.replay.opening.accurate(row["maxima"])
            assert row["first_failure"] is None and max(row["patch"][:2]) < 1.e-5
            assert [r["degree"] for r in row["fits"]] == [4, 6]
            for fit in row["fits"]:
                assert run.replay.misses(ref, fit["data"]) == fit["misses"] == {}


def test_actual_time_integration(model, background):
    state = run.initial(model, 0, background[1])
    row = bound.propagate(model, state, steps=3)
    assert 0 < row["total"] < 1.e-6
    assert np.all(np.array(row["final"]) > row["gap"])
    assert max(row["frame"]) < .01


def test_archived_propagation_and_failures():
    here = Path(run.__file__).parent
    bounds = json.loads((here/"bounds.json").read_text())
    rows = json.loads((here/"sampling.json").read_text())
    for phase in (0, 1):
        last = max((r for r in bounds if r["phase"] == phase and r["original"]),
                   key=lambda r: r["time"])
        assert last["time"] == .03125 and last["total"] < .0022
        assert last["total"] >= np.linalg.norm(last["final"])
        trial = next(r for r in rows if r["phase"] == phase and r["sine"])
        assert not trial["original"] and trial["n"] == 128
        assert trial["first_failure"] is not None and not run.replay.opening.accurate(trial["maxima"])
