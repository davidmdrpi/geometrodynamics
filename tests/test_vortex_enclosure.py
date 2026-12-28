"""Independent comparisons for the continuous vortex enclosure."""
from fractions import Fraction as Q
import json
import shutil
import subprocess

import numpy as np
import pytest

from experiments.closure_ledger import vortex_closed_probe as old
from experiments.vortex_enclosure import run
from geometrodynamics.bulk import vortex_closed as closed
from geometrodynamics.bulk.vortex_bridge import POS


@pytest.fixture(scope="module")
def binary(tmp_path_factory):
    if not shutil.which("g++"):
        pytest.skip("standalone certificate needs a C++20 compiler")
    return run.build(tmp_path_factory.mktemp("verify"))


@pytest.fixture(scope="module")
def model():
    return old.reg.Disk(old.FOCUS.opening.setup()[0], np.zeros((2, 8, 7)), 1.)


@pytest.fixture(scope="module")
def rows():
    return json.loads(run.SOURCE.read_text())["runs"]


@pytest.mark.parametrize("phase", [0, 1])
def test_slow_exterior(model, phase):
    data = json.loads(old.SOURCE.read_text())["local"][phase]["data"]
    T = float(data["T"])
    u = sum(float(data["velocities"][i][0])*a for i, a in ((1, 1), (2, 3)))/4
    for x in np.r_[T, 3*T, np.linspace(64*T, 128*T, 21), np.geomspace(128*T, .125, 60),
                   np.linspace(.125, .25, 21), np.linspace(.25, 1., 30), 2.]:
        result = closed.extend(data, model, x, .06587, slow=True)
        jets, rates, E, defects = result
        if x <= 64*T:
            for a, b in zip(result, closed.extend(data, model, x, .06587)):
                np.testing.assert_array_equal(a, b)
        if x >= 64*T:
            assert E > 5.35*rates[1]**2
            assert max(abs(defects)/[rates[1]**2, abs(rates[1])]) < 1.e-13
    assert rates[1]/u == pytest.approx(np.sqrt(512*T), rel=1.e-13, abs=0.)
    assert rates[1]/u < 7.1e-9
    for x in (90*T, .18):
        h = 1.e-5
        a, b, c = [closed.taper(x*np.exp(z), T) for z in (-h, 0., h)]
        np.testing.assert_allclose((c-a)[:2]/(2*h), b[1:], atol=1.e-8)


def test_full_rhs(binary, model, rows):
    # Independently transform the physical Disk derivatives to moving z,
    # including the electric normalization and the two volume variables.
    rng = np.random.default_rng(445)
    for row in rows:
        data = row["data"]
        T = float(data["T"])
        params = list(run.box(data))[:9]
        for pair, value in zip(params[3:], (model.F, model.hc, model.m2, model.lam,
                                            model.alpha, model.vev2)):
            assert pair[0] <= float(value) <= pair[1]
        state = np.zeros((2, 8, 6))
        state[:, :, :5] = np.array([data["q"], data["v"]], float)[:, :, :5]
        state[:, :, 1:] += rng.uniform(-1.e-5, 1.e-5, (2, 8, 5))
        state[0, :, 5] = rng.choice([-1, 1], 8)*np.array(POS, float)/125
        q, v = state
        q[:3, 0] = 0.
        y = state.copy()
        y[1, 2] = v[1]+3*v[2]
        y[1, 2, 0] = v[1, 0]+v[2, 0]
        inputs = params+[(Q(z), Q(z)) for z in y[:, :, :5].ravel()]
        out = subprocess.check_output([binary, "rhs"], text=True, input=run.encode(inputs))
        low, high = np.fromstring(out, sep=" ").reshape(2, 8, 5, 2).transpose(3, 0, 1, 2)
        q[:3, 0] = np.log(np.array(data["q"], float)[:3, 0])
        q[7, 1:] *= T
        v[7] *= T
        disk = old.reg.Disk(model.p, state, T)
        L = v[1, 0]+3*v[2, 0]
        expected = disk.rhs(state, radius=np.sqrt(.016/T))-L*np.arange(6)*state
        expected[0, 7, 1:] = (expected[0, 7, 1:]-L*q[7, 1:])/T
        expected[1, 7] = (expected[1, 7]-L*v[7])/T
        expected[1, 2, 1:] = expected[1, 1, 1:]+3*expected[1, 2, 1:]
        expected[1, 2, 0] += expected[1, 1, 0]
        target = expected[:, :, :5]
        assert np.all(low-3.e-15 <= target) and np.all(target <= high+3.e-15)
        assert np.max(high[:, :, :4]-low[:, :, :4]) < 1.e-7


def test_reject_bad_tube(binary, rows):
    inputs = list(run.box(rows[0]["data"]))
    inputs[9+5*4] = (Q(1), Q(1))
    out = subprocess.run([binary, "5", "0"], text=True, input=run.encode(inputs),
                         capture_output=True)
    assert out.returncode and "bridge exited" in out.stderr


@pytest.mark.parametrize("phase", [0, 1])
def test_continuous_hull(binary, rows, phase):
    group = [r for r in rows if r["n"] in run.GRIDS[phase]]
    result = run.verify(binary, group, phase, 5)
    assert result["entry"] < .993 and result["bridge"] < .975
    a, b = result["turn_R_b"]
    assert all(a < r["projected"]["reversal"] < b for r in group)
    assert result["vw"][1] < 0 and result["vr"][1] < 0
    assert result["entry_R_b"][1] < 2.**-19


def test_early_closed_extensions(model, rows):
    for row in rows:
        data = run.closed_core(row["data"])
        T = float(data["T"])
        # Check the core against the independent constraint iteration of #445.
        projected, _ = old.handoff.project(row["data"], model)
        for x in np.r_[T/2, np.linspace(T, 4*T, 61), np.geomspace(4*T, .25, 60),
                       np.linspace(.25, 1., 41), 2.]:
            jets, v, E, defects = closed.extend(data, model, x, .06587, slow=True)
            assert E > .075
            assert max(abs(defects)) < 5.e-14
            if x <= T:
                y = x*x/(.001*T)
                predicted = projected[1]@y**np.arange(projected.shape[2])
                predicted[4] *= x*x
                predicted[5] *= x
                np.testing.assert_allclose(v, predicted, atol=1.e-13, rtol=1.e-13)
        assert .19 < v[1]/float((data["velocities"][1][0]+3*data["velocities"][2][0])/4) < .2


def test_replays(rows):
    archived = json.loads((run.HERE/"results.json").read_text())
    assert len(archived) == 20
    for row in rows:
        pair = [r for r in archived if r["cases"] == [[row["n"], row["degree"]]]]
        assert [r["power"] for r in pair] == [5, 6]
        for key in ("turn_R_b", "entry_R_b", "T", "D", "J", "L1", "vw", "vr"):
            assert max(r[key][0] for r in pair) <= min(r[key][1] for r in pair)
        for r in pair:
            assert r["turn_R_b"][0] <= row["projected"]["reversal"] <= r["turn_R_b"][1]
            assert r["bridge"] < .975 and r["entry"] < .993
