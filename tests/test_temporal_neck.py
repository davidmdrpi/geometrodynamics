"""Time controller, angular event handling and convergence records."""

import json
import shutil

import numpy as np
import pytest

from experiments.closure_ledger.antipodal_network import temporal_neck as tm

compiler = pytest.mark.skipif(
    shutil.which("g++") is None, reason="neck solver needs g++"
)


def test_temporal_inputs():
    for p in (
        {"bracket": 0},
        {"tolerance": float("nan")},
        {"tolerance": 1},
        {"end": 0},
        {"cap_factor": 1},
    ):
        with pytest.raises(ValueError):
            tm.evolve(16, False, 0.1, **p)


@compiler
def test_equilibrium_and_output_clock():
    x, status, _ = tm.evolve(32, True, 0, end=0.9)
    assert status == 0
    assert x.shape == (91, len(tm.FIELDS))
    assert x[:, 0] == pytest.approx(np.arange(91) * 0.01)
    assert x[:, 1] == pytest.approx(tm.log.cn.q.waist.A, abs=1e-10)
    assert x[:, 35:39] == pytest.approx(np.zeros((91, 4)), abs=1e-11)
    assert x[-1, 39] >= 90 and x[-1, 40:43].sum() == 0


@compiler
@pytest.mark.parametrize("fixed", [False, True])
def test_weak_trajectory_vs_rk4(fixed):
    x, status, _ = tm.evolve(24, fixed, 0.2, end=2.5, tolerance=1e-8)
    y, ref, _ = tm.log.evolve(24, fixed, 0.2, end=2.5, refine=4)
    assert status == ref == 0 and x[-1, 42] == 0
    assert x[:, [1, 2, 3, 4, 6, 35]] == pytest.approx(
        y[:, [1, 2, 3, 4, 6, 35]], abs=1e-7, rel=0
    )
    assert max(abs(x[:, 9])) < 1e-8


@compiler
def test_event_and_error_retries():
    drive = tm.log.cn.q.amplitude(True, 1)
    x, status, _ = tm.evolve(24, True, drive, end=5.3, tolerance=1e-6)
    y, other, _ = tm.evolve(24, True, drive, end=5.3, tolerance=1e-6, bracket=1.0)
    assert status == other == 0
    assert min(x[:, 11]) > 0 and x[-1, 29] > 0
    assert x[-1, 40] > 0 and x[-1, 41] > x[-1, 42] > 0
    assert np.array_equal(x[:, 20], x[:, 42])
    assert x[-1, 43] < x[-1, 44] <= 0.01 + 1e-14
    assert 0 < x[-1, 45] <= 1
    assert 0 < x[-1, 46] <= 1e-6
    assert y[-1, 41] == 0 and y[-1, 46] > 1e-5
    assert x[:, 6] == pytest.approx(y[:, 6], abs=1e-10)
    assert 1e-9 < max(abs(x[:, 35] - y[:, 35])) < 0.001
    assert max(abs(x[:, 9])) / x[-1, 6] < 2e-5
    assert x[:, 9] == pytest.approx(x[:, 5] - x[:, 6] - x[:, 7], abs=1e-14)
    assert np.all(np.diff(x[:, 8]) >= 0)


@pytest.mark.parametrize("fixed", [False, True])
def test_linear_cap(fixed):
    n = 128
    omega, boundary = tm.linear_check(n, fixed)
    dz = tm.log.cn.q.waist.H / n
    assert 0.996 < boundary < 0.998
    assert 1.97 < omega * dz < 2.02
    assert tm.amplification(0.8 * dz * omega) > 1.004
    assert tm.amplification(0.4 * dz * omega) < 1


def test_gate_needs_both_observables_and_switch_check():
    coarse = {"relative_radial": 0.009, "min_r": 0.0008}
    fine = {"relative_radial": 0.008, "min_r": 0.0007}
    assert tm.passed(coarse, fine, fine)
    assert not tm.passed(fine, coarse, fine)
    assert not tm.passed(coarse, fine, {**fine, "min_r": 0.001})
    assert not tm.passed(coarse, fine, {**fine, "relative_radial": 0.01})


def test_archive():
    data = json.loads((tm.OUT / "temporal.json").read_text())
    traces = np.loadtxt(tm.OUT / "history.csv", delimiter=",", skiprows=1)
    assert len(data["runs"]) == len(list(tm.jobs()))
    for r in data["runs"]:
        assert r["stop"] == 0
        s = r["result"]
        assert s["end"] == pytest.approx(r["target"])
        assert s["max_ratio"] <= 1
        if r["cap_factor"] == 0.4:
            assert r["rest_mode"]["intervals_beyond"] == 0
        assert s["max_width"] <= r["bracket"]
        assert s["switches"] == s["updates"] > 0
        mean = r["waist"]["mean"]
        assert np.log2(np.divide(mean[:-1], mean[1:])) == pytest.approx(
            r["waist"]["slopes"]
        )
    for row in data["extension"]:
        assert row["pass"] == tm.passed(row["coarse"], row["fine"], row["event"])
    for row in data["windows"]:
        n = row["n"]
        assert row["pass"] == tm.passed(row["coarse"], row["fine"], row["event"])
        trace = traces[(traces[:, 0] == n) & (traces[:, 1] == (row["sector"] == "D"))]
        assert np.all(np.diff(trace[:, 3:], axis=0) >= 0)
        if trace[-1, 2] == row["end"]:
            for j, key in enumerate(("coarse", "fine", "event", "immediate")):
                assert trace[-1, 3 + 2 * j] == pytest.approx(
                    row[key]["relative_radial"], rel=1e-8
                )
                assert trace[-1, 4 + 2 * j] == pytest.approx(
                    row[key]["min_r"], rel=1e-8
                )


def test_interrupted_window_cannot_pass():
    x = np.zeros((530, len(tm.FIELDS)))
    x[:, 0] = np.arange(len(x)) * 0.01
    x[:, 35] = 1.0
    pairs = {key: (x, x) for key in ("coarse", "fine", "event")}
    row = tm.compare_window(64, False, 5.3, pairs)
    assert row["pass"] is None
    assert row["fine"]["end"] == pytest.approx(5.29)
