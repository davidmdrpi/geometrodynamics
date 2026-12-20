"""Exercise logarithmic reconstruction in the force loop and at saved momenta."""

import json
import shutil

import numpy as np
import pytest

from experiments.closure_ledger.antipodal_network import log_neck as log
from experiments.closure_ledger.antipodal_network import log_traction

compiler = pytest.mark.skipif(
    shutil.which("g++") is None, reason="neck solver needs g++"
)


def test_domain():
    for opts in (
        {"promotion": 1},
        {"order": -1},
        {"order": 2},
        {"cut": 0},
        {"depth": 0},
    ):
        with pytest.raises(ValueError):
            log.evolve(32, False, 0.1, **opts)


@compiler
@pytest.mark.parametrize("fixed", [False, True])
def test_weak_limit(fixed):
    rows, code, _ = log.evolve(32, fixed, 0.2, end=3)
    control, status, _ = log.cn.evolve(32, fixed, 0.2, end=3)
    assert code == status == 0
    assert rows[-1, 29] == 0
    assert rows[:, :29] == pytest.approx(control, abs=1e-12)
    assert max(abs(rows[:, 9])) < 1e-7


@compiler
@pytest.mark.parametrize("fixed", [False, True])
def test_feedback(fixed):
    drive = log.cn.q.amplitude(fixed, 1)
    rows, code, _ = log.evolve(32, fixed, drive, end=5.3)
    control, status, _ = log.evolve(32, fixed, drive, end=5.3, order=0)
    assert code == status == 0
    assert rows.shape == (531, len(log.FIELDS))
    assert rows[-1, 29] > 500 and rows[-1, 30] < -20
    assert rows[-1, 31] < 2e-9 and max(rows[:, 32]) < 1e-8
    assert min(rows[:, 11]) > 0
    assert max(abs(rows[:, 9])) / rows[-1, 6] < 0.002
    # A diagnostic-only patch would leave both position and impulse unchanged.
    first = np.flatnonzero(rows[:, 29])[0]
    assert rows[:first, :5] == pytest.approx(control[:first, :5], abs=1e-13)
    assert 1e-7 < max(abs(rows[:, 1] - control[:, 1])) < 1e-4
    assert max(abs(rows[:, 35] - control[:, 35])) > 1e-9
    assert max(abs(rows[:, 35])) > 0.01
    assert rows[0, 35:39] == pytest.approx(np.zeros(4))


@compiler
def test_traction_at_fixed_momentum():
    records = json.loads((log.cn.OUT / "layers.json").read_text())
    assert len(records) == 6
    for record in records:
        ref = record["solve"]
        coarse, live, fine = log_traction.compare(record)["rules"]
        assert abs(live["log_gap"] - ref["log_gap"]) < 5e-6
        assert live["excess"] == pytest.approx(
            ref["reconstructed_excess"], rel=5e-9, abs=0
        )
        assert coarse["relative_error"] < 1.1e-4
        assert live["relative_error"] < 2e-8
        assert fine["relative_error"] < 6e-9


def test_singular_traction_identity():
    x = np.array([0.43, -0.27])
    y = np.array([-0.15, 0.31])
    g = np.eye(2) + np.outer(x, x) + np.outer(y, y)
    inv = np.linalg.inv(g)
    v = np.array([0.2, 1.0])
    v *= np.sqrt((1 - 1e-6) / (v @ inv @ v))
    metric = g - np.outer(v, v)
    root = np.sqrt(np.linalg.det(metric))
    momentum = np.linalg.det(g) * inv @ v / root
    for grad in (x, y):
        flux = -root * np.linalg.solve(metric, grad)
        split = -root * inv @ grad - (v @ inv @ grad) * momentum
        assert flux == pytest.approx(split, rel=1e-10)


def test_archive():
    data = json.loads((log.OUT / "evolution.json").read_text())
    assert len(data) == len(list(log.jobs()))
    for row in data:
        assert row["stop"] == 0
        early = row["early"]
        whole = row.get("whole", row.get("through_8", early))
        assert whole["end"] == pytest.approx(row["target"])
        assert whole["minimum_radius"] > 0.6
        if not row["order"]:
            assert whole["calls"] == 0
            continue
        assert whole["calls"] > 0 and whole["log_residual"] < 2e-9
        assert all(np.diff(early["waist_at_peak"]) <= 0)
        if row["promotion"] == 0.6:
            assert early["angular_check"] < 0.0003
            assert (
                early["peak_site"] == 0
                if row["sector"] == "N"
                else 0.14 < early["peak_site"] < 0.2
            )
        if row["order"] == 16:
            assert early["standard"]["relative_radial"] < 1e-7


def test_waist_traces_match_time_means():
    data = json.loads((log.OUT / "evolution.json").read_text())
    traces = np.loadtxt(log.OUT / "peaks.csv", delimiter=",", skiprows=1)
    assert traces.shape == (6 * 131, 12)
    for row in data:
        if row["promotion"] != 0.6 or row["refine"] != 1:
            continue
        a = traces[
            (traces[:, 0] == row["n"]) & (traces[:, 1] == (row["sector"] == "D"))
        ]
        assert a[:, 2] == pytest.approx(np.arange(400, 531) / 100)
        zones = a[:, 6:10] / a[:, [-1]]
        mean = (zones[1:] + zones[:-1]).mean(axis=0) / 2
        early = row["early"]
        assert mean == pytest.approx(early["mean_waist"], rel=1e-9)
        assert np.log2(mean[:-1] / mean[1:]) == pytest.approx(
            early["waist_slopes"], rel=1e-9
        )
        peak = a[np.argmax(a[:, 4])]
        assert peak[4] / peak[-1] == pytest.approx(early["peak_share"], rel=1e-9)
        assert peak[5] == pytest.approx(early["peak_site"])
