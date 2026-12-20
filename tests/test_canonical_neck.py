"""Validate canonical propagation, between-node checks and the work ledger."""

import itertools
import json
import shutil

import numpy as np
import pytest

from experiments.closure_ledger.antipodal_network import canonical_neck as cn

compiler = pytest.mark.skipif(
    shutil.which("g++") is None, reason="neck solver needs g++"
)


@compiler
@pytest.mark.parametrize("fixed", [False, True])
def test_weak_control(fixed):
    r, code, _ = cn.evolve(32, fixed, 0.2, 3, refine=2, end=3)
    old, status, _ = cn.q.evolve(32, fixed, 0.2, 3, root=True, refine=2, end=3)
    assert code == status == 0
    assert r[:, [2, 3, 4, 6]] == pytest.approx(old[:, [5, 6, 8, 13]], abs=4e-9)
    assert max(abs(r[:, 9])) < 1e-8
    assert min(r[:, 11]) > 0.8
    assert r[-1, 20] == 0
    assert max(abs(r[:, 24] - r[:, 25])) < 1e-9


@compiler
def test_rest_and_domain():
    r, code, _ = cn.evolve(16, False, 0, end=1)
    assert code == 0
    assert r[:, 1] == pytest.approx(cn.q.waist.A, abs=1e-12)
    assert np.max(np.abs(r[:, 5:10])) < 1e-12
    assert min(r[:, 11]) == pytest.approx(1)
    for kw in ({"modes": 1}, {"depth": -1}, {"audit": 3}, {"panels": 5}, {"refine": 0}):
        with pytest.raises(ValueError):
            cn.evolve(16, True, 0.1, **kw)


def test_fixed_grid_failure_and_adaptive_recovery():
    report = json.loads((cn.OUT / "momentum.json").read_text())
    assert len(report["primary"]) == len(list(cn.jobs()))
    for key in ("primary", "time_controls", "short_checks"):
        for row in report[key]:
            assert row["gap"] > 0 and row["residual"] <= 2e-8
            zones = row["peak_zone_fractions"]
            assert all(a >= b > 0 for a, b in itertools.pairwise(zones))
            assert abs(row["jump_over_work"]) <= row["variation_over_work"] + 1e-13
    for row in report["time_controls"]:
        if row["depth"] == 0:
            assert row["stop"] == "angular" and row["failed_node"] == 0
            assert row["failed_time"] == pytest.approx(16.855, abs=0.001)
            assert row["failed_gap"] < 0
        else:
            assert row["end"] == 25 and row["max_panels"] == 160
            assert row["dual_calls"] > 0
            assert row["balance_over_work"] < 0.005
            assert row["angular_discrepancy_over_work"] > 0.07


@pytest.mark.parametrize("sector", ["N", "D"])
def test_work_and_angular_ledger(sector):
    r = np.loadtxt(cn.OUT / f"{sector}.csv", delimiter=",")
    assert r.shape[1] == len(cn.FIELDS) and r[-1, 0] == 25
    assert r[:, 5] - r[:, 6] - r[:, 7] == pytest.approx(r[:, 9], abs=2e-11)
    assert np.all(np.diff(r[:, 19:21], axis=0) >= 0)
    assert np.all(r[:, 10] >= r[:, 11])
    assert np.all(np.diff(r[:, 15:19], axis=1) <= 1e-12)
    assert max(abs(r[:, 24] - r[:, 25])) > 0.07 * r[-1, 6]


@pytest.mark.parametrize("sector", ["N", "D"])
def test_resolve_angular_layer(sector):
    from experiments.closure_ledger.antipodal_network import canonical_layer as layer

    data = json.loads((cn.OUT / "layers.json").read_text())
    rows = sorted((r for r in data if r["sector"] == sector), key=lambda r: r["n"])
    assert [r["n"] for r in rows] == [64, 128, 256]
    for row in rows:
        sol = row["solve"]
        assert sol["gap"] < np.finfo(float).eps
        assert sol["original_residual"] < 2e-8
        assert sol["residual"] < 1e-9 and row["direct"]["residual"] < 1e-9
        assert sol["log_gap"] == pytest.approx(row["check"]["log_gap"], abs=1e-7)
        assert sol["reconstructed_excess"] == pytest.approx(
            row["direct"]["excess"], abs=1e-10
        )
        assert sol["reintegrated_excess"] < 0.4 * sol["discrete_excess"]
        assert sol["reconstructed_excess"] == pytest.approx(
            sol["discrete_excess"], rel=0.00003
        )
    # Replay the most ill-conditioned solve on a third rule.
    check = layer.reconstruct(rows[-1], order=18, extent=260, degree=40)
    assert check["log_gap"] == pytest.approx(rows[-1]["solve"]["log_gap"], abs=1e-6)


@compiler
def test_live_refinement_and_dual_restart():
    r, code, _ = cn.evolve(32, False, cn.q.amplitude(False, 1), end=5.3)
    assert code == 0 and r[-1, 19] == 160
    assert r[-1, 20] > 0 and r[-1, 28] > 0
    assert 0 < r[-1, 11] < 1e-4
    assert r[-1, 21] < 2e-8
    assert max(abs(r[:, 9])) < 0.002 * r[-1, 6]
    assert r[-1, 8] >= abs(r[-1, 7]) > 0
