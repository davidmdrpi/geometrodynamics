"""Checks independent of the returning-wave fit, plus the registered decision rule."""

import json
import math
from pathlib import Path

import numpy as np
import pytest
from scipy.linalg import expm

from experiments.closure_ledger import phase_width_probe as probe
from geometrodynamics.waves import neck_launch as neck
from geometrodynamics.waves.phase_width import measure, phase_blocks, projected_widths, widths


@pytest.mark.parametrize("bad", [np.eye(3), np.eye(2, 4), np.eye(2) * 1j,
                                 np.empty((0, 0)), np.full((2, 2), np.nan)])
def test_invalid_canonical_map(bad):
    with pytest.raises(ValueError):
        measure(bad)


def test_passive_complex_mixing_is_area_transfer():
    u = np.array([[1, 1j], [1j, 1]]) / math.sqrt(2)
    s = np.block([[u.real, -u.imag], [u.imag, u.real]])
    np.testing.assert_allclose(widths(phase_blocks(s)) ** 2, np.abs(u) ** 2, atol=1e-14)
    assert measure(s)["B"] == 0
    assert abs(measure(s)["X"]) < 1e-14


def test_points_segments_and_reversed_orientation():
    assert widths(np.zeros((2, 2))) == 0
    assert widths(np.diag([3., 0.])) == pytest.approx(6 / math.pi)
    # Reflection preserves unsigned area. The signed formula must see the reversal.
    reflection = measure(np.diag([1., -1.]))
    assert reflection["X"] == pytest.approx(2)
    assert reflection["B"] == 1
    assert reflection["max_column_defect"] == 2


def test_one_mode_squeeze_and_weak_mixing_limit():
    for r in (0.002, 0.2, 1.2):
        m = measure(np.diag(np.exp([r, -r])), directions=512)
        assert m["B"] == pytest.approx(math.sinh(r) ** 2)
        assert 1.5 < m["X"] / m["B"] < 2
        assert m["projected_X"] == pytest.approx(m["X"], abs=1e-12)
        if r < 0.01:
            assert m["X"] / m["B"] == pytest.approx(1.5, abs=1e-6)


def test_general_canonical_map_against_independent_real_norm():
    h = np.random.default_rng(418).normal(size=(10, 10))
    j = np.kron([[0, 1], [-1, 0]], np.eye(5))
    s = expm(j @ (h + h.T) * 0.1)
    m = measure(s)
    assert m["max_column_defect"] < 1e-13
    assert m["max_bound_violation"] < 1e-13
    assert m["B"] == pytest.approx((np.sum(s ** 2) - 10) / 4)
    assert m["X"] == pytest.approx(np.sum(widths(phase_blocks(s)) ** 2) - 5)
    with pytest.raises(ValueError):
        projected_widths(phase_blocks(s), 0)


def test_multiplier_preserves_switch_and_changes_map():
    def matrix(value):
        return neck.pulsed_contacts(np.array([2.5, 4.5]), np.array([1., -2.]),
                                    0.02, counterterm=value, steps=4)[0]
    np.testing.assert_array_equal(matrix(True), matrix(1.0))
    np.testing.assert_array_equal(matrix(False), matrix(0.0))
    assert not np.allclose(matrix(probe.FROZEN), matrix(1.0))
    for bad in (-1, math.nan, math.inf):
        with pytest.raises(ValueError):
            matrix(bad)


def test_archived_decisions_and_gate_priority():
    archive = Path(probe.__file__).parent / "runs/20261222T192845Z_phase_width_probe/probe.json"
    data = json.loads(archive.read_text())
    points = data["held_out"]
    assert set(points) == {str(a) for a in probe.ANGLES}
    assert data["frozen_multiplier"] == probe.FROZEN
    for point in points.values():
        assert probe.evaluate(point["measurements"]) == point
    assert probe.verdict(points) == data["verdict_class"] == "ALL_REGISTERED_PREDICTIONS_PASSED"
    rows = points["0.12"]["measurements"]
    rows["frozen"]["E"] = rows["baseline"]["E"] + 1e-6
    points["0.12"] = probe.evaluate(rows)
    assert points["0.12"]["predictions"]["W3_width"]
    assert probe.verdict(points) == "REGISTERED_PREDICTION_FAILED"
    rows["early"]["symplectic"] = 1e-6
    points["0.12"] = probe.evaluate(rows)
    assert probe.verdict(points) == "UNRESOLVED_GATE_FAILURE"


def test_small_live_detector():
    row = probe.run(0.2, cutoff=1, steps=10, directions=256)
    assert row["pairs"] > 2
    assert row["symplectic"] < 1e-9
    assert row["max_bound_violation"] < 1e-10
    assert abs(row["projected_X"] - row["X"]) < 1e-7
