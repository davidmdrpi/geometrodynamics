"""Fixed-force tests. The real contact has no action conservation symmetry."""

import itertools
import json

import numpy as np
import pytest

from experiments.closure_ledger.antipodal_network import rim_force as r
from experiments.closure_ledger.antipodal_network.reciprocal_storage import (
    evolve,
    gate,
    orbit,
)


def read(name):
    return json.loads((r.OUT / (name + ".json")).read_text())


def measures(case):
    v = case["reunion"]
    return np.array([v["stored"], v["A_ratio"], v["catch_ratio"], case["dwell"]])


def test_rim_sum_rule_and_cutoff_independence():
    d = r.h.balanced()
    np.testing.assert_allclose(r.transfer(0), r.green(), atol=1e-12, rtol=0)
    for static in (False, True):
        b, k = r.calibration(static)
        total = b * k**2 * r.green()
        first = r.force(1, static=static)
        if static:
            assert total.sum() == pytest.approx(
                d.catch**2 * np.linalg.inv(d.receiver())[0, 0]
            )
        else:
            assert np.linalg.norm(first.g) == pytest.approx(4, abs=1e-6)
        previous = np.zeros(2)
        for n in (1, 4, 16, 64, 128):
            rim = r.force(n, static=static)
            np.testing.assert_allclose(first.g, rim.g[:2], atol=2e-7)
            current = r.compliance(rim)
            assert np.all(previous < current) and np.all(current < total)
            previous = current
        assert previous.sum() / total.sum() > 0.998
    assert min(r.energy_margins()) > 0 and r.energy_margins()[-1] > 41


def test_dynamic_boundary_response():
    nu, u = r.spectrum(128, 4096)
    for s in (0.0, 1.0, 4.0, 16.0):
        direct = r.transfer(s)
        modal = (u**2 / (nu**2 + s * s)).reshape(-1, 2).sum(axis=0)
        assert np.all(direct > modal)
        assert np.max(direct - modal) < 0.001
        # Static tail subtraction is valid here on the positive Laplace axis.
        corrected = (
            modal
            + r.green()
            - r.compliance(r.force(128, 4096))
            / (r.calibration()[0] * r.calibration()[1] ** 2)
        )
        np.testing.assert_allclose(corrected, direct, rtol=0, atol=6e-7)


def test_cutoff_refinement_and_both_resonances():
    data = read("primary")
    assert [row["count"] for row in data[:7]] == [1, 2, 4, 8, 16, 32, 64]
    for a, b in itertools.pairwise(data[6:]):
        assert np.max(abs(measures(a) - measures(b))) < 0.005
    fine = data[-1]
    assert fine["count"] == 128 and fine["steps"] == 65536
    assert fine["joint"] and fine["dwell"] > 0.92
    v = fine["reunion"]
    assert min(v["low"], v["high"]) > 0.38
    assert 0 < v["overtones"] < 0.003
    assert all(x["joint"] == (x["speed"] == 0.808) for x in read("speeds"))
    assert [x["joint"] for x in read("controls")] == [False] * 3 + [True] * 3 + [
        False
    ] * 3


def test_recoil_and_work_ledgers():
    for archive in ("primary", "controls", "speeds", "phases", "refine", "quadrature"):
        for case in read(archive):
            v = case["reunion"]
            assert gate(v) == case["joint"]
            assert v["separation"] == pytest.approx(2 * np.pi)
            assert case["end"] - v["eta"] == pytest.approx(0.05)
            assert v["stored"] == pytest.approx(v["low"] + v["high"] + v["overtones"])
            total = sum(
                v[key] for key in ("source", "stored", "forward", "backward", "hard")
            )
            assert total == pytest.approx(v["action"], abs=1e-11)
            action, momentum, energy = case["errors"]
            assert momentum < 1e-8 and energy < 2e-5
            if not case["real_force"]:
                assert action < 1e-8
            else:
                assert action > 0.1


def test_independent_forces_and_phase_dependence():
    for record in read("independent"):
        real = record["real_force"]
        assert record["momentum_error"] < 1e-8
        if not real:
            assert record["action_error"] < 1e-8
        base = read("refine")[0] if real else read("primary")[7]
        for key, value in record["values"].items():
            assert base["reunion"][key] == pytest.approx(
                value, abs=0.0006 if real else 0.00002
            )
    phase = read("phases")
    assert len(phase) == 8
    assert sum(x["joint"] for x in phase) == 3
    assert min(x["reunion"]["action"] for x in phase) > 1.02
    a, b = read("quadrature")
    assert max(abs(measures(a) - measures(b))) < 0.005
    assert b["joint"] and b["dwell"] > 0.95


def test_projected_rim_against_rotated_bright_basis():
    from dataclasses import replace

    row = orbit(0.802)
    rim = r.force(4)
    d = r.h.balanced()
    direct = evolve(row, d, 4096, rim=rim, source_phase=0.43)
    rotated = evolve(
        row,
        replace(d, catch=np.linalg.norm(rim.g)),
        4096,
        receiver=r.h.many_lines(rim.omega, rim.g),
    )
    for key in ("stored", "bright", "internal", "A_ratio", "catch_ratio"):
        assert direct["reunion"][key] == pytest.approx(
            rotated["reunion"][key], abs=1e-9
        )


def test_live_real_contact():
    result = evolve(
        orbit(0.802), r.h.balanced(), 16384, rim=r.force(64, real_force=True)
    )
    base = read("controls")[0]
    assert not result["joint"]
    assert result["reunion"] == pytest.approx(base["reunion"], abs=2e-6)
    assert result["errors"][2] < 2e-5
