"""Mechanical passivity, spectral thresholds and transfer including the extra mass."""

import json

import numpy as np
import pytest

from experiments.closure_ledger.antipodal_network import passive_converter as pc
from experiments.closure_ledger.antipodal_network import passive_spectrum as ps
from experiments.closure_ledger.antipodal_network.reciprocal_storage import (
    Resonator,
    basis,
)


def read(name):
    return json.loads((pc.OUT / (name + ".json")).read_text())


def test_realization_and_dispersion():
    d, _ = pc.launch.setup()
    eig, U = np.linalg.eigh(d.reflector())
    for ratio in (np.sqrt(2), 2, 3, 4):
        r = pc.spring(d, ratio)
        np.testing.assert_allclose(r.response(pc.CARRIER), d.reflector(), atol=1e-11)
        K = r.potential()
        K[2, 2] += r.omega / 2
        assert np.linalg.eigvalsh(K)[0] >= -1e-11
        # Logarithmic frequency derivative of the negative eigenresponse.
        h = 1e-5
        diff = r.response(pc.CARRIER * (1 + h)) - r.response(pc.CARRIER * (1 - h))
        slope = U[:, 0] @ diff @ U[:, 0] / (2 * h)
        assert slope == pytest.approx(2 * eig[0] * ratio**2 / (ratio**2 - 1), rel=1e-7)
        assert slope < 2 * eig[0]
    with pytest.raises(ValueError):
        Resonator(1.0, np.eye(2), np.ones(2))
    with pytest.raises(ValueError):
        pc.spring(d, 1.0)


def test_speed_thresholds_and_gyroscopic_gap():
    d, _ = pc.launch.setup()
    s = read("spectrum")
    assert ps.energy_limit(d) == pytest.approx(s["energy_limit"], abs=1e-12)
    assert 0.90666 < s["energy_limit"] < 0.90667
    v = s["gap_limit"]
    assert 0.9329 < v < 0.9330
    assert ps.gap_margin(d, v - 1e-4)[0] > 0 > ps.gap_margin(d, v + 1e-4)[0]
    assert s["threshold_checks"][1]["growth"] < 1e-7
    assert s["threshold_checks"][2]["growth"] > 1
    for case in ("static", "spring"):
        assert all(
            row["growth"] < 1e-7 and row["energy_floor"] > 0
            for row in s[case]["spectra"]
        )
    assert ps.spectrum(d, 0.954082)["growth"] == pytest.approx(22.00124745, abs=1e-6)
    r = pc.spring(d)
    H, L = ps.matrices(d, -0.991, r)
    assert H.shape == (806, 806)
    np.linalg.cholesky(H)
    np.testing.assert_allclose(H @ L, L.T @ H, atol=1e-8)
    actual = ps.packet(d, r)
    assert actual["relative_error"] < 1e-10
    assert actual["backward_action"] == pytest.approx(
        s["spring"]["packet"]["backward_action"], abs=1e-9
    )


def test_lab_energy_margins():
    d, rim = pc.launch.setup()
    j, _, B, _ = basis(d)
    cost = 1 / ((B**2) @ (1 / abs(j)))
    r = 0.03738
    c = (rim.g**2 / rim.omega).sum()
    assert cost[1] - 4 * c / r > 42
    for speed in (0.796, 0.802, 0.808):
        row = pc.orbit(speed)
        m = row["launch"][2]
        a = pc.launch.cycle.scale(5.29)
        assert a * a * m / np.hypot(5.11, a * m) > r
        assert (
            cost[0] - 4 * d.source**2 / (r * pc.launch.transport(row)["hard_line"])
            > 637
        )
        turn = pc.launch.cycle.expansion(row["launch"], row["d"], row["birth"])[-1].at(
            np.pi
        )
        assert np.hypot(turn.a.p, 2) + np.hypot(turn.b.p, 2) < 5.10


def check_share(c):
    v = c["reunion"]
    total = sum(
        v[k] for k in ("source", "hard", "forward", "backward", "stored")
    ) + v.get("auxiliary", 0)
    assert v["action"] == pytest.approx(total, abs=1e-10)
    assert c["share"] == pytest.approx(v["stored"] / total, abs=1e-10)
    assert 0 <= c["minimum"] <= c["share"] <= 1
    assert c["pass"] == (
        c["minimum"] >= 0.9
        and 0.95 <= v["A_ratio"] <= 1.05
        and 0.95 <= v["catch_ratio"] <= 1.05
    )
    assert c["errors"][1] < 1e-8 and c["errors"][2] < 2e-5


def test_dynamic_handoff_and_independent_coordinates():
    for suffix in ("", "_high"):
        early = read("expansion" + suffix)
        r = early["runs"][-1]
        assert not r["screen"]
        assert r["gaps"]["other"] == pytest.approx(
            r["field"] + r["soft"] + r["auxiliary"]
        )
        assert pc.launch.distance(*early["runs"][-2:]) < 0.005
        assert r["errors"][1] < 1e-8 and r["errors"][2] < 2e-5
        late = read("sweep")[-1] if suffix else read("primary")
        ref = read("continuous" + suffix)
        assert ref["momentum_error"] < 1e-8
        for key, x in ref["values"].items():
            assert late["runs"][-1]["reunion"][key] == pytest.approx(x, abs=0.001)


def test_primary_controls_and_scan():
    for case in [
        read(n) for n in ("primary", "static", "speed_796", "speed_808")
    ] + read("sweep"):
        assert pc.launch.distance(*case["runs"][-2:]) < 0.005
        v = case["runs"][-1]
        check_share(v)
        assert not v["pass"]
    scan = read("phase_high")
    assert len(scan) == 8
    assert not any(case["pass"] for case in scan)
    assert scan[3]["minimum"] > 0.90 and scan[3]["reunion"]["catch_ratio"] < 0.95
    for i, case in enumerate(scan):
        assert case["phase"] == pytest.approx(i * np.pi / 8)
        check_share(case)


def test_live_primary_real_network():
    row = pc.orbit(0.802)
    case = pc.contraction(row, 32768)
    check_share(case)
    ref = read("primary")["runs"][0]
    assert case["reunion"] == pytest.approx(ref["reunion"], abs=2e-6)
    assert case["minimum"] == pytest.approx(ref["minimum"], abs=2e-6)
