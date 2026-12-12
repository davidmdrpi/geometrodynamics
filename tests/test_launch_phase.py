"""Launch-phase rules, the failed seam and storage under real interactions."""

import json

import numpy as np
import pytest

from experiments.closure_ledger.antipodal_network import launch_phase as p


def read(name):
    return json.loads((p.OUT / (name + ".json")).read_text())


def test_expansion_transport_is_conditional_and_does_not_read_the_return():
    row = p.orbit(0.802)
    initial = {k: row[k] for k in ("birth", "d", "launch")}
    a = p.transport(initial)
    assert a["source_phase"] == pytest.approx(1.91519881624, abs=2e-9)
    assert a["quadrature_delta"] < 1e-9
    for angle in (0.2, np.pi / 2, np.pi):
        b = p.transport(initial, angle)
        assert np.exp(1j * (b["source_phase"] - a["source_phase"])) == pytest.approx(
            np.exp(-1j * angle)
        )
    # Integrate along the conjugate free interval on B as a time-reversal check.
    caught = p.cycle.expansion(initial["launch"], initial["d"], initial["birth"])[-1]
    turn = caught.at(np.pi)
    stop = p.cycle.contracting(
        caught, initial["launch"][2], initial["d"], p.rim.h.wave.K
    )[0].b.t
    tau = p.quad(
        lambda t: p.cycle.scale(t) ** 2 / p.cycle.H(t, turn.b.p, 1), np.pi, stop
    )[0]
    assert tau == pytest.approx(a["tau"], abs=1e-11)


def check_gate(r):
    v = r["reunion"]
    total = sum(v[k] for k in ["source", "hard", "forward", "backward", "stored"])
    assert v["action"] == pytest.approx(total, abs=1e-10)
    assert r["share"] == pytest.approx(v["stored"] / total, abs=1e-10)
    assert 0 <= r["minimum"] <= r["share"] + 1e-12 <= 1 + 2e-12
    assert r["pass"] == (
        r["minimum"] >= 0.9
        and 0.95 <= v["A_ratio"] <= 1.05
        and 0.95 <= v["catch_ratio"] <= 1.05
    )
    assert r["errors"][1] < 1e-8 and r["errors"][2] < 2e-5


def test_rescore_replays_original_phase_trials():
    old = json.loads((p.rim.OUT / "phases.json").read_text())
    new = read("rescore")
    assert len(new) == len(old) == 8
    for a, b in zip(old, new, strict=True):
        assert b["reunion"] == pytest.approx(a["reunion"], abs=2e-8)
        assert b["old_minimum"] == pytest.approx(a["dwell"], abs=2e-8)
        check_gate(b)
    assert [i for i, row in enumerate(new) if row["pass"]] == [3, 4]
    assert new[2]["share"] > 0.9 > new[2]["minimum"]
    cases = read("real_scan")
    assert len(cases) == 8
    for c in cases:
        check_gate(c)


def test_launch_grid_and_independent_solution():
    cases = read("impulse")
    assert len(cases) == 8
    for case in cases:
        last = case["runs"][-1]
        assert p.distance(*case["runs"][-2:]) < 0.005
        assert last["phase"] == case["transport"]["source_phase"]
        assert case["transport"]["quadrature_delta"] < 1e-8
        check_gate(last)
    ref = read("continuous")["impulse"]
    assert ref["momentum_error"] < 1e-8
    primary = cases[0]
    assert primary["real"] and primary["birth_phase"] == 0
    assert not primary["runs"][-1]["pass"]
    for k, v in ref["values"].items():
        assert primary["runs"][-1]["reunion"][k] == pytest.approx(v, abs=0.001)


def test_forward_midpoint_and_diagnostic_restarts():
    early = read("expansion")
    assert len(early) == 4
    for e, restart in zip(early, read("restart"), strict=True):
        v = e["runs"][-1]
        assert (
            e["real"] == restart["real"] and e["birth_phase"] == restart["birth_phase"]
        )
        assert p.distance(*e["runs"][-2:]) < 0.005
        assert not v["screen"] and v["field"] > 0.4 and v["hard"] < 0.33
        assert v["errors"][1] < 1e-8 and v["errors"][2] < 2e-5
        assert v["source_phase"] == -v["hard_phase"]
        assert restart["runs"][-1]["phase"] == v["source_phase"]
        assert p.distance(*restart["runs"][-2:]) < 0.005
        check_gate(restart["runs"][-1])
    ref = read("continuous")["expansion"]
    v = early[0]["runs"][-1]
    for key in ("hard", "soft", "field", "p_A", "p_B"):
        assert v[key] == pytest.approx(ref[key], abs=1e-5)
    assert v["x_A"] - v["x_B"] == pytest.approx(ref["separation"], abs=1e-5)
    assert abs(v["hard_phase"] - ref["hard_phase"]) < 0.0011


def test_static_failure_exceeds_numerical_uncertainty():
    def ratio(name, steps, count):
        rows = json.loads((p.rim.OUT / (name + ".json")).read_text())
        return next(
            x["reunion"]["catch_ratio"]
            for x in rows
            if x["static"]
            and x["real_force"]
            and x["steps"] == steps
            and x["count"] == count
        )

    fine = ratio("refine", 65536, 128)
    est = abs(ratio("controls", 32768, 128) - fine) / 3
    delta = abs(ratio("refine", 65536, 64) - read("static")["values"]["catch_ratio"])
    assert max(est, delta) < 0.00027 and 0.95 - fine > 0.008


def test_live_real_expansion_and_impulse():
    row = p.orbit(0.802)
    early = p.forward(row, True, 0.0, 32768)
    for key in ("hard", "field", "mass", "soft", "source_phase"):
        assert early[key] == pytest.approx(
            read("expansion")[0]["runs"][0][key], abs=2e-7
        )
    late = p.contract(row, True, p.transport(row)["source_phase"], 32768)
    ref = read("impulse")[0]["runs"][0]
    assert late["reunion"] == pytest.approx(ref["reunion"], abs=2e-6)
    assert late["minimum"] == pytest.approx(ref["minimum"], abs=2e-6)


def test_converter_instability_and_port_controls():
    from experiments.closure_ledger.antipodal_network.launch_stability import (
        instability,
    )

    cases = read("isolate")
    assert len(cases) == 4
    for case in cases:
        assert case["errors"][1] < 1e-8 and case["errors"][2] < 2e-5
        if case["converter"]:
            assert case["minimum"] < 0.35
        else:
            assert case["minimum"] > 0.88
    data = read("replay")
    root = instability(data["v"])
    assert root["dense_difference"] < 1e-9 and root["det_residual"] < 1e-10
    assert root["max_growth"] == pytest.approx(data["growth"], abs=1e-8)
    assert 22 < root["growth"] < 22.01
    replay = data["replay"]
    assert replay["unstable_count"] == 1 and replay["condition"] < 3
    assert max(replay["without_fastest"]) < 0.02
    np.testing.assert_allclose(replay["frozen"], replay["coupled"], rtol=0.06)
    assert abs(np.diff(data["sample_times"])[0] - 0.05) < np.pi / 65536
