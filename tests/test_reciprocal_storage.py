"""Independent identities, controls and live regression for #406."""

import json
from copy import deepcopy
from dataclasses import asdict

import numpy as np
import pytest

from experiments.closure_ledger.antipodal_network import reciprocal_storage as model
from experiments.closure_ledger.antipodal_network.storage_diagnostics import (
    energy_margins,
    fraction,
)
from experiments.closure_ledger.antipodal_network.storage_probe import assess


def archive(name):
    return json.loads((model.OUT / (name + ".json")).read_text())


def test_reciprocity_and_conjugate_channels():
    d = model.Design()
    j, A, B, _ = model.basis(d)
    assert len(j) == len(set(j)) == 580
    for bank in (A, B):
        np.testing.assert_allclose(bank @ bank.T, np.eye(len(bank)), atol=1e-14)
    reverse = np.argsort(j)[np.searchsorted(np.sort(j), -j)]
    np.testing.assert_array_equal(A[:, reverse], A[[1, 0, 3, 2]])
    np.testing.assert_array_equal(B[:, reverse], B)
    for matrix in (d.receiver(), d.reflector()):
        np.testing.assert_array_equal(matrix, matrix.T)
    assert np.linalg.eigvalsh(d.receiver()).min() > 0
    assert np.linalg.eigvalsh(d.reflector()).min() < 0


def test_balance_and_discharge_bounds():
    data = archive("returns")
    assert set(data) == {"0.802", "0.8015", "0.8025"}
    for case in data.values():
        row = case["orbit"]
        assert assess(case["runs"]) == case["assessment"]
        assert all(case["assessment"][key] for key in ("joint", "dwell", "numerical"))
        assert [r["steps"] for r in case["runs"]] == [16384, 32768]
        for r in case["runs"]:
            assert r["design"] == asdict(model.Design())
            k = row["launch"][1]
            assert r["joint"] == model.gate(r["reunion"])
            assert r["after"]["eta"] - r["reunion"]["eta"] == pytest.approx(0.05)
            assert r["dwell_min"] <= min(r["after"]["stored"], r["reunion"]["stored"])
            for v in (r["reunion"], r["after"]):
                assert v["stored"] == pytest.approx(v["internal"] + v["bright"])
                assert sum(
                    v[name]
                    for name in ("source", "hard", "backward", "forward", "stored")
                ) == pytest.approx(1, abs=1e-9)
                assert v["A_ratio"] == pytest.approx(v["A_kick"] / (model.wave.K + k))
                assert v["catch_ratio"] == pytest.approx(-v["catch_kick"] / k)
            assert r["reunion"]["separation"] == pytest.approx(2 * np.pi)
            x = r["crossings"]
            assert x["source0.1"] - x["source0.9"] > 30 * row["direct_window"]
            assert x["stored0.9"] < r["reunion"]["eta"]


@pytest.mark.parametrize(
    "key,value", [("A_ratio", 0.949), ("catch_ratio", 1.051), ("stored", 0.899)]
)
def test_reject_failed_observable(key, value):
    pair = deepcopy(archive("returns")["0.802"]["runs"])
    pair[-1]["reunion"][key] = value
    assert not assess(pair)["joint"]
    assert not assess(pair)["numerical"]


def test_controls_and_replay_of_402():
    controls = archive("controls")
    for key in ("A_off", "catch_off"):
        assert controls[key]["reunion"]["stored"] == 0
    assert controls["mix_off"]["reunion"]["internal"] == 0
    assert controls["mix_off"]["reunion"]["stored"] < 0.06
    assert controls["original_widths"]["reunion"]["stored"] < 0.05
    assert controls["soft_width_2"]["reunion"]["stored"] < 0.9
    assert controls["internal"]["reunion"]["internal"] > 0.95
    assert controls["internal_mix_off"]["reunion"]["stored"] < 0.17
    array = archive("array")
    original = json.loads((model.pm.OUT / "result.json").read_text())
    prior = next(
        r
        for r in original
        if r["orbit"] == "0.802"
        and r["profile"] == "array"
        and r["steps"] == 32768
        and r["mode"] == "on"
    )
    assert array[0]["reunion"] == pytest.approx(prior["reunion"], abs=1e-9)
    assert max(case["reunion"]["stored"] for case in array) < 0.03


def test_domain_of_energy_bound_and_finite_aperture():
    for case in archive("returns").values():
        r = case["orbit"]
        assert 0.936 <= r["launch"][2] <= 0.938
        turn = model.cycle.expansion(r["launch"], r["d"], r["birth"])[-1].at(np.pi)
        assert np.hypot(turn.a.p, 2) + np.hypot(turn.b.p, 2) < 5.10
        assert case["runs"][-1]["after"]["eta"] < 5.29
    assert min(energy_margins()) > 0
    j, _, B, _ = model.basis(model.Design())
    x, w = np.polynomial.legendre.leggauss(96)
    area = 0.08 * (w @ abs(np.exp(0.08j * np.outer(x, j)) @ B[1]) ** 2) / (2 * np.pi)
    assert fraction(j, B[1]) == pytest.approx(area, abs=1e-12)
    assert 0.08 < area < 0.09


def test_full_live_run_and_independent_ode():
    fine = archive("returns")["0.802"]["runs"][-1]
    live = model.evolve(model.orbit(0.802), steps=16384)
    report = assess([live, fine])
    assert report["numerical"] and live["joint"]
    assert live["dwell_min"] > 0.96
    ref = archive("reference")
    assert ref["action_error"] < 1e-8 and ref["momentum_error"] < 1e-10
    for key, value in ref["values"].items():
        assert fine["reunion"][key] == pytest.approx(value, abs=8e-5)
        assert live["reunion"][key] == pytest.approx(value, abs=0.001)
        assert archive("controls")["wider_grid"]["reunion"][key] == pytest.approx(
            fine["reunion"][key], abs=1e-8
        )
