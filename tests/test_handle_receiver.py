"""Independent numerical and physical checks for the handle projection."""

import json
from dataclasses import asdict

import numpy as np
import pytest

from experiments.closure_ledger.antipodal_network import handle_receiver as h
from experiments.closure_ledger.antipodal_network.handle_pair_probe import outside
from experiments.closure_ledger.antipodal_network.handle_receiver_probe import (
    local,
    summarize,
)
from experiments.closure_ledger.antipodal_network.reciprocal_storage import (
    basis,
    evolve,
)
from experiments.closure_ledger.antipodal_network.storage_probe import assess


def read(name):
    return json.loads((h.OUT / (name + ".json")).read_text())


def test_handle_geometry_and_shooting():
    a, scale, w, u = h.geometry()
    assert w[1] / w[0] == pytest.approx(3, abs=5e-8)
    assert w.mean() == pytest.approx(h.soft_line(h.orbit(0.802)))
    assert scale == pytest.approx(read("geometry")["scale"])
    for angle in (a, 1.0):
        f, p = h.modes(angle)
        shoot = np.array([h.shoot(angle, bc) for bc in (False, True)])
        np.testing.assert_allclose(shoot.T, [f, p], atol=1e-7, rtol=0)
        m = h.matrix(f, p)
        np.testing.assert_allclose(np.linalg.eigvalsh(m), f)
        assert m[0, 0] == pytest.approx(f @ (p**2) / (p @ p))
    base = h.design(h.matrix(w, u))
    assert read("geometry")["runs"][-1]["design"] == pytest.approx(asdict(base))
    assert read("geometry")["assessment"]["joint"]
    for k in ("torus", "displacement", "1.5", "2", "4", "8"):
        assert not read("geometry")["cases"][k]["summary"]["joint"]


def test_apertures_and_orthogonal_projections():
    j = np.arange(87, 136)
    assert 0.89 < h.ceiling(np.r_[j, -j]) < 0.9
    assert 0.87 < h.ceiling(j) < 0.88
    d = h.balanced()
    assert min(local(d)) > 0.93
    assert local(d) == pytest.approx(read("balanced")["local"])
    j, A, B, _ = basis(d)
    for rows in (A, B):
        np.testing.assert_allclose(rows @ rows.T, np.eye(len(rows)), atol=2e-14)
    for p in B:
        np.testing.assert_allclose(p[j > 0], p[j < 0])
    f, u = h.modes(1.0, count=8)
    m = h.many_lines(f, u)
    np.testing.assert_allclose(m, m.T, atol=1e-13)
    ev, v = np.linalg.eigh(m)
    np.testing.assert_allclose(ev, f)
    np.testing.assert_allclose(abs(v[0]), u / np.linalg.norm(u), atol=1e-12)


@pytest.mark.parametrize("delta", [0, 0.07, 0.21, 2 * np.pi - 0.06])
def test_backward_union_against_direct_quadrature(delta):
    rng = np.random.default_rng(406)
    back = rng.normal(size=161) + 1j * rng.normal(size=161)
    back /= np.linalg.norm(back)
    x, w = np.polynomial.legendre.leggauss(80)

    def area(a, b):
        t = (b + a) / 2 + x * (b - a) / 2
        y = np.exp(-1j * np.outer(t, np.arange(31, 192))) @ back
        return (b - a) * (w @ abs(y) ** 2) / (4 * np.pi)

    q = 0.7
    a, b = sorted([q, q + np.angle(np.exp(1j * delta))])
    union = (
        area(a - 0.08, b + 0.08)
        if b - a <= 0.16
        else area(a - 0.08, a + 0.08) + area(b - 0.08, b + 0.08)
    )
    assert outside(back, q + delta, q) == pytest.approx(
        (1 - union, area(q - 0.08, q + 0.08)), abs=1e-12
    )


@pytest.mark.parametrize("name", ["localized", "balanced"])
def test_frozen_returns_and_energy_domain(name):
    d = getattr(h, name)()
    cases = read(name)["speeds"]
    assert set(cases) == (
        {"0.802", "0.799", "0.812"}
        if name == "localized"
        else {"0.802", "0.799", "0.812", "0.796", "0.808"}
    )
    a = h.cycle.scale(5.29)
    rate = a * a * 0.93 / np.hypot(2.56, 0.93 * a)
    for speed, data in cases.items():
        row = data["orbit"]
        assert 0.93 <= row["launch"][2] <= 0.94
        turn = h.cycle.expansion(row["launch"], row["d"], row["birth"])[-1].at(np.pi)
        assert np.hypot(turn.a.p, 2) + np.hypot(turn.b.p, 2) < 5.1
        for des, case in (
            [(d, data)]
            if name == "balanced"
            else [(d, data["doublet"]), (h.lower_line(d), data["lower"])]
        ):
            pair = case["runs"]
            assert [r["steps"] for r in pair] == [16384, 32768]
            assert assess(pair) == case["assessment"]
            assert case["assessment"]["numerical"]
            assert (
                case["assessment"]["joint"]
                == case["assessment"]["dwell"]
                == (speed != "0.812")
            )
            assert summarize(pair[-1], row) == case["summary"]
            for r in pair:
                assert r["design"] == pytest.approx(asdict(des))
                assert r["after"]["eta"] < 5.29
                v = r["reunion"]
                assert v["separation"] == pytest.approx(2 * np.pi)
                assert v["A_ratio"] == pytest.approx(
                    v["A_kick"] / (h.wave.K + row["launch"][1])
                )
                assert v["catch_ratio"] == pytest.approx(
                    -v["catch_kick"] / row["launch"][1]
                )
            H = 904 + des.hard_shift - des.source**2 / (rate * 0.06 * 40960)
            S = 111 - des.soft_span - des.convert**2 / H
            assert des.soft_shift >= 0 and H > 830 and S > 30
            assert (
                rate * (des.bright - des.mix**2 / des.store) - des.catch**2 / S > 1.68
            )


def test_two_line_participation_and_live_replay():
    ref = read("balanced_reference")
    fine = read("balanced")["speeds"]["0.802"]["runs"][-1]
    live = evolve(h.orbit(0.802), h.balanced(), 16384)
    assert live["joint"] and assess([live, fine])["numerical"]
    assert min(ref["normal_action"]) > 0.46
    assert sum(ref["normal_action"]) == pytest.approx(ref["values"]["stored"])
    assert ref["action_error"] < 1e-8 and ref["momentum_error"] < 1e-9
    for key, val in ref["values"].items():
        assert fine["reunion"][key] == pytest.approx(val, abs=2e-5)
        assert live["reunion"][key] == pytest.approx(val, abs=2e-4)
    controls = read("balanced_controls")
    for label in ("lower", "upper", "mean", "mix_off", "full_lower", "full_upper"):
        assert controls[label]["reunion"]["stored"] < 0.85
    for key in ("stored", "A_ratio", "catch_ratio"):
        assert controls["larger_band"]["reunion"][key] == pytest.approx(
            fine["reunion"][key], abs=2e-6
        )
    trace = np.genfromtxt(h.OUT / "balanced.csv", delimiter=",", names=True)
    np.testing.assert_allclose(
        trace["stored"], trace["lower"] + trace["upper"], atol=2e-10
    )
    assert 0.15 < max(trace["outside"]) < 0.16
    assert max(trace["backward"]) > 0.94
    assert np.all(trace["outside"] + trace["near_B"] <= trace["backward"] + 1e-10)
