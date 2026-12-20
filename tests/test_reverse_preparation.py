"""Inverse data, continuity of phase conventions and actual preparation errors."""

import json

import numpy as np
import pytest

from experiments.closure_ledger.antipodal_network import projected_phase as projection
from experiments.closure_ledger.antipodal_network import reverse_preparation as rp


def load(name):
    return json.loads((rp.OUT / (name + ".json")).read_text())


def test_time_reversal_including_signed_modes_and_translation():
    rng = np.random.default_rng(412)
    j = np.array([2, 5, -2, -5])

    def z(n):
        return rng.normal(size=n) + 1j * rng.normal(size=n)

    s = rp.ArmState(rng.normal(size=2), rng.normal(size=2), z(9), z(4), z(2))
    t = rp.reverse(s, j)
    assert t.auxiliary == pytest.approx(s.auxiliary[::-1].conj())
    for a, b in zip(s.q, t.q, strict=True):
        # The translated real field and its spatial derivative are unchanged.
        for power in (0, 1):
            orig = ((1j * j) ** power * np.exp(1j * j * a)) @ s.field
            rev = ((1j * j) ** power * np.exp(1j * j * b)) @ t.field
            assert rev == pytest.approx(orig.conj())
    again = rp.reverse(t, j)
    assert np.exp(1j * again.q) == pytest.approx(np.exp(1j * s.q))
    for key in ("p", "bank", "auxiliary", "field"):
        assert getattr(again, key) == pytest.approx(getattr(s, key))


def test_live_full_reversal_at_reflected_time():
    row = rp.orbit(0.802)
    s = rp.inverse(row, 1.19, 8192)
    assert max(s["reversal"].values()) < 1e-7
    assert s["errors"][1] < 1e-9 and s["replay_errors"][1] < 1e-9
    assert s["omitted"] > 0.05


def test_projection_gives_closest_allowed_doublet():
    row = rp.orbit(0.802)
    radii = rp.magnitudes(row)
    for name in ("primary", "comparison"):
        r = load(name)[-1]
        assert r["steps"] == 65536
        assert max(r["reversal"].values()) < 1e-6
        assert r["errors"][2] < 2e-5 and r["replay_errors"][2] < 2e-5
        z = np.sqrt(r["fundamental"]) * np.exp(1j * np.array(r["pair"]))
        assert r["common"] == pytest.approx(np.angle(radii @ z))
        omitted = sum(
            r[key]
            for key in ("hard", "high_modes", "auxiliary", "hard_field", "soft_field")
        )
        assert omitted == pytest.approx(r["omitted"])
        dist = omitted + np.sum((abs(z) - radii) ** 2)
        assert dist == pytest.approx(r["distance_squared"])
        assert (
            dist < omitted + np.linalg.norm(z - radii * np.exp(1j * r["common"])) ** 2
        )
        assert load(name + "_pair")["phases"] == r["pair"]
        assert load(name + "_common")["phases"] == [r["common"]] * 2


def test_coupled_midpoint_refinement_and_traces():
    for label in (
        "primary_control",
        "primary_common",
        "primary_pair",
        "comparison_common",
        "comparison_pair",
    ):
        runs = load(label)["runs"]
        last = runs[-1]
        assert rp.launch.distance(*runs[-2:]) < 0.005
        assert last["errors"][1] < 1e-8 and last["errors"][2] < 2e-5
        assert not last["screen"]
        assert last["share"] == pytest.approx(
            last["hard"] / (last["hard"] + last["gaps"]["other"])
        )
        trace = np.loadtxt(rp.OUT / (label + ".csv"), delimiter=",", skiprows=1)
        np.testing.assert_allclose(
            trace[:, 1:-1].sum(axis=1), trace[:, -1], atol=2e-9, rtol=0
        )
        assert trace[-1, 0] == pytest.approx(np.pi)
        assert trace[-1, -2] / trace[-1, -1] == pytest.approx(last["share"])
    c = load("primary_pair")["runs"][-1]
    ref = load("continuous")
    for key in ("hard", "soft", "field", "auxiliary", "p_A", "p_B"):
        assert c[key] == pytest.approx(ref[key], abs=2e-5)
    assert abs(c["hard_phase"] - ref["hard_phase"]) < 0.002
    assert load("primary_control")["runs"][-1]["share"] < 0.16
    assert c["share"] > 0.80 and c["gaps"]["antipode"] < 0.005
    assert c["gaps"]["other"] > 0.20 and c["phase_gap"] > 1


def test_phase_agreement_does_not_imply_a_clean_midpoint():
    assert projection.extrapolate(np.pi - 0.03, -np.pi + 0.03) == pytest.approx(
        -np.pi + 0.05
    )
    for label in ("fixed_point", "fixed_tight"):
        point = load(label)
        assert point["phi"] == projection.CANDIDATE
        assert point["required"]["eta"] == pytest.approx(
            2 * np.pi - rp.orbit(0.802)["birth"]
        )
        assert point["required"]["omitted"] > 0.18
        r = point["forward"]
        assert np.angle(
            np.exp(-1j * (r["hard_phase"] + point["phi"]))
        ) == pytest.approx(point["mismatch"])
        assert abs(point["mismatch"]) < 0.0002
        assert r["soft"] + r["field"] + r["auxiliary"] > 0.20
        assert r["hard"] < 0.95


def test_survey_is_a_sign_period_with_refined_minima():
    scan = load("survey")
    assert [r["phase"] for r in scan] == pytest.approx(np.arange(16) * np.pi / 16)
    for key in ("omitted", "distance_squared"):
        case = min(scan, key=lambda r: r[key])
        refined = case["refined"]
        assert refined["phase"] == case["phase"] and refined["steps"] == 65536
        assert refined[key] > 0.005
