"""Both arms, complete signed modes and the separate source condition."""

import json
import shutil

import numpy as np
import pytest

from experiments.closure_ledger.antipodal_network import full_history as h
from experiments.closure_ledger.antipodal_network import history_shoot as shoot

compiler = pytest.mark.skipif(
    not shutil.which("g++"), reason="optional C++ search kernel"
)


def data(label="birth"):
    return h.load_field(h.OUT / (label + ".csv"))


@pytest.mark.parametrize("label", ["birth", "recoil"])
def test_birth_norm_null_ports_and_source_decomposition(label):
    y = data(label)
    s = h.state(y)
    d = h.budget(h.birth, s)
    assert len(s.field) == 804
    assert d["field"] == pytest.approx(y @ y)
    assert d["max_port"] < 1e-12
    assert d["soft"] == pytest.approx(1.0)
    assert d["hard"] == d["auxiliary"] == 0
    assert np.max(abs(s.bank[3:])) == 0
    assert np.max(abs(y @ shoot.F)) < 1e-12
    assert abs(d["momentum"]) < 1e-9
    assert h.source_test(s, h.reflect(s))["homogeneous_action"] == pytest.approx(
        np.sum(y[2 * h.m :] ** 2)
    )
    y[2 * h.m :] = 0
    odd = h.state(y)
    assert h.source_test(odd, h.reflect(odd))["homogeneous_action"] < 1e-25


def test_turnaround_never_projects_the_field():
    s = h.state(data())
    t = h.join(s)
    assert np.array_equal(t.field, s.field)
    assert np.max(abs(h.reflect(s).field - s.field)) > 0.001
    assert np.array_equal(t.bank, s.bank.conj())
    assert np.array_equal(t.p, -s.p)
    assert h.matching(s)["physical_q"] == pytest.approx(np.pi)


def test_complete_split_history():
    check = h.split(data("coarse"))
    assert max(check["turn_errors"].values()) < 1e-7
    assert max(check["terminal_errors"].values()) < 1e-7
    assert max(check["work_corrected_errors"]) < 2e-5


@compiler
def test_paired_search_map_and_recoil_against_original():
    y = data()
    n = 8192
    trace = []
    ref, _ = h.prep.integrate(h.row, n, expanding=True, initial=h.state(y), trace=trace)
    s, kick = shoot.run(h.start(y), n, impulse=True)
    mech, x, q, p, z = s
    assert mech == pytest.approx(np.r_[ref.q, ref.p], abs=1e-9)
    assert kick == pytest.approx(trace[-1]["catch_kick"], abs=1e-10)
    assert x == pytest.approx(ref.bank, abs=1e-8)
    left, right = h.pair(q, p)
    assert left == pytest.approx(ref.field[h.keep], abs=1e-9)
    assert right == pytest.approx(ref.field[h.other], abs=1e-9)
    assert np.array(h.pair(*z)) == pytest.approx(ref.auxiliary, abs=1e-9)


@compiler
def test_transpose_with_soft_impulse_and_port_constraints():
    rng = np.random.default_rng(804)
    y = data()
    n = 8192
    s = shoot.run(h.start(y), n)
    weights = rng.normal(size=2 * h.m + 6)
    weights[:-6] *= 0.1
    grad = shoot.jt(s, weights, n, 100)
    v = shoot.project(rng.normal(size=len(y)))
    v /= np.linalg.norm(v)
    eps = 2e-6
    diff = (shoot.with_recoil(y + eps * v, n) - shoot.with_recoil(y - eps * v, n)) / (
        2 * eps
    )
    assert grad @ v == pytest.approx(np.r_[weights, 1.0] @ diff, rel=2e-3, abs=1e-5)


@compiler
@pytest.mark.parametrize("label", ["birth", "recoil"])
def test_extrapolated_residual_and_removing_free_field(label):
    y = data(label)
    z = shoot.extrapolate(y, 65536, shoot.with_recoil)
    assert np.linalg.norm(z[:-1]) < 1e-6
    if label == "birth":
        assert z[-1] > 0.01
    else:
        assert abs(z[-1]) < 1e-6
    y[2 * h.m :] = 0
    assert np.linalg.norm(shoot.extrapolate(y, 16384)[:-6]) > 0.01


def test_independent_replays_separate_matching_from_cleanliness_and_recoil():
    checks = json.loads((h.OUT / "checks.json").read_text())
    for label, case in [("birth", checks), ("recoil", checks["recoil_constrained"])]:
        fine = case["1e-13"]
        assert fine["matching_pass"] and not fine["clean_pass"]
        assert fine["recoil_pass"] == (label == "recoil")
        assert max(fine["mirror_errors"].values()) < 1e-6
        assert fine["max_energy_error"] < 1e-8 and fine["max_abs_momentum"] < 1e-8
        assert fine["homogeneous_action"] > 0.1
        assert fine["turn"]["hard_share"] < 0.9
        assert fine["birth"]["field"] == pytest.approx(data(label) @ data(label))
        assert abs(fine["B_soft_ratio"] - case["2e-12"]["B_soft_ratio"]) < 1e-5
