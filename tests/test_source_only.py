"""Regress physical gluing and the independent no-free-wave condition."""

import json
import shutil

import numpy as np
import pytest

from experiments.closure_ledger.antipodal_network import source_only as so
from experiments.closure_ledger.antipodal_network import source_shoot as solver


def archive(name):
    return json.loads((so.OUT / (name + ".json")).read_text())


def test_source_only_by_construction():
    for x in so.load():
        s = so.initial(x)
        assert np.array_equal(s.p, [-so.history.P0, so.history.P0])
        assert np.count_nonzero(s.bank) == 2
        assert abs(s.bank[1:3]) == pytest.approx(
            so.history.prep.magnitudes(so.history.row)
        )
        assert len(s.field) == 804
        assert abs(so.history.budget(so.history.birth, s)["momentum"]) < 1e-14
        check = so.history.source_test(s, so.history.reflect(s))
        assert check["homogeneous_action"] < 1e-25
        assert check["sourced_action"] == pytest.approx(x[:-2] @ x[:-2])
    with pytest.raises(ValueError):
        so.radiation(np.zeros(2 * so.M + 2))


def test_recoil_is_held_out():
    z = np.zeros(so.M + 7)
    z[so.M + 1 : so.M + 3] = [0.1, -0.1]
    z[-1] = 1
    assert np.linalg.norm(so.square(z)) == 0
    z[so.M + 3] = 1
    assert np.linalg.norm(so.square(z)) == 1


def test_continuation_and_final_inverse_steps():
    roots = so.load()[:2]
    estimates = list(solver.seeds())
    predicted = list(solver.last_secant(so.OUT, so.RATIO))
    assert len(estimates) == len(predicted) == 2
    assert np.linalg.norm(roots[1][-2:] - roots[0][-2:]) > 0.01
    for x, a, b in zip(roots, estimates, predicted, strict=True):
        assert np.linalg.norm(x - a) < 2e-6
        assert np.linalg.norm(x - b) < 5e-9
    assert not list(solver.seeds(ratio=4.0))


def test_corrector_rejects_a_stalled_fit():
    root, _ = solver.correct([1.0, 2.0], lambda x: np.array([x[0] ** 2 - 2, x[1] - 3]))
    assert root == pytest.approx([np.sqrt(2), 3])
    with pytest.raises(RuntimeError):
        solver.correct([0.0], lambda x: np.array([1.0, x[0]]))


def test_even_power_extrapolation():
    w = so.weights(so.GRIDS)
    assert w.sum() == pytest.approx(1.0)
    for k in range(1, len(w)):
        assert abs(w @ ((so.GRIDS[0] / np.array(so.GRIDS)) ** (2 * k))) < 1e-13


@pytest.mark.skipif(not shutil.which("g++"), reason="optional C++ shooting kernel")
def test_live_source_only_shots():
    for x in so.load()[:2]:
        z = so.extrapolate(x, steps=so.GRIDS[:4])
        assert np.linalg.norm(so.square(z)) < 1e-6
        assert abs(so.diagnostics(z)["converter_target_error"]) > 0.001
    x = so.load()[2]
    assert np.linalg.norm(so.square(so.shot(x, 20480, 4.0))) < 1e-7
    assert np.linalg.norm(so.square(so.shot(x, 65536, 4.0))) > 0.01


def test_original_pole_controls():
    d = archive("controls")
    assert d["original_square_refined"]["odd_norm"] > 0.03
    assert d["original_targets_trial_8192"]["odd_norm"] > 0.01
    assert d["original_field_only"]["odd_norm"] < 1e-6
    assert abs(d["original_field_only"]["mass_error"]) > 0.002
    for label in ("left", "right"):
        assert d[label]["original_pole_same_input"]["odd_norm"] > 0.04
        assert d[label]["six_grids"]["odd_norm"] < 1e-9


@pytest.mark.parametrize("i,label", [(0, "left"), (1, "right")])
def test_full_forward_verdict(i, label):
    report = archive(label)
    assert report["ratio"] == so.RATIO
    assert report["birth_angles"] == pytest.approx(so.load()[i][-2:])
    assert report["predicted_momentum_match"]
    assert not report["original_momentum_match"]
    assert not report["previous_extra_conditions_match"]
    assert report["homogeneous_action"] < 1e-12
    assert report["max_energy_error"] < 1e-8
    assert report["max_abs_momentum"] < 1e-8
    assert max(report["mirror_errors"].values()) < 1e-6
    assert not report["clean_pass"]
    assert report["recoil_pass"]
    assert report["end"]["soft_share"] < 0.9
    assert report["B_soft_ratio"] == pytest.approx(
        archive("controls")[label]["six_grids"]["soft_ratio_expansion"], abs=1e-6
    )
