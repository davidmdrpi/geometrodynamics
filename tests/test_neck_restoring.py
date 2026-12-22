"""Independent checks on the two quadratic forms and the pulse experiment."""

import json
import math
from pathlib import Path

import numpy as np
import pytest
from scipy.integrate import quad
from scipy.linalg import eigh, solve

from experiments.closure_ledger import neck_restoring_probe as probe
from geometrodynamics.waves import neck_launch as neck
from geometrodynamics.waves import neck_restoring as action


def test_retarded_impulse_by_time_integration():
    w, h, tau = np.array([0.5, 3., 8.]), np.array([-2., 0.8, 3.]), 0.59

    def kernel(t):
        return math.exp(-(t / (2 * tau)) ** 2) * (h ** 2 / w @ np.sin(w * t))

    impulse = quad(kernel, 0, 20 * tau, epsabs=1e-11)[0]
    expected = impulse / np.sum((h / w) ** 2)
    assert action.pulse_multiplier(w, h, tau) == pytest.approx(expected, rel=1e-11)
    assert action.pulse_multiplier(w, h, 1e5) == pytest.approx(1, rel=1e-8)


@pytest.mark.parametrize("w,h,t", [([0], [1], 1), ([1], [0], 1), ([1], [1], -1),
                                   ([1], [1, 2], 1), ([1], [math.nan], 1)])
def test_invalid_profiles(w, h, t):
    with pytest.raises(ValueError):
        action.pulse_multiplier(w, h, t)


def test_force_by_parts_matches_original_gradient_coupling():
    a = 0.24
    k, m, h, _ = action.field_blocks(a)
    vals, vecs = eigh(m, k, subset_by_index=[len(k) - 6, len(k) - 1])
    w, load = neck.breathing_couplings(a, "flux")
    np.testing.assert_allclose(1 / np.sqrt(vals[::-1]), w[:6], rtol=1e-9)
    np.testing.assert_allclose(abs(h @ vecs / np.sqrt(vals))[::-1], abs(load[:6]), rtol=1e-8)


def test_velocity_square_and_static_sum_rule():
    a = 0.24
    row = action.direct_terms(a)
    k, m, h, c = action.field_blocks(a)
    assert row["C"] == pytest.approx(row["C_fd"], rel=1e-6)
    assert h @ solve(k, h, assume_a="pos") == pytest.approx(action.static_pull(a), rel=1e-9)
    extra = 2 * row["L"]
    schur = row["M"] - c @ solve(m, c, assume_a="pos")
    assert schur == pytest.approx(-row["L"], rel=0.005)
    stiffness = np.block([[k, -h[:, None]], [-h[None, :], np.array([[row["C"]]])]])
    mass = np.block([[m, c[:, None]], [c[None, :], np.array([[row["M"] + extra]])]])
    # Solve directly in squared frequency, reversing the production pencil.
    lam, modes = eigh(stiffness, mass)
    fraction = (extra + schur) * modes[-1] ** 2
    assert min(lam) > 0
    assert fraction.sum() == pytest.approx(1, abs=1e-10)
    assert (fraction / lam).sum() == pytest.approx(
        (extra + schur) / (row["C"] - action.static_pull(a)), rel=1e-7)
    result = action.radius_probe(a)
    np.testing.assert_allclose(fraction[:5], result["fractions"], rtol=1e-6)
    np.testing.assert_allclose(np.sqrt(lam[:5]), result["frequencies"], rtol=1e-7)
    assert result["target_check"] == pytest.approx(0.5, rel=1e-9)


def test_registered_outcomes_and_gate_priority():
    path = Path(probe.__file__).parent / "runs/20261222T195835Z_neck_restoring_probe/probe.json"
    data = json.loads(path.read_text())
    checks = data["checks"]
    for a in probe.ANGLES:
        rows = data["dynamic"][str(a)]
        assert probe.mechanical_checks(rows["base"], rows["bisected"]) == checks[str(a)]
        assert all(checks[str(a)].values())
    for bg, tau in probe.PULSES:
        name = f"{bg}_{tau}b"
        assert probe.pulse_checks(data["switched"][name]) == checks[name]
        assert checks[name]["G3"]
        assert checks[name]["R4"] == (tau == 3)
    assert probe.verdict(checks.values()) == data["verdict_class"] == "REGISTERED_PREDICTION_FAILED"
    rows = data["switched"]["flux_1.5b"]
    rows["steps"]["160"]["unit"]["symplectic"] = 1e-7
    assert probe.verdict([probe.pulse_checks(rows)]) == "UNRESOLVED_GATE_FAILURE"


def test_bad_pencil_is_unresolved(monkeypatch):
    def fail(*args):
        raise np.linalg.LinAlgError("indefinite")

    monkeypatch.setattr(action, "radius_probe", fail)
    monkeypatch.setattr(probe, "PULSES", ())
    assert probe.run_probe()["verdict_class"] == "UNRESOLVED_GATE_FAILURE"
