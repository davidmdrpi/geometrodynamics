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


def test_free_field_control_and_radius_weight():
    for a, free, median in ((0.085, 2.500034, 1.250), (0.115, 2.500114, 1.280)):
        b = action.handle_geometry(a)[0]
        w, p, alone = action.radius_spectrum(a)
        assert p.sum() == pytest.approx(1, abs=1e-9)
        assert alone == pytest.approx(free, abs=1e-6)
        assert abs(w[0] - alone) < 5e-4
        assert w[np.searchsorted(np.cumsum(p), 0.5)] * b == pytest.approx(median, abs=1e-3)
        assert p[w < 2.6].sum() < 1e-6


def test_neck_equation_on_exact_solutions():
    """5D Tangherlini interior, and the equator of closed-slicing de Sitter."""
    m = 1.7
    for radius in (0.3, 0.8, 1.2):
        speed = -math.sqrt(m / radius ** 2 - 1)
        assert action.neck_acceleration(radius, speed, 0) == pytest.approx(-m / radius ** 3)
    hubble = 0.9
    for time in (-0.7, 0, 1.3):
        radius, speed = math.cosh(hubble * time) / hubble, math.sinh(hubble * time)
        pressure = -6 * hubble ** 2
        assert action.neck_acceleration(radius, speed, pressure) == pytest.approx(
            hubble ** 2 * radius)


@pytest.mark.parametrize("response", [0, 1.5, 2, 2.3, 6])
def test_linear_response_of_a_static_neck(response):
    b, dq = 0.013, 1e-6
    static = -3 / b ** 2
    assert action.neck_acceleration(b, 0, static) == pytest.approx(0, abs=1e-10)
    slope = sum(sign * action.neck_acceleration(b + sign * dq, 0,
                                                static * (1 + sign * dq / b) ** -response)
                for sign in (1, -1)) / (2 * dq)
    assert -slope == pytest.approx(action.center_frequency_squared(b, response),
                                   abs=1e-4 / b ** 2)


def test_slow_mode_needs_an_almost_neutral_support():
    for a, excess in ((0.085, 3.2469e-4), (0.115, 1.08353e-3)):
        b = action.handle_geometry(a)[0]
        response = action.required_response(b, 2.5)
        assert response - 2 == pytest.approx(excess, rel=1e-4)
        assert action.center_frequency_squared(b, response) == pytest.approx(6.25, rel=1e-8)
        # On the global clock a central lapse of one half doubles the proper frequency.
        slow = action.required_response(b, 2.5, lapse=0.5)
        assert slow - 2 == pytest.approx(4 * excess, rel=1e-4)
        assert 0.25 * action.center_frequency_squared(b, slow) == pytest.approx(6.25, rel=1e-8)


@pytest.mark.parametrize("a", [0.085, 0.115, 0.4])
def test_constrained_motion_preserves_the_mouth_slope(a):
    """Differentiate the areal velocity numerically, independently of the helper."""
    b, length = action.handle_geometry(a)
    step = 1e-5 * length

    def w(s):
        return b * (1 - (s / length) ** 2) / math.hypot(s, b)

    slope = (w(length + step) - w(length - step)) / (2 * step)
    rho_slope = length / math.hypot(length, b)
    strain = {True: slope / rho_slope, False: -b / length ** 2}
    for constrained, alpha in strain.items():
        rate = slope - alpha * rho_slope
        assert action.mouth_slope_rate(a, constrained) == pytest.approx(rate, abs=1e-6 * b / length ** 2)
    assert abs(action.mouth_slope_rate(a, True)) < 1e-12
    assert action.mouth_slope_rate(a, False) == pytest.approx(-b / (length * math.sin(a)))
    # Direct limit of the strain used in the kinetic integral.
    assert strain[True] == pytest.approx(-2 * b / length ** 2, rel=1e-6)


def test_radius_median_depends_on_the_trial_inertia():
    for a, median in ((0.085, 0.398), (0.115, 0.435)):
        w, p, _ = action.radius_spectrum(a, extra_over_loss=10)
        b = action.handle_geometry(a)[0]
        assert w[np.searchsorted(np.cumsum(p), 0.5)] * b == pytest.approx(median, abs=1e-3)
        assert w[0] == pytest.approx(2.4999, abs=3e-4)


def test_momentum_constraint_reverses_the_einstein_kinetic_sign():
    for a, prescribed, constrained in ((0.085, -25.9645, 6.27547), (0.115, -22.3684, 6.45822)):
        b, length = action.handle_geometry(a)
        assert action.einstein_kinetic(a, False) / b ** 2 == pytest.approx(prescribed, rel=1e-5)
        value = action.einstein_kinetic(a, True)
        assert value / b ** 2 == pytest.approx(constrained, rel=1e-5)

        def kernel(s):
            r = math.hypot(s, b)
            w = b * (1 - (s / length) ** 2) / r
            dw = -b * s * (2 / length ** 2 + (1 - (s / length) ** 2) / r ** 2) / r
            return -2 * w * dw * (r - s * math.asinh(s / b)) / s

        assert value == pytest.approx(
            6 * b ** 2 * quad(kernel, 0, length, epsabs=1e-14, limit=200)[0], rel=1e-8)
