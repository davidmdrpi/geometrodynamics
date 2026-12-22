"""Antipodal half-period transport as a complex structure on the 5D bulk."""

import json
import math
from pathlib import Path

import numpy as np
import pytest
from scipy.integrate import solve_ivp
from scipy.special import eval_gegenbauer

from geometrodynamics.waves import antipodal_complex_structure as acs

ROOT = Path(__file__).resolve().parents[1]


def test_transport_is_i_only_in_four_spatial_dimensions_mod_four():
    expected = {2: -1j, 3: -1, 4: 1j, 5: 1, 6: -1j, 7: -1, 8: 1j}
    for n, value in expected.items():
        assert {acs.transport_phase(ell, n) for ell in range(200)} == {value}


def test_finite_difference_evolution_gives_J_squared_minus_one():
    """No eigenfrequency is supplied; the error must fall at second order."""
    errors = []
    for cells in (60, 120, 240):
        A, _, chi = acs.finite_difference_transport(4, cells)
        f = acs.smooth_data(chi, 4)
        errors.append(np.linalg.norm(A @ A @ f + f) / np.linalg.norm(f))
    assert errors[0] / errors[1] == pytest.approx(4.0, abs=0.4)
    assert errors[1] / errors[2] == pytest.approx(4.0, abs=0.2)


def test_transport_is_symplectic_and_its_norm_is_positive_on_resolved_modes():
    A, Omega, chi = acs.finite_difference_transport(4, 160)
    assert np.max(np.abs(A.T @ Omega @ A - Omega)) < 1e-9
    root = np.sin(chi) ** 1.5
    for ell in range(6):
        v = np.cos(chi) ** ell * root
        v = v / np.linalg.norm(v)
        for f in (np.r_[v, 0 * v], np.r_[0 * v, v]):
            assert f @ Omega @ A @ f > 0


@pytest.mark.parametrize("kwargs", [{"antipode": False}, {"potential": 0.0}])
def test_controls_lose_the_positive_norm(kwargs):
    """Without the antipode, or without conformal coupling, no norm results."""
    A, Omega, chi = acs.finite_difference_transport(4, 160, **kwargs)
    v = np.cos(chi) * np.sin(chi) ** 1.5
    f = np.r_[v, 0 * v] / np.linalg.norm(v)
    assert f @ Omega @ A @ f < 1e-3


def test_three_sphere_transport_is_not_a_complex_structure():
    A, _, chi = acs.finite_difference_transport(3, 200)
    f = acs.smooth_data(chi, 3)
    f = f / np.linalg.norm(f)
    assert np.linalg.norm(A @ f + f) < 0.03          # A = -1
    assert np.linalg.norm(A @ A @ f + f) > 1.9       # so A^2 = +1


def test_three_sphere_needs_the_whole_half_period():
    for ell in range(12):
        assert acs.brane_complex_structure_phase(ell) == pytest.approx(1j, abs=1e-10)


def test_vacuum_correlation_is_the_causal_response_at_the_antipode():
    t, chi = np.linspace(-4, 4, 11)[:, None], np.linspace(0.1, 3.0, 9)[None]
    W = acs.bulk_wightman_closed(t, chi, 0.1)
    scale = np.max(np.abs(W))
    assert np.max(np.abs(W - acs.bulk_wightman_modes(t, chi, 0.1))) < 1e-12 * scale
    image = acs.bulk_wightman_closed(t + math.pi, math.pi - chi, 0.1)
    assert np.max(np.abs(image - 1j * W)) < 1e-12 * scale


def test_bulk_correlation_has_the_five_dimensional_flat_limit():
    """W ~ 1/(8 pi^2 d^3): a bulk field on the brane is not a 4D massless field."""
    for d in (1e-2, 1e-3):
        W = acs.bulk_wightman_closed(0.0, d, 1e-9)
        assert W.real * 8 * math.pi ** 2 * d ** 3 == pytest.approx(1.0, rel=1e-3)


@pytest.mark.parametrize("n", [3, 4])
def test_axial_boost_leaves_one_scale_per_transverse_harmonic(n):
    count = lambda **kw: acs.invariant_covariances(n, 9, **kw).shape[1]
    assert count(boost=False) == 9                       # zonal: one per degree
    assert count() == 1
    assert count(towers=3, boost=False) == 9 + 8 + 7     # one per (k, l)
    assert count(towers=3) == 3                          # one per k, not one in all
    assert count(towers=3, boost=False, rotations=True) == 9
    assert count(towers=3, rotations=True) == 1


def test_distinct_tower_scales_survive_time_translation_and_axial_boost():
    """The reviewer's counterexample: action scales 1, 2, 3 for k = 0, 1, 2."""
    for k, action in enumerate((1.0, 2.0, 3.0)):
        levels = 12 - k
        omega = np.arange(levels) + k + 1.5
        cov = np.diag(np.r_[action / omega, action * omega])
        zero = np.zeros((levels, levels))
        H = np.block([[zero, np.eye(levels)], [-np.diag(omega ** 2), zero]])
        for G in (H, acs.axial_boost(4, levels, k)):
            assert np.max(np.abs(G @ cov + cov @ G.T)) < 1e-12


def test_axial_boost_couples_the_true_harmonics_of_each_tower():
    x, w = np.polynomial.legendre.leggauss(80)
    chi, w = (x + 1) * math.pi / 2, w * math.pi / 2 * np.sin((x + 1) * math.pi / 2) ** 3
    for k in range(3):
        f = np.array([np.sin(chi) ** k * eval_gegenbauer(j, 1.5 + k, np.cos(chi))
                      for j in range(6)])
        f /= np.sqrt((f * f * w).sum(axis=1))[:, None]
        cosine = (f * w * np.cos(chi)) @ f.T
        assert np.max(np.abs(cosine - acs.axial_boost(4, 6, k)[:6, 6:])) < 1e-12


@pytest.mark.parametrize("n", [3, 4])
def test_the_one_remaining_covariance_has_equal_action_in_every_mode(n):
    levels = 9
    basis = acs.invariant_covariances(n, levels)
    blocks = basis[:, 0].reshape(levels, 3)
    omega = np.arange(levels) + (n - 1) / 2
    action = np.r_[blocks[:, 0] * omega, blocks[:, 1] / omega]
    assert np.ptp(action) < 1e-10 * abs(action[0])   # the same action in every mode
    assert np.max(np.abs(blocks[:, 2])) < 1e-12


def test_boost_generator_maps_solutions_to_solutions():
    """[boost, H] = +-i boost pieces: its double commutator with H is -boost."""
    levels = 10
    G = acs.axial_boost(4, levels)
    omega = np.arange(levels) + 1.5
    zero = np.zeros((levels, levels))
    H = np.block([[zero, np.eye(levels)], [-np.diag(omega ** 2), zero]])
    first = H @ G - G @ H
    second = H @ first - first @ H
    assert np.max(np.abs(second + G)) < 1e-9 * np.max(np.abs(G))


@pytest.mark.parametrize("n,w", [(3, 0.0), (3, 1 / 3), (4, 0.0), (4, 0.25), (4, 0.6)])
def test_conformal_lifetime_against_the_friedmann_equation(n, w):
    # a'^2 = C a^(3 - n - n w + 1) - a^2; integrate the second-order form through a_max = 1
    power = 4 - n - n * w

    def rhs(_, y):
        return [y[1], 0.5 * power * y[0] ** (power - 1) - y[0]]

    def crunch(_, y):
        return y[0] - 1e-3
    crunch.terminal = True
    half = solve_ivp(rhs, (0, 20), [1.0, 0.0], events=crunch, rtol=1e-10, atol=1e-12).t[-1]
    q = (n * (1 + w) - 2) / 2
    missing = math.asin(1e-3 ** q) / q
    assert 2 * (half + missing) == pytest.approx(
        acs.closed_universe_conformal_lifetime(n, w), rel=1e-5)


def test_gravitational_waves_keep_the_rule_only_in_a_universe_that_is_too_short():
    for ell in range(2, 8):
        assert acs.gravitational_wave_frequency_squared(ell, 4, 0.25) == pytest.approx(
            (ell + 1.5) ** 2)
    assert acs.gravitational_wave_frequency_squared(2, 4, 0.0) is None
    assert acs.closed_universe_conformal_lifetime(4, 0.25) < math.pi
    assert acs.closed_universe_conformal_lifetime(3, 1 / 3) == pytest.approx(math.pi)


def test_self_interaction_breaks_the_rule_with_amplitude():
    small, large = (acs.homogeneous_interacting_defect(x) for x in (1e-3, 1e-2))
    assert math.log10(large / small) == pytest.approx(4 / 3, abs=0.02)


def test_filled_handle_returns_the_sphere():
    for k in range(3):
        for i, (omega, parity) in enumerate(acs.handle_spectrum(0.3, k, filled=True)):
            assert omega == pytest.approx(k + i + 1.5, rel=1e-9)
            assert parity == (-1) ** (k + i)


def test_handle_defect_scales_as_the_fourth_power_of_the_mouth():
    rows = {a: acs.summarise_modes(acs.handle_spectrum(a, 0, omega_max=6.0))[:4]
            for a in (0.05, 0.1)}
    for small, large in zip(rows[0.05], rows[0.1]):
        assert math.log2(large["defect"] / small["defect"]) == pytest.approx(4, abs=0.2)
        assert small["norm"] > 0.999


def test_handle_spectrum_agrees_with_shooting():
    modes = acs.handle_spectrum(0.25, 1, omega_max=7.0)[:4]
    for (omega, _), other in zip(modes, acs.handle_spectrum_by_shooting(0.25, 1, modes)):
        assert omega == pytest.approx(other, rel=1e-9)


def test_norm_fails_above_the_neck_frequency():
    b, _ = acs.handle_geometry(0.3)
    failure = acs.first_norm_failure(acs.handle_spectrum(0.3, 0, omega_max=16.0))
    assert failure * b == pytest.approx(1.1316, abs=1e-3)


def test_positivity_does_not_bound_the_defect():
    """Below the first failure the defect is already large; above it can be small."""
    rows = acs.summarise_modes(acs.handle_spectrum(0.2, 0, omega_max=29.0, refine=2))
    b, _ = acs.handle_geometry(0.2)
    failure = next(i for i, r in enumerate(rows) if r["norm"] <= 0)
    below = [r for r in rows[:failure] if r["omega"] * b < 1]
    assert max(r["defect"] for r in below) == pytest.approx(1.279, abs=1e-3)
    assert rows[failure + 1]["defect"] == pytest.approx(0.0538, abs=1e-3)
    band = acs.accuracy_band([(r["omega"], r["parity"]) for r in rows], 0.1)
    assert band * b == pytest.approx(0.452, abs=1e-3)


@pytest.mark.parametrize("a", [0.04, 0.06, 0.09, 0.135, 0.2])
def test_refinement_bisects_every_element_of_both_pieces(a):
    for base, fine in zip(acs._segments(a, False, 8.0, 1), acs._segments(a, False, 8.0, 2)):
        assert len(fine[0]) - 1 == 2 * (len(base[0]) - 1)
        assert np.allclose(fine[0][::2], base[0], rtol=0, atol=1e-15)
        assert np.allclose(fine[0][1::2], (base[0][1:] + base[0][:-1]) / 2)


def test_archived_run_passed_the_registered_predictions():
    runs = sorted((ROOT / "experiments/closure_ledger/runs").glob(
        "*_antipodal_complex_structure_probe/probe.json"))
    data = json.loads(runs[-1].read_text())
    assert data["verdict_class"] == (
        "FIXED_MODES_APPROACH_J_AND_NORM_FIRST_FAILS_NEAR_NECK_FREQUENCY")
    assert [t["pass"] for t in data["tests"]] == [True] * 6


def test_bad_inputs_are_rejected():
    with pytest.raises(ValueError):
        acs.conformal_frequency(-1, 4)
    with pytest.raises(ValueError):
        acs.handle_geometry(2.0)
    with pytest.raises(ValueError):
        acs.gravitational_wave_frequency_squared(1, 4, 0.0)
