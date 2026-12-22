"""A detector that reads the field at x and, half a period later, at the antipode."""

import json
import math
from pathlib import Path

import numpy as np
import pytest

from geometrodynamics.waves import antipodal_complex_structure as acs
from geometrodynamics.waves import antipodal_detector as det

ROOT = Path(__file__).resolve().parents[1]


@pytest.fixture(scope="module")
def sphere():
    return det.round_sphere_couplings(det.gaussian_profile(0.35))


def test_uptake_tends_to_the_one_particle_weight_for_any_state(sphere):
    """A random state, evolved explicitly; no use of the quadratic forms."""
    omega, parity, h = sphere
    rng = np.random.default_rng(3)
    m = len(omega)
    z = rng.normal(size=2 * m) * np.exp(-np.r_[omega, omega] / 6)
    z /= np.linalg.norm(z)
    amplitude = z[:m] + 1j * z[m:]
    v = h / np.sqrt(omega)
    weight = abs(v @ amplitude) ** 2 / (v @ v)
    state = np.r_[z[:m], 0.0, z[m:], 0.0]
    for angle in (0.4, math.pi / 4, math.pi / 2):
        out = det.exchange_matrix(omega, parity, h, 200, angle=angle) @ state
        taken = out[m] ** 2 + out[-1] ** 2
        assert taken == pytest.approx(math.sin(angle) ** 2 * weight, abs=1e-5)


def test_one_pair_reads_both_quadratures(sphere):
    """Positions alone and momenta alone give the same uptake: phase does not matter."""
    omega, parity, h = sphere
    Q = det.response_form(det.exchange_matrix(omega, parity, h, 1, angle=0.02))
    target = det.target_form(omega, h, 0.02)
    assert np.max(np.abs(Q - target)) < 3e-4 * math.sin(0.02) ** 2


def test_kick_error_is_second_order(sphere):
    errors = [det.response_error(det.exchange_matrix(*sphere, m), sphere[0], sphere[2])
              for m in (8, 16, 32)]
    assert errors[0] / errors[1] == pytest.approx(4, abs=0.05)
    assert errors[1] / errors[2] == pytest.approx(4, abs=0.02)


def test_equal_pairs_conserve_the_norm_only_in_the_limit(sphere):
    defects = [det.norm_defect(det.exchange_matrix(*sphere, m)) for m in (32, 64, 128)]
    assert defects[0] / defects[1] == pytest.approx(2, abs=0.1)
    assert defects[2] < 0.005
    # One weak pair changes the total by as much as the detector takes up.
    assert det.norm_defect(det.exchange_matrix(*sphere, 1, angle=0.05)) == pytest.approx(
        math.sin(0.05) ** 2, rel=0.01)


@pytest.mark.parametrize("kwargs,floor", [({"antipode": False}, 0.5),
                                          ({"detector_frequency": 0.5}, 0.2)])
def test_controls_fail_and_do_not_conserve_the_norm(sphere, kwargs, floor):
    for m in (4, 32, 256):
        S = det.exchange_matrix(*sphere, m, **kwargs)
        assert det.response_error(S, sphere[0], sphere[2]) > floor
        assert det.norm_defect(S) > 1.0


def test_every_map_is_symplectic(sphere):
    for kwargs in ({}, {"antipode": False}, {"detector_frequency": 0.7}):
        assert det.symplectic_defect(det.exchange_matrix(*sphere, 50, **kwargs)) < 1e-10


def test_filled_handle_reproduces_the_harmonic_couplings():
    a, profile = 0.2, det.gaussian_profile(0.35)
    omega, parity, h = acs.handle_couplings(a, profile, filled=True, omega_max=20.0)
    exact = det.round_sphere_couplings(profile, omega_max=20.0, support=(a, math.pi - a))
    assert np.allclose(omega, exact[0], rtol=1e-9)
    assert np.array_equal(parity, exact[1])
    assert np.allclose(np.abs(h), np.abs(exact[2]), atol=1e-9)


def test_couplings_do_not_change_the_spectrum():
    omega, parity, _ = acs.handle_couplings(0.2, det.gaussian_profile(0.3), omega_max=12.0)
    assert np.allclose(np.column_stack([omega, parity]), acs.handle_spectrum(0.2, 0), rtol=1e-12)


def test_handle_error_grows_with_the_mouth_and_for_small_detectors():
    def best(a, width):
        modes = acs.handle_couplings(a, det.gaussian_profile(width))
        return det.best_pairs(*modes, pairs=range(1, 41))["error"]
    small, large, narrow = best(0.06, 0.35), best(0.12, 0.35), best(0.12, 0.18)
    assert math.log2(large / small) == pytest.approx(8 / 3, abs=0.25)
    assert narrow > large


@pytest.mark.parametrize("angle", [0.1, math.pi / 4, math.pi / 2, 2.0])
def test_three_contacts_are_an_exact_rotation_on_the_sphere(sphere, angle):
    S = det.three_contact_matrix(*sphere, angle=angle)
    assert det.response_error(S, sphere[0], sphere[2], angle) < 1e-13
    assert det.action_balance(S) < 1e-13
    assert det.norm_defect(S) < 1e-13


def test_three_contacts_need_the_antipode_and_the_detector_rule(sphere):
    for kwargs in ({"antipode": False}, {"detector_frequency": 0.5}):
        S = det.three_contact_matrix(*sphere, **kwargs)
        assert det.response_error(S, sphere[0], sphere[2]) > 0.2


def test_three_contacts_on_the_handle_are_limited_by_the_field_rule():
    def run(a):
        modes = acs.handle_couplings(a, det.gaussian_profile(0.35))
        S = det.three_contact_matrix(*modes)
        return (det.response_error(S, modes[0], modes[2]), det.action_balance(S),
                det.best_pairs(*modes, pairs=range(1, 41)))
    small, large = run(0.06), run(0.12)
    for k in (0, 1):
        assert math.log2(large[k] / small[k]) == pytest.approx(4, abs=0.2)
    assert large[0] < large[2]["error"] / 5
    assert large[1] < large[2]["action_balance"] / 50


def test_response_error_does_not_bound_the_action_balance():
    """The reviewed state: detector gain and field loss differ by 0.07 at the optimum."""
    modes = acs.handle_couplings(0.135, det.gaussian_profile(0.35))
    omega, _, h = modes
    S = det.exchange_matrix(*modes, 6)
    m = len(omega)
    state = np.zeros(2 * m + 2)
    state[m + 1:-1] = det.one_particle_vector(omega, h)
    out = S @ state
    gain = out[m] ** 2 + out[-1] ** 2
    loss = 1 - (out @ out - gain)
    assert (gain, loss) == (pytest.approx(0.502666, abs=1e-5), pytest.approx(0.432782, abs=1e-5))
    assert det.action_balance(S) == pytest.approx(0.0699, abs=1e-4)
    assert det.response_error(S, omega, h) < 0.0061


def test_contacts_do_work_even_when_the_action_balances(sphere):
    omega, _, h = sphere
    v = det.one_particle_vector(omega, h)
    S = det.three_contact_matrix(*sphere)
    field, detector = det.energy_change(S, omega, np.r_[np.zeros(len(v)), v])
    assert detector == pytest.approx(0.75)
    assert field + detector == pytest.approx(0.5 * (1.5 - omega @ v ** 2))
    assert field + detector < -0.3


def test_local_detectors_are_not_orthogonal():
    overlap = det.detector_overlap(np.array([0.0, 0.4, 1.2, math.pi]), 0.2)
    assert overlap[0] == pytest.approx(1.0)
    assert overlap[1] == pytest.approx(0.266, abs=1e-3)
    assert np.all(overlap > 0) and np.all(np.diff(overlap) < 0)


def test_archived_run():
    runs = sorted((ROOT / "experiments/closure_ledger/runs").glob(
        "*_antipodal_detector_probe/probe.json"))
    data = json.loads(runs[-1].read_text())
    assert data["failed_predictions"] == []
    assert [t["pass"] for t in data["tests"]] == [True] * 7
    first = json.loads(runs[0].read_text())        # the registered run, unchanged since
    assert [t["name"] for t in first["tests"]] == [t["name"] for t in data["tests"]]
    for old, new in zip(first["tests"][3:], data["tests"][3:]):
        assert np.allclose(old["value"], new["value"], rtol=1e-6)


def test_bad_input_is_rejected(sphere):
    with pytest.raises(ValueError):
        det.exchange_matrix(*sphere, 0)
