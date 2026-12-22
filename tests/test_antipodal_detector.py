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
    Q, B = det.absorbed_form(omega, parity, h, 1, angle=0.02)
    assert np.max(np.abs(Q / math.sin(0.02) ** 2 - B)) < 3e-4


def test_kick_error_is_second_order(sphere):
    errors = [det.absorption_error(*sphere, m) for m in (8, 16, 32)]
    assert errors[0] / errors[1] == pytest.approx(4, abs=0.05)
    assert errors[1] / errors[2] == pytest.approx(4, abs=0.02)


def test_total_norm_is_conserved_only_for_many_pairs(sphere):
    defects = [det.norm_defect(*sphere, m) for m in (32, 64, 128)]
    assert defects[0] / defects[1] == pytest.approx(2, abs=0.1)
    assert defects[2] < 0.005
    # One weak pair changes the total by as much as the detector takes up.
    assert det.norm_defect(*sphere, 1, angle=0.05) / math.sin(0.05) ** 2 == pytest.approx(
        1.0, abs=0.01)


@pytest.mark.parametrize("kwargs,floor", [({"antipode": False}, 0.5),
                                          ({"detector_frequency": 0.5}, 0.2)])
def test_controls_fail_and_do_not_conserve_the_norm(sphere, kwargs, floor):
    for m in (4, 32, 256):
        assert det.absorption_error(*sphere, m, **kwargs) > floor
        assert det.norm_defect(*sphere, m, **kwargs) > 1.0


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


def test_bad_input_is_rejected(sphere):
    with pytest.raises(ValueError):
        det.exchange_matrix(*sphere, 0)
