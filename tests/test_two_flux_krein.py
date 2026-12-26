"""Controls and regression tests for the two-flux energy calculation."""

from copy import deepcopy

import numpy as np
import pytest

from experiments.closure_ledger import two_flux_krein_probe as probe
from geometrodynamics.bulk import two_flux_krein as kr
from geometrodynamics.bulk import two_flux_space as tf


def test_kinetic_signature_and_conformal_factor():
    # Unit volume. Pure scalar and electric motion are positive, radial stretch alone null.
    basis = np.eye(5)[:, :, None]
    gram = kr.kinetic_form(basis, np.ones(1))
    np.testing.assert_array_equal(np.diag(gram), [0, 0, -6, 1, 1])
    assert np.linalg.eigvalsh(gram)[0] < 0 < np.linalg.eigvalsh(gram)[1]
    uniform = np.array([1, 1, 1, 0, 0])
    assert uniform @ gram @ uniform == -20


def test_symmetric_sums_at_zero_and_collision():
    for pair in [(0, -0.05), (-0.03, -0.03), (-0.03+0.01j, -0.03-0.01j)]:
        _, t, d = kr.slow_pair(np.array([7, 0, *pair, 0, -3]))
        assert t == pytest.approx(sum(pair))
        assert d == pytest.approx(np.prod(pair))


@pytest.mark.parametrize("bad", [[0, 0, 0.1], [0, 0, 0.1, 0.2, 0.3], [0, 0, -0.1, -0.2, np.nan]])
def test_incomplete_cluster_is_rejected(bad):
    with pytest.raises(ValueError):
        kr.slow_pair(np.array(bad))


@pytest.fixture(scope="module")
def resonant():
    p = tf.static_space(0.1, 0.54549074125)
    return kr.radial_data(p, 36, 1)


def test_background_and_first_variation(resonant):
    x = np.array([1, -0.3])
    zero = np.zeros(2)
    assert abs(kr.action(resonant, zero, zero)) < 1e-9
    assert abs(kr.coefficient(resonant, x, zero, 1)) < 1e-9
    assert abs(kr.coefficient(resonant, zero, x, 2) - x @ resonant["mass"] @ x) < 1e-10


def test_mode_energies_and_reslicing(resonant):
    slow, fast = np.diag(resonant["mass"])
    assert slow < 0 < fast
    assert abs(resonant["mass"][0, 1]) < 0.02*np.sqrt(-slow*fast)
    alt = kr.reslice(resonant, -0.5)
    np.testing.assert_allclose(alt["mass"], resonant["mass"], atol=2e-7)
    defect, mixed = kr.nonlinear(resonant)
    assert max(abs(defect)) < 0.01
    assert mixed == pytest.approx(-0.013394, rel=0.002)
    assert kr.nonlinear(alt, 0.08)[1] == pytest.approx(mixed, rel=0.001)


def test_opposite_energy_resonance_and_reversal(resonant):
    _, mixed = kr.nonlinear(resonant)
    g = kr.resonant_rates(resonant["mass"], resonant["omega"], mixed.real)
    out = kr.envelope_control(*g)
    np.testing.assert_allclose(out["gains"], [2, 2/3], rtol=1e-9)
    assert out["relative_balance_error"] < 1e-9
    with pytest.raises(ValueError):
        kr.resonant_rates(np.eye(2), [1, 2], 0.1)


def test_verdict_distinguishes_sign_prediction_and_convergence():
    r = dict(cross=0, root_leakage=0, omega=[1, 2], mass=[-1, 1])
    s = deepcopy(r)
    assert probe.classify({"relation": 0}, [r, s]) == "opposite"
    s["mass"][0] = 1
    assert probe.classify({"relation": 0}, [r, s]) == "unresolved"
    assert probe.classify({"relation": 0}, [s, s]) == "failed"
    assert probe.classify({"relation": np.nan}, [r, r]) == "unresolved"


def test_angular_scan_needs_both_grids():
    with pytest.raises(ValueError):
        probe.angular_summary([])
