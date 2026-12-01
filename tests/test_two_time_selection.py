"""Development checks for the two-time selection test. Only unregistered settings are used (angle pi/8, sigma2 0.3)."""
import numpy as np
import pytest

from experiments.closure_ledger.antipodal_network import two_time_selection as ts
from experiments.closure_ledger.antipodal_network.radiative_split import partition

CASES = [((36, 36), 1/8, 'antipodal'), ((12, 12), 1/8, 'open'), ((4, 4), 1/8, 'identity'), ((4, 36), 1/8, 'antipodal')]


@pytest.mark.parametrize("pair,angle,boundary", CASES)
def test_zero_hidden_input_reproduces_382(pair, angle, boundary):
    R = ts.response(pair, angle, boundary, 2048)
    P = partition(pair, angle, boundary, 2048)
    for k in ('left', 'right', 'escape', 'orthogonal'):
        assert R[k][0, 0].real == pytest.approx(P[k], abs=1e-12)


@pytest.mark.parametrize("pair,angle,boundary", CASES)
def test_energy_forms_account_for_both_inputs(pair, angle, boundary):
    R = ts.response(pair, angle, boundary, 2048)
    total = sum(R.values())
    assert np.allclose(total, np.eye(2), atol=1e-12)
    for M in R.values():
        assert np.allclose(M, M.conj().T, atol=1e-14)
        assert np.linalg.eigvalsh(M).min() > -1e-12


def test_selection_probabilities_are_normalized_and_converge():
    R = ts.response((36, 36), 1/8, 'antipodal', 2048)
    for prior in ('gaussian', 'ring'):
        p = ts.selection_probabilities(R['left'], R['right'], 2.0, np.sqrt(2), 0.3, prior, nphase=2048, nradial=500)
        q = ts.selection_probabilities(R['left'], R['right'], 2.0, np.sqrt(2), 0.3, prior, nphase=4096, nradial=1000)
        assert p.sum() == pytest.approx(1.0)
        assert abs(p - q).max() < 5e-3


def test_outcome_ties_do_not_cross():
    assert ts.outcome(np.array([2.0]), np.array([2.0 + 1e-12]))[0] == 0
    assert ts.outcome(np.array([2.1]), np.array([1.0]))[0] == 1
