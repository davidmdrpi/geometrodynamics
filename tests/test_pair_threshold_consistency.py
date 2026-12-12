"""T1 and T3 of the pair-threshold probe are not connected.

T1 minimizes E(R) = A/R + B R²; at the minimum B R² = A/(2R), so
E* = (3/2) A/R*, and the chosen normalization A/R* = (α/2) m_e c² gives
E* = (3α/4) m_e c².  T3 instead inserts the electron rest energy m_e c² per
partner.  These tests keep the historical probe unchanged and record that its
threshold premise is not supplied by its own energy minimum.
"""
import math

import pytest

from experiments.closure_ledger import pair_production_threshold_probe as pair


def test_T1_minimum_is_three_quarters_alpha_rest_energy():
    t1 = pair.test_T1_lowest_stable_configuration()
    e_min_mev = t1["E_at_min_J"] * pair.MEV_PER_J
    assert e_min_mev == pytest.approx(0.75 * pair.ALPHA * pair.M_E_C2_MEV, rel=1e-9)


def test_T3_threshold_is_not_twice_the_T1_minimum():
    t1 = pair.test_T1_lowest_stable_configuration()
    t3 = pair.test_T3_threshold_2mc2()
    assert t1["pass"] and t3["pass"]  # historical checks stay as published
    pair_from_t1 = 2.0 * t1["E_at_min_J"] * pair.MEV_PER_J
    assert pair_from_t1 == pytest.approx(0.00559340925, rel=1e-8)
    assert t3["pair_threshold_MeV"] == pytest.approx(1.0219979, rel=1e-6)
    # The two differ by the factor 4/(3α) ≈ 182.7, not by rounding.
    ratio = t3["pair_threshold_MeV"] / pair_from_t1
    assert ratio == pytest.approx(4.0 / (3.0 * pair.ALPHA), rel=1e-9)
    assert not math.isclose(pair_from_t1, t3["pair_threshold_MeV"], rel_tol=0.5)
