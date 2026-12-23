"""Checks behind docs/antipodal_geometry_selection.md."""

from fractions import Fraction

import numpy as np
import pytest

from geometrodynamics.waves.antipodal_complex_structure import conformal_frequency
from geometrodynamics.waves.antipodal_geometry_selection import (
    conformal_coupling,
    frequency_bound,
    hyperbolic_product_example,
    sphere_lowest_mode,
    torus_lowest_mode,
)


def _random_series(rng, size=0.8):
    return [(k, rng.normal(0, size / k), rng.uniform(0, 2 * np.pi)) for k in (1, 2, 3)]


def test_the_two_couplings_differ_by_nine_eighths():
    assert conformal_coupling(5) == Fraction(3, 16)
    assert conformal_coupling(4) == Fraction(1, 6)
    assert conformal_coupling(5) / conformal_coupling(4) == Fraction(9, 8)


def test_every_sampled_static_torus_has_a_growing_mode():
    """T^4 has Yamabe invariant 0 (Schoen-Yau, Gromov-Lawson)."""
    rng = np.random.default_rng(20261223)
    for _ in range(40):
        scales = [_random_series(rng) for _ in range(3)]
        mode, _ = torus_lowest_mode(scales, _random_series(rng))
        assert mode < -1e-4


def test_flat_torus_is_the_equality_case():
    mode, volume = torus_lowest_mode([(), (), ()])
    assert abs(mode) < 1e-10
    assert volume == pytest.approx((2 * np.pi)**4)
    assert frequency_bound(0.0, volume) == 0


def test_the_optical_metric_decides_not_the_spatial_metric():
    """With a_i = N the spatial metric is curved but the optical one is flat.

    The 5D equation is solved directly, so omega_0^2 = 0 is a real check. The
    same spatial metric with unit lapse has a growing mode.
    """
    profile = [(1, 0.7, 0.3), (2, 0.3, 1.1)]
    mode, _ = torus_lowest_mode([profile] * 3, profile)
    assert abs(mode) < 1e-8
    unit_lapse, _ = torus_lowest_mode([profile] * 3)
    assert unit_lapse < -0.05


def test_torus_result_is_converged():
    scales = [[(1, 0.9, 0.0), (3, 0.3, 1.0)], [(2, -0.5, 0.4)], [(1, 0.2, 2.0)]]
    lapse = [(2, 0.4, 0.7)]
    coarse, _ = torus_lowest_mode(scales, lapse, modes=30)
    fine, _ = torus_lowest_mode(scales, lapse, modes=60)
    assert coarse == pytest.approx(fine, rel=1e-8)


def test_bound_is_attained_on_a_hyperbolic_product():
    for genus in (2, 3):
        mode, yamabe, volume = hyperbolic_product_example(genus)
        assert mode == pytest.approx(-0.75)
        assert mode == pytest.approx(frequency_bound(yamabe, volume), rel=1e-12)


def test_bound_refuses_positive_yamabe():
    with pytest.raises(ValueError):
        frequency_bound(8 * np.sqrt(6) * np.pi, 8 * np.pi**2 / 3)


def test_round_sphere_is_positive_but_a_rough_sphere_is_not():
    """A positive Yamabe invariant is necessary, not sufficient."""
    assert sphere_lowest_mode(0.0, 1) == pytest.approx(9 / 4, abs=1e-10)
    assert sphere_lowest_mode(0.1, 2) > 0
    rough = sphere_lowest_mode(1.0, 10, levels=80)
    assert rough < -0.5
    assert rough == pytest.approx(sphere_lowest_mode(1.0, 10, levels=120), rel=1e-6)


def test_projective_space_obeys_the_rule_without_first_arrival():
    """On round RP^4 only even l survive, so the rule holds with P = identity."""
    for ell in range(0, 12, 2):
        phase = np.exp(-1j * np.pi * float(conformal_frequency(ell, 4)))
        assert phase == pytest.approx(1j, abs=1e-12)
