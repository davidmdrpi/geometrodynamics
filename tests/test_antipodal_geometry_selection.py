"""Checks behind docs/antipodal_geometry_selection.md."""

from fractions import Fraction

import numpy as np
import pytest

from geometrodynamics.waves.antipodal_complex_structure import (
    conformal_frequency,
    handle_spectrum_by_shooting,
    transport_eigenvalue,
)
from geometrodynamics.waves.antipodal_geometry_selection import (
    conformal_coupling,
    frequency_bound,
    hyperbolic_product_example,
    mouth_filter,
    neck_shares,
    one_handle_product,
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


def test_good_modes_on_a_smooth_handle_occur_at_the_chance_rate():
    omega, defect, weight = one_handle_product(2 * np.pi, 600)
    chance = 2 * np.arcsin(0.05) / np.pi
    closest = []
    for low, high in ((20, 100), (100, 600)):
        band = (omega >= low) & (omega < high)
        closest.append(defect[band].min())
        share = weight[band & (defect < 0.1)].sum() / weight[band].sum()
        assert share == pytest.approx(chance, rel=0.15)
        assert defect[band].max() > 1.9999
    assert closest[1] < closest[0] < 0.003
    # Whole field: root mean square distance from i is that of random phases.
    assert np.sqrt((weight * defect ** 2).sum() / weight.sum()) == pytest.approx(np.sqrt(2), rel=1e-2)


def test_one_handle_product_obeys_weyl_law():
    omega, _, weight = one_handle_product(2 * np.pi, 200)
    # omega_4 V W^4 / (2 pi)^4 with V = 2 pi * 2 pi^2 and unit-ball volume pi^2/2
    expected = (np.pi ** 2 / 2) * (4 * np.pi ** 3) * 200 ** 4 / (2 * np.pi) ** 4
    assert weight.sum() == pytest.approx(expected, rel=0.01)


def _share(defect, weight, rows):
    good = rows & (defect < 0.1)
    return good.sum(), rows.sum(), weight[good].sum() / weight[rows].sum()


@pytest.mark.parametrize("a, low, high, whole, reach, deep, odd", [
    (0.3, 40, 80, 0.9888, (180, 700, 0.5676), (38, 558, 0.1588), 20),
    (0.3, 75, 150, 0.9863, (514, 2490, 0.4717), (34, 1992, 0.0126), 37),
    (0.4, 40, 80, 0.9657, (175, 935, 0.4283), (9, 747, 0.0036), 19),
])
def test_handle_populations(a, low, high, whole, reach, deep, odd):
    omega, defect, weight, impact, k, reflection = mouth_filter(a, high)
    band = omega > low
    assert low > 2 / np.sin(a) ** 2
    assert defect[band & (impact > 1)].max() < 0.003
    assert _share(defect, weight, band)[2] == pytest.approx(whole, abs=2e-4)
    for cut, (good, total, states) in ((1, reach), (0.8, deep)):
        found = _share(defect, weight, band & (impact < cut))
        assert found[:2] == (good, total)
        assert found[2] == pytest.approx(states, abs=2e-4)
    assert weight[band & (impact < 1)].sum() / weight[band].sum() == pytest.approx(
        np.sin(a) ** 3, rel=0.03)
    # The spherical flux detector sees only k = 0 modes that are odd across the neck.
    channel = band & (k == 0) & (reflection == -1)
    assert channel.sum() == odd
    assert not (channel & (defect < 0.1)).any()


def test_matching_mode_with_weight_in_the_neck():
    a, k, reflection = 0.3, 7, None
    for sign in (1, -1):
        omega, share = neck_shares(a, k, sign, 95, refine=2)
        nearest = np.abs(omega - 90.50440653).argmin()
        if abs(omega[nearest] - 90.50440653) < 1e-6:
            reflection, found, weight = sign, omega[nearest], share[nearest]
    parity = reflection * (-1) ** k
    assert handle_spectrum_by_shooting(a, k, [(90.5044, parity)])[0] == pytest.approx(found, abs=1e-7)
    assert abs(transport_eigenvalue(found, parity) - 1j) == pytest.approx(0.01384, abs=1e-5)
    assert weight == pytest.approx(0.2814, abs=1e-4)


@pytest.mark.parametrize("a, low, high, counts, states", [
    (0.3, 40, 80, ((84, 604), (1, 149)), 0.339),
    (0.3, 75, 150, ((232, 2208), (15, 509)), 0.249),
    (0.4, 40, 80, ((91, 851), (9, 657)), 0.251),
])
def test_neck_share_populations(a, low, high, counts, states):
    rows = []
    # Modes whose rays miss the mouth by a margin have a negligible neck share.
    for k in range(int(high * np.sin(a)) + 2):
        for sign in (1, -1):
            omega, share = neck_shares(a, k, sign, high)
            defect = np.abs(sign * (-1) ** k * np.exp(-1j * np.pi * omega) - 1j)
            rows += [(w, s, d, (k + 1) ** 2) for w, s, d in zip(omega, share, defect)]
    omega, share, defect, weight = np.array(rows).T
    for cut, expected in zip((0.1, 0.2), counts):
        found = _share(defect, weight, (omega > low) & (share > cut))
        assert found[:2] == expected
        if cut == 0.1:
            assert found[2] == pytest.approx(states, abs=1e-3)


def test_mouth_filter_cutoffs():
    assert [column.shape for column in mouth_filter(0.3, 0.1)] == [(0,)] * 6
    for bad in (0, -1, np.inf, np.nan):
        with pytest.raises(ValueError):
            mouth_filter(0.3, bad)
        with pytest.raises(ValueError):
            neck_shares(0.3, 0, 1, bad)
