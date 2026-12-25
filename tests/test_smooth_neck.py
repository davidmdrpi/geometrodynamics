"""The smooth neck at rest: Einstein's equations, its matter, and the wider necks beside it."""

import math

import numpy as np
import pytest

from geometrodynamics.bulk import smooth_neck as sn
from geometrodynamics.bulk.gauss_bonnet import _riemann


@pytest.fixture(scope="module")
def p():
    return sn.static_neck(0.09, 0.58)


@pytest.mark.parametrize("region", [0, 1, 2])
def test_einsteins_equations_hold_everywhere(p, region):
    """Ricci's tensor from numerical derivatives of the metric, in the hole, in the dust and among the strings"""
    start, end = ((0.0,) + p["ends"])[region:region + 2]
    x = np.array([0.0, 0.4, (start + end) / 2, 0.9, 1.1, 0.3])

    def metric(x):
        f = {name: values[0] for name, values in sn.fields(p, x[2]).items()}
        ring = f["R"] * math.sin(x[3])
        return np.diag([-f["N"], f["W"], 1, f["R"], ring, ring * math.sin(x[4])]) @ np.diag(
            [f["N"], f["W"], 1, f["R"], ring, ring * math.sin(x[4])])
    found = np.diag(np.linalg.inv(metric(x)) @ np.einsum("mamb->ab", _riemann(metric, x, 5e-5 if region else 2e-5)))
    f = {name: values[0] for name, values in sn.fields(p, x[2]).items()}
    flux, dust, strings = 2 * p["q2"] / f["R"] ** 6, sn.GRAVITY * f["dust"] / 4, sn.GRAVITY * f["strings"] / 2
    around = sn.LAMBDA / 2 - flux
    expected = [around - 3 * dust - strings, around + dust - strings, around + dust + strings] + [
        sn.LAMBDA / 2 + flux + dust + strings] * 3
    assert found == pytest.approx(expected, abs=2e-4 * (2 / f["R"] ** 2))
    assert found.sum() == pytest.approx(f["ricci"], abs=2e-3 * (2 / f["R"] ** 2))


@pytest.mark.parametrize("b, flux", [(0.065, 0.44), (0.09, 0.58), (0.14, 0.72)])
def test_all_matter_has_positive_energy_and_the_equator_is_smooth(b, flux):
    p = sn.static_neck(b, flux)
    f = sn.fields(p, np.linspace(0.01 * b, p["ends"][2], 400))
    assert f["dust"].min() >= 0 and f["strings"].min() >= 0 and f["dust"].max() > 1 and f["strings"].max() > 1
    assert abs(f["dR"][-1]) < 1e-9 and np.all(f["dW"][-20:] == pytest.approx(0, abs=1e-12))
    assert p["equator"] == pytest.approx(1, abs=2e-4)
    assert p["light"] == pytest.approx(math.pi / 2, rel=0.13)                 # the neck delays light


def test_a_narrow_neck_is_that_of_flat_space():
    b, flux = 0.01, 0.5
    p = sn.static_neck(b, flux)
    f = sn.fields(p, np.linspace(0.05, 2, 9) * b)
    R = f["R"] / b
    assert (f["N"] / p["lapse"]) ** 2 == pytest.approx((1 - flux / R ** 2) / (1 - flux), rel=2e-3)
    assert (f["W"] / b) ** 2 == pytest.approx((1 - 1 / R ** 2) / (1 - flux), rel=2e-3)
    assert (f["dR"]) ** 2 == pytest.approx((1 - flux / R ** 2) * (1 - 1 / R ** 2), rel=2e-3)
    assert p["circle"] == pytest.approx(b / math.sqrt(1 - flux), rel=0.01)


def test_the_circle_closes_without_an_edge(p):
    """W = l near the neck, so a small circle around it has the length 2 pi l. N and R are even in l there."""
    l = 1e-3 * p["b"]
    near, on = sn.fields(p, l), sn.fields(p, l / 100)
    assert near["W"][0] / l == pytest.approx(1, abs=1e-5) and near["dW"][0] == pytest.approx(1, abs=1e-5)
    assert near["dR"][0] == pytest.approx(0, abs=3e-3) and near["N"][0] == pytest.approx(on["N"][0], rel=1e-5)


def test_wider_necks():
    """A narrow neck with little flux has a low barrier. Beyond it there is one more static neck, of far less energy."""
    (barrier, height), (widest, depth) = sn.barriers(sn.static_neck(0.07, 0.42))
    assert barrier == pytest.approx(1.174, abs=1e-3) and height > 0 > depth and widest > 2
    assert sn.barriers(sn.static_neck(0.15, 0.7)) == []


@pytest.mark.parametrize("b, flux", [(0.005, 0.3321), (0.02, 0.3285), (0.12, 0.2980)])
def test_the_least_flux(b, flux):
    """1/3 in flat space, and less for a wider neck"""
    assert sn.least_flux(b) == pytest.approx(flux, abs=1e-4)


def test_not_every_neck_fits_into_the_volume():
    with pytest.raises(ValueError):
        sn.static_neck(0.5, 0.95)
