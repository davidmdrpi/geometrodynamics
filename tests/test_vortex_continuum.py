"""Replay whole-slice analytic bounds, including rejection checks."""
from fractions import Fraction as Q
import json
import shutil

import pytest

from experiments.vortex_continuum import certificate as cert


@pytest.fixture(scope="module")
def inputs(tmp_path_factory):
    if not shutil.which("g++"):
        pytest.skip("C++20 required for the interval proof")
    tmp = tmp_path_factory.mktemp("continuum")
    return (cert.launch.build(tmp), cert.build(tmp),
            json.loads((cert.launch.HERE/"data.json").read_text()))


@pytest.mark.parametrize("phase", (0, 1))
def test_full_slab(inputs, phase):
    row = cert.verify(*inputs, phase)
    archive = json.loads((cert.HERE/"bounds.json").read_text())[phase]
    assert row == archive
    assert row["through"] == 1/256 and row["image_ratio"] < 1
    assert row["axis"]["r"]["rate_min"] > .00019
    assert row["axis"]["w"]["rate_min"] > .00049
    assert row["axis"]["r"]["log_gain_min"] > 4e-6
    assert row["fields"]["r"]["explicit_q_error"] < 6e-6
    assert set(row["fields"]) == set(cert.NAMES)
    for field in row["fields"].values():
        assert 0 < field["q_tail"] < 2.9e-7
        assert 0 < field["v_tail"] < 3.2e-8
        assert field["explicit_q_error"] >= field["affine_error"] > 0
        assert field["explicit_v_error"] >= field["velocity_error"] > 0


def test_reject_overreach(inputs):
    _, binary, data = inputs
    # The early Galerkin comparator is outside the continuum majorant.
    with pytest.raises(ValueError, match="positive denominator"):
        cert.majorant(binary, data, 0, Q(3, 32), 3)
    with pytest.raises(ValueError, match="radii"):
        cert.majorant(binary, data, 1, Q(0), 4)
    with pytest.raises(ValueError, match="wave majorant|exponential range|endpoint overflow"):
        cert.majorant(binary, data, 1, cert.RADIUS, 2)


def test_speed_gate():
    proof = dict(image=Q("1e-6"), lip=Q(".1"), velocity_shift=Q("1e-5"),
                 speed2_low=Q(".0061")**2, speed2_high=Q(".0061")**2)
    cert.check_launch(proof)
    for key, value in (("speed2_low", ".000036"), ("speed2_high", ".00004"),
                       ("velocity_shift", ".00005"), ("image", ".000003"), ("lip", "1")):
        with pytest.raises(ValueError, match="initial hypotheses"):
            cert.check_launch(dict(proof, **{key: Q(value)}))


@pytest.mark.parametrize("phase", (0, 1))
def test_absolute_acceleration_control(phase):
    """Independent numerical check in the perturbation variables of #450."""
    from types import SimpleNamespace

    import numpy as np
    from scipy.interpolate import CubicSpline

    from experiments.vortex_background.reference import space
    from experiments.vortex_launch.compare import profiles
    from geometrodynamics.waves.vortex_energy import Coordinate, Samples

    data = json.loads((cert.launch.HERE/"data.json").read_text())
    ell, q, v, _ = profiles(data, phase)
    p = space()
    coord = Coordinate(p)
    grid, _ = Samples.monitor(SimpleNamespace(n=128, p=p, coord=coord))
    y, rates = CubicSpline(ell, np.stack([q, v]), axis=-1)(grid.ell)
    acc = grid.rhs(y, rates)
    ratio = grid.W*coord.speed/coord.theta(grid.ell)
    acc[4] *= ratio**2
    acc[5] *= ratio
    row = json.loads((cert.HERE/"bounds.json").read_text())[phase]
    for i, name in enumerate(cert.NAMES):
        assert np.max(abs(acc[i])) < row["fields"][name]["H0"]
