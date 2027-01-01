"""Solver checks and regression tests for the registered returns."""
import json

import numpy as np
import pytest

from experiments.maxwell_returns import solver, run


def test_traveling_modes_and_two_ways_to_cross():
    n, period, frames = 512, 5., 120
    x, _ = solver.samples(n, period)
    v = np.zeros((frames+1, 2, n//4+1))
    v[:, 0] = 1600
    z = np.empty((2, 4, n))
    k = 2*np.pi*14/period
    w = np.sqrt(k*k+1600)
    for j, sign in enumerate((1, -1)):
        mode = np.exp(-1j*sign*k*x)
        pair = np.array([mode, -1j*w*mode])
        z[:, 2*j], z[:, 2*j+1] = pair.real, pair.imag
    rec = solver.evolve(period, v, z)
    assert not rec[:, :, 3].any()
    for j, sign in enumerate((1, -1)):
        e, q, half, _, left, right, back, incoming, pole, cut, mid, other = rec[-1, j]
        np.testing.assert_allclose([e, q, half], [period*w*w, period*w, .5*period*w],
                                   rtol=1e-11)
        charge_flow = sign*k*frames*.001
        np.testing.assert_allclose([mid, cut, other], charge_flow, rtol=1e-11)
        np.testing.assert_allclose([left-back, incoming-right, pole], w*charge_flow, rtol=1e-11)
        assert min(left, back) == min(right, incoming) == 0.


def test_changing_uniform_potential_adds_energy_but_no_charge():
    n, period = 128, 6.
    t = np.arange(501)/1000
    medium = np.empty((len(t), 2, n//4+1))
    medium[:, 0] = (40+t[:, None])**2
    medium[:, 1] = 2*(40+t[:, None])
    z = np.zeros((2, 4, n))
    z[0, 0] = z[0, 2] = 1.
    z[1, 1], z[1, 3] = -40., 40.
    rec = solver.evolve(period, medium, z)
    np.testing.assert_allclose(rec[:, :, 0]-rec[0, :, 0], rec[:, :, 3], atol=1e-8)
    assert rec[-1, 0, 3] > 100.
    np.testing.assert_allclose(rec[:, 0, 1], 240., atol=1e-10)
    np.testing.assert_allclose(rec[:, 1, 1], -240., atol=1e-10)
    assert abs(rec[:, :, 4:]).max() < 1e-9
    with pytest.raises(ValueError, match="invalid"):
        solver.evolve(period, medium, z[:, :, 1:])


def test_optical_reconstruction_and_zero_support():
    rng = np.random.default_rng(77)
    modes = rng.normal(size=(5, 2, 7))*.001
    n = 1024
    x, index = solver.samples(n, run.PERIOD)
    base = run.potential(0*modes, n)
    medium = run.potential(modes, n)
    wave = np.cos(4*np.pi/run.PERIOD*np.outer(np.arange(7), x))
    np.testing.assert_allclose(medium[:, 0, index], base[:, 0, index]*np.exp(2*modes[:, 0]@wave))
    np.testing.assert_allclose(medium[:, 1, index], 2*medium[:, 0, index]*(modes[:, 1]@wave),
                               atol=1e-10)
    z = solver.launch(run.PERIOD, n, base[0, 0])
    assert not np.any(z[:, :, x < .30])


@pytest.mark.parametrize("factor, expected", [
    (-3, "reversed"), (.1, "largely canceled"), (.5, "partly canceled"),
    (1, "preserved"), (3, "amplified"), (1.25, None), (-.25, None)])
def test_contrast_and_margins(factor, expected):
    from experiments.maxwell_returns import score
    for sign in (1, -1):
        x = sign*np.array([.0010001, .001])
        assert score.classify(factor*x, x, 1e-8, 1e-8) == expected
        assert score.classify(factor*x, x*.05, 1e-8, 1e-8) is None
        assert score.classify(factor*x, x, .001, 1e-8) is None
        assert score.classify(x*np.array([2., 1.]), x, 0, 0) is None


def test_returns_require_inward_power_for_each_phase():
    from experiments.maxwell_returns import score
    err = [1e-6]*2
    assert score.encounter(np.array([[.2, .2], [.1, .1]]), err) is True
    assert score.encounter(np.array([[.2, .2], [.0, .0]]), err) is False
    assert score.encounter(np.array([[.2, .2], [.009, .011]]), err) is None


def test_plane_wave_near_the_actual_frequency():
    n, period = 1024, 1.28
    x, _ = solver.samples(n, period)
    k = 2*np.pi*140/period
    w = 755.
    mode = np.exp(-1j*k*x)
    medium = np.zeros((301, 2, n//4+1))
    medium[:, 0] = w*w-k*k
    z = np.zeros((2, 4, n))
    z[:, 0], z[:, 1] = np.array([mode, -1j*w*mode]).real, np.array([mode, -1j*w*mode]).imag
    rec = solver.evolve(period, medium, z)
    np.testing.assert_allclose(rec[-1, 0, [4, 7, 8]], w*k*.3, rtol=2e-9)
    np.testing.assert_allclose(rec[-1, 0, 9:], k*.3, rtol=2e-9)
    assert not rec[:, 1].any()


def test_no_conclusion_across_a_failed_history():
    from experiments.maxwell_returns import score
    data = json.loads((score.HERE/"rk4.json").read_text())
    result = score.summarize(data)
    assert result["times"][-1] == 16067
    assert result["reversal"] is None
    assert all(len(r["windows"]) == 1 for r in result["results"])
    data["background"]["plus"]["grids"][0]["failed_sample"] = None
    with pytest.raises(ValueError, match="invalid shape"):
        score.summarize(data)


def test_archive_rejects_corrupt_returns():
    from experiments.maxwell_returns import score
    data = json.loads((score.HERE/"returns.json").read_text())
    case = data["rows"]["plus"][1]
    case["samples"][0][6][2] += 1e-6
    with pytest.raises(ValueError, match="conservation"):
        score.summarize(data)
    case["samples"][0][6][2] -= 1e-6
    case["samples"][0][6][8] += .002
    with pytest.raises(ValueError, match="wave refinement"):
        score.summarize(data)
    case["samples"][0][6][8] -= .002
    case["peaks"][1][-1][0] = .00016
    with pytest.raises(ValueError, match="conservation"):
        score.summarize(data)


def test_two_completed_returns_and_distinct_inventory():
    from experiments.maxwell_returns import score
    data = json.loads((score.HERE/"returns.json").read_text())
    result = score.summarize(data)
    assert result["reversal"] and result["no_common_growth"]
    assert result["energy_control"]["times"][-1] == score.END
    for case, expected in zip(result["results"], (["amplified", "amplified"],
                                                  ["preserved", "reversed"]), strict=True):
        windows = case["windows"]
        assert all(w["encounter"] for w in windows)
        assert [w["transport"]["cut_energy"]["outcome"] for w in windows] == expected
        assert not case["sustained"]
    far = result["results"][1]["windows"][1]["transport"]
    assert far["cut_charge"]["cumulative"] < 0
    assert far["pole_charge"]["cumulative"] < 0 < far["left_inventory"]["cumulative"]
