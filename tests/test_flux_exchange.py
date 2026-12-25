"""The exchange on the smooth neck: exact derivatives, Einstein's equations along a run, and the transfer."""

import math

import numpy as np
import pytest
from scipy.interpolate import CubicSpline

from geometrodynamics.bulk import smooth_neck as sn
from geometrodynamics.waves.flux_exchange import MovingNeck


@pytest.fixture(scope="module")
def s():
    return MovingNeck(0.12, 0.5)


@pytest.fixture(scope="module")
def large(s):
    return s.run(s.packet(1.0, 0.7), s.time)


@pytest.fixture(scope="module")
def finer():
    s = MovingNeck(0.12, 0.5, waves=64, swings=24, forms=48, cells=(12, 3, 12))
    return s, s.run(s.packet(1.0, 0.7), s.time)


def test_the_rates_are_the_derivatives_of_the_energy(s):
    rng = np.random.default_rng(1)
    parts = s._split(s.packet(1.0, 0.7))
    y = np.concatenate([a + 1e-5 * rng.standard_normal(len(a)) for a in parts])
    parts[0] += 0.01 * np.linalg.pinv(s.s) @ (1 - (s.l[:s.n] / s.l[s.n - 1]) ** 2)
    y[:len(parts[0])] = parts[0]
    slope = np.zeros(len(y))
    for i in range(len(y)):
        step = np.zeros(len(y))
        step[i] = 1e-6 * max(1e-3, abs(y[i]))
        slope[i] = (s.energy(y + step) - s.energy(y - step)) / (2 * step[i])
    q1, p1, q2, p2, q3, p3 = s._split(slope)
    expected = np.concatenate([p1, -q1, p2, -q2, p3, -q3])
    assert np.abs(s.rates(0, y) - expected).max() < 1e-5 * np.abs(expected).max()


def test_the_static_neck_is_at_rest(s):
    """The energy function does not use the static lapse. It has to give the same one, and no force."""
    n, rest = s.n, np.zeros(s.packet(1).size)
    assert s.calculated_lapse == pytest.approx(s.N[:n] / s.metric(rest)["A"], rel=1e-9)
    assert s.metric(rest)["A"] == pytest.approx(np.ones(n), abs=1e-9)
    assert np.abs(s.rates(0, rest)[len(s.swing):2 * len(s.swing)] / s.swing * s.tip).max() < 1e-8


@pytest.mark.parametrize("which", [0, 1])
def test_the_wider_static_necks_are_static_in_the_moving_model(s, which):
    """And their energy is the height of the barrier, or the depth beyond it"""
    b, n = s.b, s.n
    radius, height = sn.barriers(s.neck)[which]
    y = sn._at(radius * b, s.neck["q2"], s.neck["mouth"])
    assert y[2] == pytest.approx(s.neck["circle_at_mouth"], rel=1e-10)
    start, first = sn._tip(radius * b, s.neck["q2"])
    hole = sn.solve_ivp(sn._hole, (start, s.neck["ends"][0] * 1.2), first, args=(s.neck["q2"],), dense_output=True,
                        **sn.RATE)
    l = np.linspace(start, hole.t[-1], 4000)
    W, dW, R, dR = hole.sol(l)[2:6]
    inside = R <= s.neck["mouth"] * 1.01
    z = (R ** 3 * W / s.neck["circle"])[inside]
    ln_R = CubicSpline(z, np.log(R[inside]))
    r, dr = ln_R(s.z[:n]) - s.log_R, ln_R(s.z[:n], 1) * s.dz - s.dlog_R
    nothing, wide = np.zeros(n), [np.zeros(len(s.l))] * 6
    h, rest = s._energy(r, dr, nothing, *wide), s._energy(nothing, nothing, nothing, *wide)
    assert h["H"] - rest["H"] == pytest.approx(height, rel=1e-4)
    force, one = s.s.T @ h["r"] + s.ds.T @ h["dr"], np.abs(s.s.T) @ np.abs(h["r"])
    assert np.abs(force).max() < 1e-4 * one.max()


@pytest.mark.parametrize("b", [0.06, 0.12])
def test_the_radius_is_stable_above_the_least_flux(b):
    """From two separate calculations: the swings of the moving neck, and the size of the circle of static ones"""
    least = sn.least_flux(b)
    below, above = (MovingNeck(b, least + d).swing[0] for d in (-0.002, 0.002))
    assert below < 0 < above and abs(below + above) < 0.05 * above


def test_a_push_makes_the_radius_swing(s):
    y = np.zeros(s.packet(1).size)
    y[0] = 1e-4 / s.tip[0]
    t = 40.3 / math.sqrt(s.swing[0])
    assert math.log(s.radius(s.run(y, t).y[:, -1])) == pytest.approx(1e-4 * math.cos(40.3), abs=3e-6)


def test_einsteins_equations_hold_along_a_run(s, large, finer):
    """Four of them, from the metric alone. A run in which the neck is held fixed violates them."""
    times = [x * s.time for x in (0.3, 0.6, 0.9)]
    for (neck, run), limits in (((s, large), (1e-3, 1e-4, 1e-3, 1e-6)), (finer, (1e-3, 1e-4, 5e-5, 1e-6))):
        left = neck.einstein(run, times)
        assert all(left[name] < limit for name, limit in zip(("circle", "sphere", "momentum", "energy"), limits))

    class Held:
        @staticmethod
        def sol(t):
            y = large.sol(t)
            y[:2 * len(s.swing)] = 0
            return y
    held = s.einstein(Held, times)
    assert held["circle"] > 0.05 and held["momentum"] > 0.1


def test_more_modes_change_little(s, large, finer):
    one, two = (neck.actions(run.y[:, -1])[0] / s.b ** 3 for neck, run in ((s, large), finer))
    assert one == pytest.approx(two, abs=1e-3)


def test_waves_and_detector(s):
    """The waves have nearly BAM's frequencies 3/2, 7/2, 11/2. The detector is bound to the neck."""
    assert s.omega[:3] == pytest.approx([1.5, 3.5, 5.5], abs=0.06)
    assert s.frequency < s.tone[0] < s.mass < s.tone[1]
    weight = s.w * s.form / s.N * s.v[:, 0] ** 2
    assert weight[s.R < 2 * s.b].sum() > 0.8 * weight.sum()


@pytest.mark.parametrize("phase", [0.0, math.pi / 2])
def test_a_small_packet_goes_to_the_detector_and_comes_back(s, phase):
    J, start = 0.01 * s.b ** 3, s.packet(0.01, phase)
    assert np.array(s.actions(start)) / J == pytest.approx([0, 1, 0], abs=1e-12)
    run = s.run(start, 2 * s.time)
    there, back = (np.array(s.actions(run.sol(t))) / J for t in (s.time, 2 * s.time))
    assert there == pytest.approx(np.array(s.actions(s.small_motion(start, s.time))) / J, abs=2e-3)
    assert there[0] > 0.99 and back[0] < 0.01 and back[1] > 0.99
    assert abs(s.energy(run.y[:, -1]) - s.energy(start)) < 1e-7 * s.frequency * J


def test_a_large_packet_opens_a_neck_with_a_low_barrier():
    s = MovingNeck(0.07, 0.42)
    run = s.run(s.packet(10.0), s.time)
    assert run.status == 1 and run.t[-1] < s.time and s.radius(run.y[:, -1]) == pytest.approx(2, abs=1e-6)
