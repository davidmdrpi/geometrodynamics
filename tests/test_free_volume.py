"""The volume that is free to change its size: its shape, its motion, and what the neck keeps."""

import math

import numpy as np
import pytest

from geometrodynamics.bulk.gauss_bonnet import _riemann
from geometrodynamics.bulk.smooth_neck import GRAVITY
from geometrodynamics.waves.flux_exchange import MovingNeck
from geometrodynamics.waves.free_volume import FreeVolume

NECK = (0.14, 0.72)


@pytest.fixture(scope="module")
def s():
    return FreeVolume(*NECK, detuned=0.8)


@pytest.fixture(scope="module")
def run(s):
    """A large packet, while the volume doubles its size"""
    return s.follow(s.start(1.0), 1e4, 2.0)


def some_state(s, size, push):
    rng = np.random.default_rng(3)
    return np.append(1e-2 * rng.normal(size=s.start(1.0).size - 2), [size, push])


# ---- the volume ------------------------------------------------------------------------------------------------------

@pytest.mark.parametrize("shape", ["gap", "stretched"])
@pytest.mark.parametrize("size", [1.0005, 1.3, 2.3])
def test_the_rates_are_the_derivatives_of_the_energy(shape, size):
    s = FreeVolume(*NECK, detuned=0.8, shape=shape, excess=0.01)
    for up, down, slope in zip(s.volume(size + 1e-6)[0], s.volume(size - 1e-6)[0], s.volume(size)[1]):
        assert (up - down) / 2e-6 == pytest.approx(slope, abs=1e-7 * (1 + np.abs(slope).max()))
    y, h = some_state(s, size, -0.3), 1e-5
    by = np.array([(s.total(y + h * e) - s.total(y - h * e)) / (2 * h) for e in np.eye(y.size)])
    parts = np.split(by, np.cumsum([len(x) for x in (s.swing, s.swing, s.omega, s.omega, s.tone, s.tone)] + [1]))
    turned = np.concatenate([x for a, b in zip(parts[::2], parts[1::2]) for x in (b, -a)])
    assert s.rates(0, y) == pytest.approx(turned, abs=1e-7 * np.abs(turned).max())


def test_a_held_volume_is_the_one_of_the_last_test():
    s, old = FreeVolume(*NECK, fixed=True), MovingNeck(*NECK, waves=24, swings=4, forms=20)
    y = s.start(1.0, 0.4, alone=True)
    assert y[:-2] == pytest.approx(old.packet(1.0, 0.4), abs=1e-10) and list(y[-2:]) == [1, 0]
    m, x, z = s.modes(1.0), s.follow(y, s.time, accuracy=1e-9).y[:, -1], old.run(y[:-2], s.time).y[:, -1]
    assert x[:-2] == pytest.approx(z, abs=1e-6 * np.abs(y).max()) and list(x[-2:]) == [1, 0]
    assert m.waves == pytest.approx(old.omega, rel=1e-8) and m.dressed == pytest.approx(old.dressed, rel=1e-8)
    assert s.shares(x).detector * s.b ** 3 == pytest.approx(old.actions(z)[0], rel=1e-5)


@pytest.mark.parametrize("size", [1.0, 1.4, 2.6])
def test_the_shape_has_a_gap_with_a_constant_mass(s, size):
    """R'^2 = 1 - r^4 / R^2 in the gap, and a unit sphere times ``size`` beyond it"""
    (A, F, mu), _ = s.volume(size)
    R, slope = (s.R[s.n:] * F)[s.outside], np.diff
    way = np.cumsum(np.append(0, slope(s.l[s.n:][s.outside]) * (A[s.outside][1:] + A[s.outside][:-1]) / 2))
    middle, found = (R[1:] + R[:-1]) / 2, slope(R) / slope(way)
    r = s.neck["outer"]
    near, far = R[1:] < r * math.sqrt(size), R[:-1] > r * math.sqrt(size)
    assert found[near] ** 2 == pytest.approx(1 - r ** 4 / middle[near] ** 2, abs=5e-3)
    assert found[far] ** 2 == pytest.approx(1 - middle[far] ** 2 / size ** 2, abs=5e-3)
    assert R.max() == pytest.approx(size, rel=2e-3) and near.any() == (size > 1)
    assert mu[s.outside][far.argmax() + 15:] == pytest.approx(9 / 4 / size ** 2, rel=4e-3)
    assert np.all(mu[~s.outside] == s.mu[s.n:][~s.outside])                                # the shell does not change


def test_the_waves_follow_bams_rule_at_every_size(s):
    """3/2, 7/2 and 11/2 over the size. The detector keeps its frequency."""
    first = s.modes(1.0).detector
    for size in (1.0, 1.5, 2.0, 3.5):
        m = s.modes(size)
        assert size * m.waves[:3] == pytest.approx([1.5, 3.5, 5.5], rel=0.02)
        assert m.detector == pytest.approx(first, rel=0.01)
    a, g, slope = s.crossing()
    m = s.modes(a)
    assert m.waves[0] == pytest.approx(m.detector, abs=1e-8) and slope == pytest.approx(1.5 / a ** 2, rel=0.05)
    assert m.normal[1] - m.normal[0] == pytest.approx(2 * g, rel=0.05)


# ---- what moves it ---------------------------------------------------------------------------------------------------

def einstein(size, speed, acceleration, W=0.3):
    """Diagonal of Einstein's tensor for -dt^2 + size(t)^2 dOmega_4^2 + W^2 dtheta^2, from numerical derivatives"""
    def metric(x):
        a, rings = size + speed * x[0] + acceleration * x[0] ** 2 / 2, np.cumprod(np.sin(x[2:5]))
        return np.diag([-1, W ** 2, a * a, *(a * rings) ** 2])
    x = np.array([0.0, 0.4, 0.9, 1.1, 0.8, 0.3])
    ricci = np.linalg.inv(metric(x)) @ np.einsum("mamb->ab", _riemann(metric, x, 1e-3))
    return np.diag(ricci) - np.trace(ricci) / 2


@pytest.mark.parametrize("excess", [0.0, 0.04])
def test_a_wound_field_lets_an_empty_volume_coast(excess):
    """n(x) = x maps the volume once around a sphere of the field: T_ab = f^2 (d_a n d_b n - g_ab (d n)^2 / 2).

    With kappa f^2 = 3 (1 + excess) this is an exact solution for the speed sqrt(excess) at every size. The circle
    needs no further support.
    """
    for size in (1.0, 1.7):
        square = 3 * (1 + excess) / size ** 2                                           # kappa f^2 / size^2
        expected = [-2 * square, -2 * square] + 4 * [square - 2 * square]
        assert einstein(size, math.sqrt(excess), 0.0) == pytest.approx(expected, abs=1e-4)
        assert 2 * square == pytest.approx((1 + excess) * 6 / size ** 2)                # the density in free_volume.py
    s = FreeVolume(*NECK, excess=excess)
    empty = s.start(0.0)
    end = s.follow(empty, 5.0).y[:, -1]
    assert s.speed(empty) == pytest.approx(math.sqrt(excess)) == s.speed(end)
    assert end[-2] == pytest.approx(1 + 5 * math.sqrt(excess), abs=1e-6)


@pytest.mark.parametrize("excess, size", [(0.0, 1.0), (0.01, 1.6)])
def test_a_packet_moves_the_volume_as_einsteins_equations_demand(excess, size):
    """Energy and pressure of a packet, spread over the volume, against Einstein's tensor for this motion"""
    s = FreeVolume(*NECK, detuned=0.8, excess=excess)
    y = s.start(30.0, 0.7, size=size)
    speed, push = s.rates(0, y)[-2:]
    acceleration = -GRAVITY / 8 * (push / size ** 2 - 2 * y[-1] * speed / size ** 3)
    found = einstein(size, speed, acceleration)
    matter, half = 6 * (1 + excess) / size ** 2, 2 / 3 * size ** 4                      # of one half of the volume
    m = s.modes(size)
    assert abs(s.total(y)) < 1e-15 and s.load(y) == pytest.approx(
        30 * s.b ** 3 * m.normal[m.is_wave[0].argmax()], rel=0.05)
    assert -found[0] == pytest.approx(matter + GRAVITY * s.load(y) / half, abs=1e-4 * matter)
    assert -found[0] - matter > 0.003
    s.rates(0, y)
    assert found[2:] == pytest.approx(-matter / 2 - GRAVITY * s.strain * size / 4 / half, abs=1e-4 * matter)


def test_an_empty_balanced_volume_is_at_rest_but_not_with_a_packet(s):
    assert s.speed(s.start(0.0)) == 0 and s.speed(s.start(0.0, size=1.7)) == 0
    slow, fast = s.start(0.1), s.start(10.0)
    assert 0 < s.speed(slow) == pytest.approx(s.speed(fast) / 10, rel=1e-3)
    assert s.speed(slow) == pytest.approx(math.sqrt(GRAVITY * s.load(slow)) / 2)
    assert s.speed(s.start(0.1, outwards=False)) == -s.speed(slow)
    heavy = s.start(0.1, weight=0.01)
    assert s.speed(heavy) == pytest.approx(math.sqrt(GRAVITY * (s.load(slow) + 0.01)) / 2)
    with pytest.raises(ValueError):
        FreeVolume(*NECK, excess=-0.01).start(0.1)


# ---- what the neck keeps ---------------------------------------------------------------------------------------------

def test_the_neck_keeps_a_large_packet(s, run):
    assert run.y[-2, -1] == pytest.approx(2) and not run.opened
    shares = [s.shares(run.sol(t)) for t in np.linspace(0, run.t[-1], 200)]
    sizes = np.array([run.sol(t)[-2] for t in np.linspace(0, run.t[-1], 200)])
    kept = np.array([x.kept for x in shares])
    assert kept[0] < 1e-9 and shares[0].waves[0] == pytest.approx(1) and kept[sizes > 1.8].min() > 0.9
    assert max(abs(s.total(run.sol(t))) for t in np.linspace(0, run.t[-1], 50)) < 1e-5 * s.frequency * s.b ** 3
    assert np.all(np.diff(sizes) > 0) and s.speed(run.y[:, -1]) < s.speed(run.y[:, 0]) / 2


def test_the_shape_of_the_volume_hardly_matters(s, run):
    other = FreeVolume(*NECK, detuned=0.8, shape="stretched")
    end = other.follow(other.start(1.0), 1e4, 2.0)

    def mean(neck, x):
        return np.mean([neck.shares(x.sol(t)).kept for t in np.linspace(0.8, 1, 60) * x.t[-1]])
    assert mean(other, end) == pytest.approx(mean(s, run), abs=0.04)


def test_the_shares_are_those_of_uncoupled_swings(s):
    """In a held volume the common swings do not mix, and together they have all of the action."""
    held = FreeVolume(*NECK, detuned=0.8, fixed=True)
    y = held.start(1e-4, 0.3, size=1.25, alone=True)
    m = held.modes(1.25)
    first, last = (held.shares(x, m) for x in (y, held.follow(y, 30.0, accuracy=1e-9).y[:, -1]))
    assert first.alone[0] == pytest.approx(1e-4) and first.detector == pytest.approx(0, abs=1e-12)
    assert last.kept == pytest.approx(first.kept, rel=1e-3) and last.waves[0] == pytest.approx(first.waves[0], rel=1e-3)
    assert first.kept + first.waves[0] == pytest.approx(1e-4, rel=0.02) and 0.1 < first.kept * 1e4 < 0.9


def test_a_volume_that_falls_back_ends_at_its_first_size(s):
    back = FreeVolume(*NECK, detuned=0.8, excess=-GRAVITY * s.frequency * s.b ** 3 / 4 / 1.05 ** 2)
    x = back.follow(back.start(1.0), 1e4, 1.0)
    assert x.y[-2, -1] == pytest.approx(1) and 1.08 < x.y[-2].max() < 1.13
    assert back.speed(x.y[:, -1]) == pytest.approx(-back.speed(x.y[:, 0]), rel=0.05)
