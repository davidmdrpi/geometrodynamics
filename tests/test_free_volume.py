"""The volume that is free to change its size: its shape, its motion, and what the neck keeps."""

import itertools
import math

import numpy as np
import pytest
from numpy.polynomial.legendre import leggauss

from experiments.closure_ledger.kept_action_limits_probe import OneSize
from geometrodynamics.bulk.gauss_bonnet import _riemann
from geometrodynamics.bulk.smooth_neck import GRAVITY, LAMBDA, fields, static_neck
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
        assert expected[0] == pytest.approx(sum(expected) / 4)                          # R^t_t = 0, so it pulls nothing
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


# ---- what could balance the empty volume -----------------------------------------------------------------------------

def test_in_the_hole_the_cosmological_constant_pushes_as_much_as_the_flux_pulls():
    """Along the way out (N' R^3 W)' = -N R^3 W R^t_t. It is zero at the neck, at the mouth, and beyond."""
    for neck in ((0.075, 0.50), (0.105, 0.64), (0.16, 0.66)):
        p = static_neck(*neck)
        l = np.linspace(1e-6, p["ends"][0], 20001)
        x = fields(p, l)
        weight = x["N"] * x["R"] ** 3 * x["W"] / p["circle"]
        pull, push = (np.trapezoid(weight * y, l) for y in (2 * p["q2"] / x["R"] ** 6, LAMBDA / 2))
        assert push == pytest.approx(pull, rel=1e-6) and pull == pytest.approx(neck[1] * neck[0] ** 2, rel=0.25)


def weight(R, dR, slope):
    """kappa times the energy inside the radius R, from the metric there. ``slope`` is that of ln W."""
    return 1.5 * R ** 2 * (1 - dR ** 2) - R ** 3 * slope


def test_the_weight_of_a_neck():
    """In flat space it is (1 + 3 Q) b^2 / 2. With its shell the neck weighs as much as the matter that is missing,
    and q^2 / R^2 more. That is at most 2%. In the last test the matter outside is thinner by just as much.
    """
    b, Q, R = 0.1, 0.6, 100.0
    flux, hole = 1 - Q * b * b / R ** 2, 1 - b * b / R ** 2
    assert weight(R, math.sqrt(flux * hole), b * b / R ** 3 / hole) == pytest.approx((1 + 3 * Q) * b * b / 2, rel=1e-4)
    for neck in ((0.075, 0.50), (0.105, 0.64), (0.16, 0.66)):
        p = static_neck(*neck)
        _, slope, R, dR, _ = p["solutions"][1](p["ends"][1])
        missing, more = 6 * R ** 4 / 4, p["q2"] / R ** 2
        assert weight(R, dR, slope) == pytest.approx(missing + more, rel=1e-3)
        assert more < 0.02 * missing and R == pytest.approx(p["outer"])


def test_a_cosmological_constant_balances_the_volume_at_one_size():
    """L and the weight M of the neck give speed^2 = excess' + L size^2 / 6 + M / (4 size^2), with excess' = -L / 3"""
    s = OneSize(*NECK, detuned=0.8)
    L, M = s.everywhere, (1 + 3 * NECK[1]) * NECK[0] ** 2 / 2
    assert L == pytest.approx(1.5 * M)
    empty = s.start(0.0)
    assert s.speed(empty) == 0 and s.rates(0, empty)[-1] == 0
    for size in (0.8, 1.3, 2.0):
        square = -L / 3 + L * size ** 2 / 6 + M / (4 * size ** 2)
        assert square == pytest.approx(L / 6 * (size - 1 / size) ** 2)
        y = np.append(np.zeros(empty.size - 2), [size, -8 / GRAVITY * size ** 2 * math.sqrt(square)])
        assert s.speed(y) == pytest.approx(math.sqrt(square)) and s.total(y) == pytest.approx(0, abs=1e-12)
        matter = 6 * (1 - L / 3) / size ** 2 + L + 1.5 * M / size ** 4
        assert -einstein(size, math.sqrt(square), 0.0)[0] == pytest.approx(matter, abs=1e-4)
    y, h = some_state(s, 1.4, -0.3), 1e-5
    up, down = (s.total(y + sign * h * np.eye(y.size)[-2]) for sign in (1, -1))
    assert s.rates(0, y)[-1] == pytest.approx(-(up - down) / (2 * h), rel=1e-7)


def test_a_static_space_with_two_necks_needs_more_than_a_wound_field():
    """Along the way out let D = R^3 (N W' - W N'). Einstein's equations for time and for the circle give

        D' = N W R^3 (R^t_t - R^theta_theta) = -kappa N W R^3 (rho + p),

    with the pressure p along the circle. Where the circle closes D is N b^3, and at the equator it is zero if both
    halves are alike. Lambda, the flux through the spheres and a wound field have rho + p = 0. The dust does it all.
    """
    def N(l): return 1 + 0.2 * math.sin(l)
    def W(l): return l * (1 - 0.1 * l)
    def R(l): return 0.4 * math.cosh(l)

    def D(l, h=1e-4):
        return R(l) ** 3 * (N(l) * (W(l + h) - W(l - h)) - W(l) * (N(l + h) - N(l - h))) / (2 * h)

    def metric(x):
        return np.diag([-N(x[1]) ** 2, 1, W(x[1]) ** 2, *(R(x[1]) * np.cumprod([1, *np.sin(x[3:5])])) ** 2])
    x = np.array([0, 0.7, 0.3, 0.9, 1.1, 0.8])
    ricci = np.diag(np.linalg.inv(metric(x)) @ np.einsum("mamb->ab", _riemann(metric, x, 1e-3)))
    slope = (D(0.701) - D(0.699)) / 2e-3
    assert slope == pytest.approx(N(0.7) * W(0.7) * R(0.7) ** 3 * (ricci[0] - ricci[2]), rel=1e-5)

    nodes, weights = leggauss(60)
    for neck in ((0.065, 0.44), (0.09, 0.58), (0.14, 0.72), (0.075, 0.50), (0.105, 0.64), (0.16, 0.66)):
        p = static_neck(*neck)
        (low, high), found = p["ends"][:2], 0
        for a, b in itertools.pairwise(np.linspace(low, high, 9)):
            x = fields(p, (a + b) / 2 + (b - a) / 2 * nodes)
            found += GRAVITY * (b - a) / 2 * weights @ (x["N"] * x["W"] * x["R"] ** 3 * x["dust"])
        assert found == pytest.approx(p["lapse"] * neck[0] ** 3, rel=2e-11)
        tip, equator = fields(p, [1e-9, p["ends"][2]])["dW"]
        assert tip == pytest.approx(1) and equator == pytest.approx(0, abs=1e-9)


def test_a_magnetic_flux_through_radius_and_circle_could_replace_the_dust():
    """It has rho + p = B^2 with the pressure p along the circle."""
    F, flat = np.zeros((6, 6)), np.diag([-1.0, 1, 1, 1, 1, 1])                       # time, radius, circle, sphere
    F[1, 2], F[2, 1] = 0.7, -0.7
    T = F @ flat @ F.T - flat * np.sum((flat @ F @ flat) * F) / 4
    assert T[0, 0] + T[2, 2] == pytest.approx(0.7 ** 2) and T[0, 0] == pytest.approx(0.7 ** 2 / 2)

    # Time x S^2 x S^3 with the radii L and b is an exact solution, for q^2/b^4 = 1/2 and without a wound field.
    b, L = 0.3, 0.7
    constant = 2 / b ** 2 + 1 / (2 * L ** 2)
    second = np.array([-1, 1, 1, -1, -1, -1]) / (2 * L ** 2)                         # kappa T, with kappa B^2 = 1/L^2
    first = 4 * 0.5 / b ** 2 * np.array([-1, -1, -1, 1, 1, 1]) / 2
    assert second[:3] * 0.7 ** 2 * L ** 2 == pytest.approx((T @ flat).diagonal()[:3])
    ricci = np.array([0, 1 / L ** 2, 1 / L ** 2, *3 * [2 / b ** 2]])
    assert constant / 2 + first + second - (first + second).sum() / 4 == pytest.approx(ricci)


def points_on_the_sphere(count=7):
    """Points and weights on S^4 that integrate polynomials exactly, up to the degree 2 count - 1"""
    u, w = leggauss(count)
    psi, phi = np.arange(1, count + 1) * np.pi / (count + 1), np.arange(2 * count) * np.pi / count
    (x, p, z, f), (a, _, b, _) = (np.stack(np.meshgrid(*parts, indexing="ij")).reshape(4, -1)
                                  for parts in ((u, psi, u, phi), (w, psi, w, phi)))
    s, t = np.sqrt(1 - x * x), np.sqrt(1 - z * z)
    points = x, s * np.cos(p), s * np.sin(p) * z, s * np.sin(p) * t * np.cos(f), s * np.sin(p) * t * np.sin(f)
    weights = a * b * (1 - x * x) * np.sin(p) ** 2
    return np.array(points).T, weights / weights.sum()


def second_variation(parity):
    """Eigenvalues of the second variation of (1/2) int |dn|^2 on S^4 around the wound field n(x) = x.

    It is int |grad V|^2 - 3 |V|^2 for a tangent field V. Here V is the tangent part of a polynomial up to degree 2,
    with V(-x) = V(x) for ``parity`` 0 and V(-x) = -V(x) for 1.
    """
    x, weights = points_on_the_sphere()
    root, one = np.sqrt(weights)[:, None], np.eye(5, dtype=int)
    turn, fields, slopes = one - x[:, :, None] * x[:, None, :], [], []
    for p in itertools.product(range(3), repeat=5):
        if sum(p) > 2 or sum(p) % 2 != parity:
            continue
        f = np.prod(x ** p, axis=1)
        df = np.stack([p[k] * np.prod(x ** np.maximum(p - one[k], 0), axis=1) for k in range(5)], axis=1)
        along = np.einsum("aij,aj->ai", turn, df)
        for i in range(5):
            fields.append((root * f[:, None] * turn[:, :, i]).ravel())
            slope = turn[:, :, i, None] * along[:, None, :] - (f * x[:, i])[:, None, None] * turn
            slopes.append((root * slope.reshape(len(x), -1)).ravel())
    V, D = np.array(fields), np.array(slopes)
    size, base = np.linalg.eigh(V @ V.T)
    base = base[:, size > 1e-9] / np.sqrt(size[size > 1e-9])
    return np.linalg.eigvalsh(base.T @ (D @ D.T - 3 * V @ V.T) @ base)


def test_bams_rule_excludes_the_only_unstable_shape_of_the_wound_field():
    """Gravity is left out. The known spectra k (k + 3) - 6 and (k + 1) (k + 2) - 6 for k = 1, 2, ... have only one
    negative value, for the gradients of degree 1. They draw the field towards one point, and are even under x -> -x.
    """
    even, odd = (np.unique(second_variation(parity).round(8), return_counts=True) for parity in (0, 1))
    assert even[0] == pytest.approx([-2, 6, 12]) and list(even[1]) == [5, 35, 30]
    assert odd[0] == pytest.approx([0, 4]) and list(odd[1]) == [10, 14]                   # 0: the field is only turned


def test_bams_map_at_one_neck_leaves_one_unstable_shape():
    """This map turns the four directions around the line through both necks, and the field with them."""
    turn, x = np.diag([1, -1, -1, -1, -1]), points_on_the_sphere(3)[0]

    def allowed(c):
        field = c - (x @ c)[:, None] * x
        turned = c - (x @ turn @ c)[:, None] * (x @ turn)
        return np.allclose(turned, field @ turn)
    assert [allowed(c) for c in np.eye(5)] == [True, False, False, False, False]


# ---- what the neck keeps ---------------------------------------------------------------------------------------------

def test_a_run_says_how_it_ended(s):
    y = s.start(1.0)
    early, there, free = s.follow(y, 3.0, 2.0), s.follow(y, 1e4, 1.05), s.follow(y, 3.0)
    assert not early.opened and not early.arrived and early.t[-1] == 3 and early.y[-2, -1] < 1.1
    assert not there.opened and there.arrived and there.y[-2, -1] == pytest.approx(1.05)
    assert not free.opened and not free.arrived and free.t[-1] == 3
    broad = FreeVolume(0.075, 0.50, detuned=0.8)
    lost = broad.follow(broad.start(30.0), 1e4, 2.0)
    assert lost.opened and not lost.arrived and lost.y[-2, -1] < 2


def test_the_neck_keeps_a_large_packet(s, run):
    assert run.y[-2, -1] == pytest.approx(2) and run.arrived and not run.opened
    shares = [s.shares(run.sol(t)) for t in np.linspace(0, run.t[-1], 200)]
    sizes = np.array([run.sol(t)[-2] for t in np.linspace(0, run.t[-1], 200)])
    kept = np.array([x.kept for x in shares])
    assert kept[0] < 1e-9 and shares[0].waves[0] == pytest.approx(1) and kept[sizes > 1.8].min() > 0.9
    assert np.max(np.abs([s.total(run.sol(t)) for t in np.linspace(0, run.t[-1], 50)])) < 1e-5 * s.frequency * s.b ** 3
    assert np.all(np.diff(sizes) > 0) and s.speed(run.y[:, -1]) < s.speed(run.y[:, 0]) / 2


def test_nothing_is_hidden_between_the_steps_of_the_solver(s, run):
    def radius(states):
        return np.exp(s.tip @ np.asarray(states)[:len(s.swing)])
    steps = radius(run.y)
    between = radius(np.stack([run.sol(t) for a, b in zip(run.t, run.t[1:]) for t in np.linspace(a, b, 7)[1:-1]], 1))
    assert steps.min() - between.min() < 2e-4 > between.max() - steps.max()
    left = np.max(np.abs([s.total(run.sol(t)) for t in np.linspace(0, run.t[-1], 1500)]))
    assert left < 1e-5 * s.frequency * s.b ** 3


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
