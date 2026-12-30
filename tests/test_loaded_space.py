"""A closed space at rest with a packet inside: is it at rest, are the starts exact, and does the evolution hold?"""

import functools
import itertools

import numpy as np
import pytest
from scipy.integrate import solve_ivp

from experiments.closure_ledger import loaded_space_probe as probe
from geometrodynamics.bulk.two_flux_evolution import Radial
from geometrodynamics.waves import loaded_space as loaded
from geometrodynamics.waves.vortex_energy import Coordinate

# Neither is one of the registered spaces. The first one falls apart if it is empty, the second one is then at rest
SPACES, LOAD = {"open": (0.10, 0.80, 3.0, 0.3862), "closed": (0.10, 0.70, 3.0, 0.5308)}, 0.2


@functools.lru_cache(None)
def space(name="open"):
    probe.SPACES[name] = SPACES[name]
    try:
        return probe.space(name)
    finally:
        del probe.SPACES[name]


@functools.lru_cache(None)
def model(n=40):
    return loaded.Loaded(space(), n).rest(LOAD * b3())


def b3():
    return SPACES["open"][0] ** 3


# ---- at rest ---------------------------------------------------------------------------------------------------------

def test_the_equation_that_is_not_used_holds():
    for m in (model(), model(48)):
        assert m.left < 2e-8 and abs(m.axis(m.still)) < 1e-11 and abs(m.eq[1] @ m.still[1]) < 1e-11
    assert model().fluxes == pytest.approx(model(48).fluxes, rel=2e-6)
    assert model().fluxes == pytest.approx((-0.0018664, -0.0207878), rel=1e-4)
    assert [x.real for x in model(48).slow] == pytest.approx([0.022061, 0.057864], rel=1e-4)


def test_an_error_in_the_stress_would_show(monkeypatch):
    """With a force that is wrong by 1% a space at rest is still found, but the unused equation fails by as much"""
    right = loaded.Loaded.stress

    def wrong(*arguments):
        force, energy = right(*arguments)
        return 1.01 * force, energy
    monkeypatch.setattr(loaded.Loaded, "stress", wrong)
    assert loaded.Loaded(space(), 40).rest(0.1 * b3()).left == pytest.approx(0.01, rel=0.1)


def test_the_mean_stress_is_that_of_the_full_equations():
    """The stress is quadratic, so three phases of each of the two swings give its exact mean"""
    m, J = model(), LOAD * b3()
    T, w = m.packet.basis(m.nodes), m.packet.tone[:2]
    total = [0, 0]
    turns = 2 * np.pi * np.arange(3) / 3
    for phases in itertools.product(turns, turns):
        y, v = m.still.copy(), np.zeros_like(m.still)
        y[6:] = (m.packet.normal[:, :2] @ (np.sqrt(J / w) * np.cos(phases))).reshape(2, -1) @ T.T
        v[6:] = (m.packet.normal[:, :2] @ (-np.sqrt(J * w) * np.sin(phases))).reshape(2, -1) @ T.T
        for i, f in enumerate((m.rhs(y, v)[:3], m.rhs(y, v, True)[0])):
            total[i] = total[i] + f / 9
    empty = m.rhs(m.still, 0 * m.still)[:3], m.rhs(m.still, 0 * m.still, True)[0]
    force, energy = m.stress(m.still, m.packet, np.diag(J / 2 / w), np.diag(J / 2 * w))
    size = np.abs(force).max()
    np.testing.assert_allclose(total[0] - empty[0], force, atol=1e-9 * size)
    np.testing.assert_allclose(total[1] - empty[1], energy, atol=1e-9 * size)
    assert np.abs(total[0]).max() < 1e-8 * size                                      # and the mean force is zero


def test_the_packets_swings_belong_to_the_space_at_rest():
    m = model(48)
    T = m.packet.basis(m.nodes)
    for omega, shape in zip(m.packet.tone[:2], m.packet.normal.T[:2]):
        y = np.zeros_like(m.still)
        y[6:] = shape.reshape(2, -1) @ T.T
        linear = (m.rhs(m.still + 1e-20j * y, 0 * y)[6:]).imag / 1e-20
        np.testing.assert_allclose(linear, -omega ** 2 * y[6:], atol=2e-4 * np.abs(y[6:]).max())


def test_the_range_ends_where_the_slow_swings_say():
    m = loaded.Loaded(space(), 40)
    low, high = m.span()
    assert (low, high) == pytest.approx((0.0755, 0.3392), abs=5e-4)
    slow = {j: m.rest(j * b3()).slow for j in (low - 0.01, low + 0.01, high - 0.01, high + 0.01)}
    grows = [bool(np.abs(z.imag).max() > 1e-6) for z in slow.values()]
    assert grows == [True, False, False, True]
    below, above = slow[low - 0.01], slow[high + 0.01]
    assert np.abs(below[0].real) < 1e-9 < 1e-3 < abs(below[0].imag)                # one grows without swinging
    assert above[0] == pytest.approx(np.conj(above[1])) and above[0].real > 0.04         # and here two together


def test_the_second_state_at_rest():
    m = loaded.Loaded(space(), 48).rest(LOAD * b3())
    fluxes, z = m.fluxes, m.start[1]
    circle, more = m.rim()
    assert (circle, more) == pytest.approx((0.1207, 6.329e-4), rel=3e-3) and m.fluxes == fluxes

    def left(u):                                                    # the same state from a rough guess, without a path
        return m.settle(np.r_[u[:2], fluxes], z, (LOAD + u[2] / 1000) * b3())[:3]
    u = np.array([0.1, 0.02, 0.5])
    for _ in range(12):
        slope = np.stack([left(u + e)[0][:3] - left(u - e)[0][:3] for e in 1e-6 * np.eye(3)], 1) / 2e-6
        u = u - np.linalg.solve(slope, left(u)[0][:3])
    y = left(u)[2]
    assert (m.eq[1] @ y[1], u[2] / 1000) == pytest.approx((circle, more), rel=1e-6)


# ---- vibrations ------------------------------------------------------------------------------------------------------

def test_only_true_vibrations_take_something():
    """A mere change of the coordinates swings with whole numbers of half waves of light from the neck to the equator"""
    speed, part = model(48).vibrations()
    assert speed == pytest.approx([1.725066, 1.960241, 3.101615, 3.136524, 3.450131, 4.037374], abs=2e-6)
    mere = np.array([1, 0, 0, 0, 1, 0], bool)
    assert speed[mere] == pytest.approx(2 * Coordinate(space()).speed * np.array([1, 2]), abs=1e-6)
    assert np.abs(part[mere]).max() < 1e-10 and part[~mere].min() > 5e-6
    assert part.sum() == pytest.approx(0.0600, abs=2e-4)
    assert part.sum() == pytest.approx(model(40).vibrations()[1].sum(), rel=1e-4)


def test_the_motion_drives_a_vibration_about_as_much_as_expected():
    """The full equations, projected on the vibration that should take most. The estimate leaves out that the three
    frequencies of the packet act together"""
    m = model()
    speed, part = m.vibrations()
    i, size, zero = np.argmax(part.sum(1)), 6 * m.n, np.zeros_like(m.still)
    values, vectors = np.linalg.eig(m.matrix[:size, :size])
    k = np.argmin(np.abs(np.sqrt(-values.astype(complex)) - speed[i]))
    read, wave = np.linalg.inv(vectors)[k].real, np.concatenate([vectors[:, k].real.reshape(6, -1), zero[:2]])
    action = m._support_energies(zero, wave)[0] * speed[i] / (2 * loaded.K * m.circle)            # for the size 1
    y, v = [x[..., None] for x in m.solve(m.matched(), 0.0)[:2]]
    s, taken = loaded.Stepper(m, 0.2), []
    for _ in range(int(2.2 * m.packet.time / 0.2)):
        y, v, good = s.step(y, v)
        a, b = read @ (y[:6, :, 0] - m.still[:6]).ravel(), read @ v[:6, :, 0].ravel() / speed[i]
        taken.append(2 * action * (a * a + b * b) / m.load)
        assert good.all()
    assert max(taken[:20]) < 2e-3 and max(taken) == pytest.approx(part[i].sum(), rel=0.4)


# ---- starts ----------------------------------------------------------------------------------------------------------

@pytest.mark.parametrize("phase", [0.0, np.pi / 2])
def test_starts_satisfy_the_constraints(phase):
    m = model()
    for y, v in (m.solve(m.matched(phase), phase)[:2], m.launch((LOAD + 1e-3) * b3(), phase, 1),
                 m.launch((LOAD - 1e-3) * b3(), phase, -1)):
        energy, momentum = m.rhs(y, v, True)
        assert np.abs(energy[:-1]).max() < 1e-8 and np.abs(momentum[1:-1]).max() < 1e-8
        assert m.share(y, v) < 3e-3 and abs(m.axis(y)) < 1e-10 and abs(m.axis(v)) < 1e-10


def test_the_slower_swing_pays_for_a_surplus():
    m = model()
    still = m.solve(m.matched(), 0.0)
    assert np.abs(still[1][:6]).max() < 2e-3
    for more, which in ((1e-3, 0), (-1e-3, 1)):
        for sign in (1, -1):
            v = m.launch((LOAD + more) * b3(), 0.0, sign)[1]
            push = m.look @ v[:6].ravel()
            assert push[which] * sign > 0 and abs(push[1 - which]) < 0.05 * abs(push[which])


# ---- motion ----------------------------------------------------------------------------------------------------------

def test_the_stepper_agrees_with_another_method():
    """Both solve the same equations on the grid, with the same drag on the modes that the grid doesn't resolve"""
    m = model()
    y, v = m.solve(m.matched(), 0.0)[:2]
    s, size, end = loaded.Stepper(m, 0.1), y.size, 3.0
    drag = (s.vectors * s.drag[:, 0, 0]) @ s.back

    def change(t, z):
        return np.r_[z[size:], m.rhs(z[:size].reshape(y.shape), z[size:].reshape(y.shape)).ravel() - drag @ z[size:]]
    other = solve_ivp(change, (0, end), np.r_[y.ravel(), v.ravel()], method="DOP853", rtol=1e-11, atol=1e-13)
    other = other.y[:size, -1].reshape(y.shape)
    off = []
    for steps in (30, 60):
        s, a, b = loaded.Stepper(m, end / steps), y[..., None], v[..., None]
        for _ in range(steps):
            a, b, good = s.step(a, b)
            assert good.all()
        off.append(np.abs(a[..., 0] - other).max())
    assert off[0] < 1e-6 and off[1] < 5e-9 and np.abs(y - other).max() > 1e-2             # with a high order in time


def test_the_packet_goes_to_the_detector_and_back_while_the_space_rests():
    m = model()
    J = m.matched()
    r = loaded.follow(m, [m.solve(J, 0.0), m.launch((LOAD + 0.02) * b3())], 2.2, 0.2, stop=0.05)
    assert r["why"] == ["held", "gone"] and r["end"][0] == 2.2 and 0.2 < r["end"][1] < 1.5
    circle, _, detector, constraint, axis = r["rows"][:, 0].T
    assert r["t"][20] == 1.0 and detector[0] < 3e-3 and detector[18:23].max() > 0.95 and detector[38:43].min() < 0.05
    assert np.abs(circle).max() < 0.02 and constraint.max() < 1e-7 and axis.max() < 1e-4
    assert np.isnan(r["rows"][-1, 1]).all() and np.isfinite(r["rows"][:, 0]).all()
    alone = loaded.follow(m, [m.solve(J, 0.0)], 1.0, 0.2)
    np.testing.assert_allclose(alone["rows"][:, 0, :3], r["rows"][:21, 0, :3], atol=1e-9)


def test_with_unchanged_fluxes_the_same_packet_is_lost_at_once():
    J = 0.1 * b3()
    set_for_it = loaded.Loaded(space("closed"), 40).rest(J)
    control = loaded.Loaded(space("closed"), 40).rest(0.0)
    assert control.fluxes == (0, 0) and control.left < 1e-12
    control.load = J
    r = loaded.follow(control, [control.launch(J, 0.0, sign) for sign in (1, -1)], 2.0, 0.2, stop=0.2)
    assert r["why"] == ["gone", "gone"] and np.all((0.4 < r["end"]) & (r["end"] < 0.8))
    r = loaded.follow(set_for_it, [set_for_it.solve(set_for_it.matched(), 0.0)], 2.0, 0.2, stop=0.01)
    assert r["why"] == ["held"]


def test_spaces_that_grow_by_themselves_are_only_accepted_here():
    with pytest.raises(ValueError, match="unstable slow pair"):
        Radial(space(), 40)
    assert not loaded.Loaded.steady and Radial.steady
