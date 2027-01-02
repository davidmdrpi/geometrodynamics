"""Bumps and waves on a closed space that moves with a packet inside: the equations, the false changes, and growth"""

import functools
import math

import numpy as np
import pytest

from experiments.closure_ledger import loaded_shapes_probe as probe
from geometrodynamics.bulk import closed_shapes, loaded_shapes as ls
from geometrodynamics.bulk.neck_shapes import EPSILON, TENSORS, _spin
from geometrodynamics.waves import loaded_space
from geometrodynamics.waves.loaded_space import Stepper

STEP, MIDDLE = 0.02, 6
T, CIRCLE, OUT = ls.TIME, ls.CIRCLE, ls.OUT


def rate(x):
    """Time derivative of a list of states, to fourth order. It is shorter by two at both ends"""
    return [(x[i - 2] - 8 * x[i - 1] + 8 * x[i + 1] - x[i + 2]) / (12 * STEP) for i in range(2, len(x) - 2)]


def parameters(m):
    return loaded_space.MU, m.m2, 1 / m.F


@functools.lru_cache(None)
def moving(name, phase, other=0.0, points=56):
    """The round space with its packet at 13 times, from the full equations. ``other`` changes the phase, but not the
    action, of the packet"""
    m = probe.model(name, points)
    start = m.solve(m.matched(phase), phase + other)
    y, v = (a[..., None].copy() for a in start[:2])
    stepper, out = Stepper(m, STEP), []
    for _ in range(2 * MIDDLE + 1):
        out.append((y[..., 0], v[..., 0]))
        y, v, good = stepper.step(y, v)
        assert good.all()
    return m, out


def residual(net, backgrounds, changes):
    """How well changes (time; component, node) solve the equations of ``net``: the part left over and the whole"""
    n = net.shapes.size
    functions = np.einsum("cpj,cjn->cpn", net.f, net.allowed.reshape(n, net.count, -1))
    root = np.sqrt(net.model.integral)
    A = (functions * root[None, :, None]).reshape(-1, functions.shape[2])
    c = [np.linalg.lstsq(A, (x * root).ravel(), rcond=1e-11)[0] for x in changes]
    fit = max(np.linalg.norm(A @ a - (x * root).ravel()) for a, x in zip(c, changes))
    speed, c, backgrounds = rate(c), c[2:-2], backgrounds[2:-2]
    matrices = [net.matrices(g) for g in backgrounds]
    push = rate([M @ s + G @ x for (M, G, _, _), s, x in zip(matrices, speed, c)])
    _, _, back, S = matrices[2]
    force = back @ speed[2] - S @ c[2]
    return np.linalg.norm(push[0] - force), np.linalg.norm(force), fit


@pytest.mark.parametrize("name, kind", [("C", (1, 1, 0, 1)), ("R3", (1, 1, 1, 1))])
def test_new_coordinates_and_the_freedom_of_the_helper_change_nothing(name, kind):
    """Any small change of coordinates xi solves the equations without gauge terms, on any space that moves. So does
    c -> c + d lambda together with s -> s - m lambda."""
    k, _, m_circle, _ = kind
    m, states = moving(name, 0.4)
    shapes = ls.Shapes(*kind, parameters(m), gauge=None)
    net = ls.Net(shapes, m, 36)
    U, ell, end, one = shapes.basis, m.ell, m.p["end"], k + 1
    numbers = [ls.numbers(m, *s) for s in states]
    fields = [[ls._background(b) for b in np.array([g[q] for q in ls.BETA]).T] for g in numbers]

    rng = np.random.default_rng(3)                          # xi has the harmonics that a_a has in this sector
    polarization = (U[36 * one:42 * one] @ (rng.normal(size=shapes.size) + 1j * rng.normal(size=shapes.size))).reshape(6, one)
    shape = (4 * ell * (end - ell) / end ** 2) ** 4
    slope = 16 * (4 * ell * (end - ell) / end ** 2) ** 3 * (end - 2 * ell) / end ** 2 * m.N
    swing = [np.cos(0.7 * i * STEP + np.minimum(np.arange(6), 3)) for i in range(len(states))]
    change = [-0.7 * np.sin(0.7 * i * STEP + np.minimum(np.arange(6), 3)) for i in range(len(states))]

    def part(profile, time):
        return np.einsum("n,a,ak->nak", profile, time, polarization)

    def derivative(g, z, z_t, z_x):
        """Covariant derivative of a field with one index. The new index comes first"""
        D = np.zeros((len(ell), 6, 6, one), complex)

        def turn(factor, a, b):
            return g[factor][:, None, None] * np.einsum("ab,nbk->nak", ls._plane(a, b), z)
        D[:, T] = g["t"][:, None, None] * z_t + turn("N_x", T, OUT)
        D[:, OUT] = g["x"][:, None, None] * z_x + turn("N_t", OUT, T)
        D[:, CIRCLE] = g["circle"][:, None, None] * 1j * m_circle * z + turn("W_x", CIRCLE, OUT) + turn("W_t", CIRCLE, T)
        for i, a in enumerate(ls.SPHERE):
            along = np.zeros((6, 6))
            along[3:, 3:] = EPSILON[i].T
            D[:, a] = (g["sphere"][:, None, None] * (np.einsum("kl,nal->nak", -2j * _spin(k / 2)[i], z)
                                                     + np.einsum("ab,nbk->nak", along, z))
                       + turn("R_x", a, OUT) + turn("R_t", a, T))
        return D

    def along(i, name):
        xi = part(shape, swing[i]) * np.diag(ls.ETA)[:, None]
        return np.einsum("na...,nak->n...k", np.array([f[name] for f in fields[i]]), xi)
    # c = i_xi G + d w with w = i_xi C + lambda. The slope of C along x is taken from its values at the nodes
    potential = [along(i, "C") + 0.3 * part(shape, swing[i]) for i in range(len(states))]
    to_slope = np.linalg.lstsq(even(m, 44)[0].T, even(m, 44)[1].T, rcond=1e-12)[0].T
    changes = []
    for i, w_t in enumerate(rate(potential), 2):
        g, out = numbers[i], np.zeros((len(ell), ls.COUNT, one), complex)
        D = derivative(g, part(shape, swing[i]), part(shape, change[i]), part(slope, swing[i]))
        out[:, ls.H_] = np.einsum("pab,nabk->npk", TENSORS[:21], D + D.swapaxes(1, 2))
        D = derivative(g, potential[i], w_t, np.einsum("nm,mak->nak", to_slope, potential[i]))
        out[:, ls.B_] = np.einsum("pab,nabk->npk", TENSORS[21:], along(i, "H"))
        out[:, ls.C_] = np.einsum("pab,nabk->npk", TENSORS[21:], along(i, "G") + D - D.swapaxes(1, 2))
        for block, field in ((ls.A_, "F"), (ls.X_, "n"), (ls.Y_, "phi"), (ls.U_, "wave")):
            out[:, block] = along(i, field)
        out[:, ls.S_] = -0.3 * math.sqrt(m.m2) * part(shape, swing[i])
        out = out.reshape(len(ell), -1)
        x = out @ U.conj()
        assert np.abs(out - x @ U.T).max() < 1e-12
        changes.append(x.T)
    left, whole, fit = residual(net, numbers[2:-2], changes)
    assert left < 1e-3 * whole


@pytest.mark.parametrize("name", ["C", "R3"])
def test_two_runs_of_the_full_equations_differ_by_a_solution(name):
    """The round motion comes from other code. Two packets with slightly different phases differ by a change with k = 0"""
    small = 1e-3
    m, states = moving(name, 0.4)
    pairs = [moving(name, 0.4, sign * small)[1] for sign in (1, -1)]
    net = ls.Net(ls.Shapes(0, 0, 0, 1, parameters(m), gauge=None), m, 30)
    U, numbers, changes = net.shapes.basis, [ls.numbers(m, *s) for s in states], []

    def fields(state):
        g, circle = ls.numbers(m, *state), m.W * np.exp(state[0][1])
        return np.array([*state[0][:5], m.increments(*state)[0], state[0][6],
                         g["c_t"] * g["A"] * circle, g["c_x"] * g["A"] * circle])
    for (y, _), g, one, two in zip(states, numbers, *pairs):
        d, circle = (fields(one) - fields(two)) / (2 * small), m.W * np.exp(y[1])
        h, c = np.zeros((2, len(m.ell), 6, 6))
        h[:, T, T], h[:, OUT, OUT], h[:, CIRCLE, CIRCLE] = -2 * d[0], 2 * d[0], 2 * d[1]
        for a in ls.SPHERE:
            h[:, a, a] = 2 * d[2]
        for a, part in ((T, d[7]), (OUT, d[8])):
            c[:, a, CIRCLE] = part / (g["A"] * circle)
            c[:, CIRCLE, a] = -c[:, a, CIRCLE]
        out = np.zeros((len(m.ell), ls.COUNT))
        out[:, ls.H_] = np.einsum("pab,nab->np", TENSORS[:21], h)
        out[:, ls.C_] = np.einsum("pab,nab->np", TENSORS[21:], c)
        out[:, ls.A_.start + CIRCLE] = d[4] * m.W ** 2 / circle
        out[:, ls.X_.start], out[:, ls.Y_.start], out[:, ls.U_.start] = math.sqrt(m.F) * d[3], d[5], d[6]
        x = out @ U.conj()
        assert np.abs(out - x @ U.T).max() < 1e-12
        changes.append(x.T)
    left, whole, fit = residual(net, numbers, changes)
    assert left < 1e-3 * whole


def even(m, count):
    """Smooth functions at the nodes that are even in the distance from the neck, and their slopes"""
    b, end = m.p["b"], m.p["end"]
    y, top = np.arcsinh(m.ell / b), math.asinh(end / b)
    values, slopes = closed_shapes._functions(y, top, b, 0, count)[:2]
    return values, slopes * m.N[:, None]


@functools.lru_cache(None)
def small_net(name="C", kind=(1, 1, 0, -1), points=44, count=18):
    m = probe.model(name, points)
    return ls.Net(ls.Shapes(*kind, parameters(m), 1.0), m, count)


def test_the_time_steps_follow_an_exact_solution():
    """A uniform turn of n changes nothing, on any round space. One of its two parts follows the angle of n, which
    moves with the packet. Errors of the time step would feed false changes here, and these can grow."""
    net, periods = small_net(), 1
    m = net.model
    _, dt, parts, states = probe.history("C", 0.0, periods, len(m.ell), 0.4)
    moving = ls.Moving(net, dt)
    shape, n = (net.shapes.size, net.count), net.allowed.shape[1]
    functions = np.einsum("snk,skj->snj", net.f, net.allowed.reshape(*shape, n))
    root = np.sqrt(m.integral)
    invert = np.linalg.pinv((functions * root[None, :, None]).reshape(-1, n))
    flat = np.linalg.svd(moving.rest[3])[2][-1].conj()                       # the turn at rest does not cost anything
    parts_of_n = functions @ flat
    follows = np.argmax(np.ptp(np.abs(parts_of_n), axis=1))
    size = parts_of_n[follows, 0] / np.cos(m.chi[0])
    assert np.allclose(parts_of_n[follows], size * np.cos(m.chi), atol=2e-3 * abs(size))

    def exact(i):
        y, v = (x[..., i] for x in states[:2])
        now, speed = parts_of_n.copy(), np.zeros_like(parts_of_n)
        now[follows], speed[follows] = size * np.cos(m.chi + y[3]), -size * np.sin(m.chi + y[3]) * v[3]
        c, c_t = (invert @ (x * root).ravel() for x in (now, speed))
        M, G, _, _ = net.matrices(ls.numbers(m, y, v, moving.damping))
        return np.concatenate([c, M @ c_t + G @ c])
    state, inside = exact(0)[:, None], [probe.between(states, dt, x) for x in ls.GAUSS]
    for i in range(parts):
        state = moving.step(state, [(y[..., i], v[..., i]) for y, v in inside])
    look = moving.look[~moving.turn]
    assert np.linalg.norm(look @ (state[:, 0] - exact(parts))) < 1e-5        # in units of waves with unit action
    assert np.linalg.norm(look @ (exact(parts) - exact(0))) > 1e-3


def test_the_time_steps_conserve_the_product_and_repeat_the_motion_at_rest():
    net, dt = small_net(), 0.2
    moving = ls.Moving(net, dt)
    waves = np.flatnonzero(~moving.turn)
    assert moving.turn.sum() == 2 and set(moving.sign[waves]) == {1, -1}
    state = start = moving.modes[:, waves]
    for _ in range(10):
        state = moving.step(state, [(net.model.still, 0 * net.model.still)] * 3)
    assert np.abs(ls.product(start, start) - np.diag(moving.sign[waves])).max() < 1e-4
    assert np.abs(ls.product(state, state) - ls.product(start, start)).max() < 1e-4
    at = moving.look[waves] @ state
    assert np.abs(at - np.diag(np.exp(-1j * moving.omega[waves] * 10 * dt))).max() < 1e-3
    assert np.all(moving.sign[waves] * moving.omega[waves].real > 0)                           # positive energy


def test_an_older_code_finds_the_same_vibrations_and_the_same_fall():
    """``closed_shapes`` knows nothing of the wave and the detector, uses other functions and solves for the rate"""
    b = probe.radius("C")
    empty = ls.Net(ls.Shapes(1, 1, 0, -1, parameters(probe.model("C", 52)), 1.0), probe.model("C", 52, False), 24)
    found = [w.real for w, _ in ls.at_rest(empty, 3.0, 3.0)]
    assert np.allclose(found[:3], [1.99776, 2.42557, 2.44389], atol=2e-4)
    fall = ls.Net(ls.Shapes(1, 1, 0, 1, parameters(empty.model), 1.0), empty.model, 24)
    rates = [w.imag for w, _ in ls.at_rest(fall, 0.1, 3.0) if w.imag > 1e-3]
    assert min(rates) == pytest.approx(0.11663, abs=1e-4) and 1.0 < min(rates) / b < 1.3


def test_shaking_by_hand_makes_bumps_grow_with_the_simple_rate():
    """The resonance that the packet misses. Without this control, finding no growth would mean little"""
    found = probe.shaken("C", 0, 0.1, 0.0)
    assert found["found"] == pytest.approx(found["expected"], rel=0.01) and found["found"] > 0.005
