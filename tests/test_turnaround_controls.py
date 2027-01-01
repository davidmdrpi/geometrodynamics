"""Run the transport and receiver code on a short whole-space solution and try each decision."""
import json

import numpy as np
import pytest

from experiments.turnaround import cones, currents, flux, score
from experiments.turnaround.history import opening
from experiments.turnaround.mesh import Grid
from geometrodynamics.bulk.vortex_receiver import Receiver
from geometrodynamics.waves.vortex_packet import K, Packet


@pytest.fixture(scope="module")
def whole():
    p, modes = opening.setup()
    return Grid(p), Packet(p, 48), modes


@pytest.fixture(scope="module")
def short(whole):
    """A regular inward launch, followed for less than one unit of time."""
    _, m, modes = whole
    y, v = m.launch(modes, .01*m.p["b"]**3, 0., -1)
    h = .005
    states = [np.array([y, v])]
    for _ in range(150):
        y, v = opening.rk4(m, y, v, h)
        states.append(np.array([y, v]))
    return dict(times=np.arange(151)*h-.26, states=np.array(states), err=np.zeros(6))


def test_sampled_fields_on_both_sides_of_the_equator(whole, short):
    grid, m, _ = whole
    state = dict(zip("yv", short["states"][-1]))
    x = np.array([.3, .7, 1.2])
    z = grid.sample(m, state, x)
    other = Receiver(m.p, 40, .48)
    other.ell = np.r_[m.p["end"], grid.inverse(x)]
    other.bg = m.p["fields"](other.ell)
    direct = other.transfer(m, state)[:, :, 1:]
    direct[0, 4] = 0.
    np.testing.assert_allclose(z[:2], direct, atol=1e-10)
    eps = 1e-4
    slope = (grid.sample(m, state, x+eps)[0]-grid.sample(m, state, x-eps)[0])/(2*eps)
    bg = m.p["fields"](grid.inverse(x))
    f, odd = grid.matrices(m, x+eps, True)[:2]
    g, back = grid.matrices(m, x-eps, True)[:2]
    a = [q["W"]**2*(w@state["y"][4]) for q, w in ((f, odd), (g, back))]
    slope[4] = bg["N"]*bg["W"]*bg["B"]+(a[0]-a[1])/(2*eps)
    np.testing.assert_allclose(z[2], slope, rtol=1e-5, atol=1e-7)
    mirror = grid.sample(m, state, 2*grid.end-x)
    parity = np.where(np.array(Packet.odd)[:, None], -1., 1.)
    np.testing.assert_allclose(mirror, z*np.array([parity, parity, -parity]), atol=1e-9)
    with pytest.raises(ValueError, match="axis"):
        grid.sample(m, state, np.array([-.01]))


def test_energy_balances_on_a_real_solution(whole, short):
    grid, m, _ = whole
    packet = flux.History(grid, m, short).measure(20)
    matter = currents.summarize(grid, m, short, 20)
    for rows, w in zip(packet["windows"], matter["windows"], strict=True):
        for r in rows:
            assert abs(r["final"]-r["initial"]+r["net"]-r["work"]) < 1e-6
        parts = np.array(w["canonical"])
        scale = abs(parts).sum()
        np.testing.assert_allclose(parts.sum(axis=0), w["metric"], atol=1e-5*scale)
        s = w["sigma"]
        assert abs(s["initial"]-s["final"]+s["work"]-parts[0, -1]) < 1e-5*scale
        local = np.array(w["proper"])
        for i, key in ((3, "scalar"), (4, "dual")):
            np.testing.assert_allclose(parts[i], [K*packet["energy"]*r[key] for r in rows], rtol=1e-9)
        np.testing.assert_allclose(local[3]+local[4],
                                   [K*packet["energy"]*r["proper_over_turn"] for r in rows], rtol=1e-9)
        # The lapse is below one here, so a slice-normal clock reads more energy.
        assert np.all(abs(local[0]) > abs(parts[0]))


def test_receding_patches_follow_the_whole_space_solution(whole, short):
    grid, m, _ = whole
    y, v = short["states"][0].copy()
    v[1:3] -= 1.
    centers = np.array([.7, 1.1, grid.end])
    patch = cones.Cones(grid, m, dict(y=y, v=v), centers, "fine")
    state, clocks, step = patch.initial, np.zeros((2, 3)), .002
    for i in range(50):
        state, change = patch.advance(i*step, state, step)
        clocks += change
    for k, t in enumerate(clocks[0]):
        a, b, lapse = y, v, []
        steps = 40
        for i in range(steps+1):
            lapse.append(np.exp(grid.sample(m, dict(y=a, v=b), centers[k:k+1])[0, 0, 0]))
            if i < steps:
                a, b = opening.rk4(m, a, b, t/steps)
        expected = grid.sample(m, dict(y=a, v=b), centers[k:k+1])[:, :, 0]
        h = patch.h0[k]*np.exp(-50*step)
        actual = state[:, :, k, patch.mid]/np.array([1., h, h])[:, None]
        np.testing.assert_allclose(actual, expected, rtol=1e-5, atol=1e-5)
        assert clocks[1, k] == pytest.approx(np.trapezoid(lapse, dx=t/steps), rel=1e-4)


def archived():
    return json.loads((cones.HERE/"results.json").read_text())


def spoil_start(d):
    d["map"][1]["start"] += .001


def spoil_rates(d):
    d["map"][1]["rows"][-1]["rates"][1] += .01


def spoil_source(d):
    d["map"][1]["rows"][-1]["curvature"] *= 1.01


def spoil_coverage(d):
    d["map"][1]["rows"].pop()


def spoil_slice(d):
    row = d["transport"][1]["measures"][1]["windows"][1][-1]
    for key in ("initial", "final"):
        row[key] += .00001


def spoil_sigma(d):
    d["currents"][1]["measures"][1]["windows"][1]["sigma"]["work"] += 1e-7


def spoil_packet_share(d):
    w = d["currents"][1]["measures"][1]["windows"][1]
    w["canonical"][3][0] += 1e-10


@pytest.mark.parametrize("spoil, message", [
    (spoil_start, "parent"), (spoil_rates, "area clock"), (spoil_source, "emission"),
    (spoil_coverage, "event count"), (spoil_slice, "null slice"), (spoil_sigma, "support"),
    (spoil_packet_share, "packet cross-check")])
def test_each_archive_gate(spoil, message):
    d = archived()
    score.score(d)
    spoil(d)
    with pytest.raises(ValueError, match=message):
        score.score(d)


def test_undecided_and_refinement_limits():
    d = archived()
    for run in d["map"][:3]:
        run["rows"][-6]["lag"] = .0015
    assert score.map_tests(d["map"])[0]["turn_at_half"] is None
    d = archived()
    for m in d["transport"][0]["measures"]+d["transport"][1]["measures"]:
        before, after = (w[-1] for w in m["windows"])
        change = before["net"]-after["net"]+.00001
        for key in ("out", "scalar", "net", "work"):
            after[key] += change
    assert score.transport_tests(d["transport"])[0]["increased"] is None
    d = archived()
    row = d["transport"][0]["measures"][0]["windows"][1][-1]
    for key in ("out", "scalar", "net", "work"):
        row[key] += .001
    with pytest.raises(ValueError, match="flux refinement"):
        score.transport_tests(d["transport"])
    d = archived()
    for w in d["currents"][0]["measures"][0]["windows"]:
        w["static_part"][0] += .001
    with pytest.raises(ValueError, match="matter refinement"):
        score.matter_tests(d)
