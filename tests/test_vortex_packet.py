"""Physical and numerical controls for scalar and massive two-form backreaction."""

import json
from copy import deepcopy
from pathlib import Path

import numpy as np
import pytest

from experiments.closure_ledger import vortex_packet_probe as probe
from geometrodynamics.waves.vortex_packet import K, Modes, Packet, Vortex


@pytest.fixture(scope="module")
def system():
    p, modes = probe.setup()
    return modes, Packet(p, 48)


def test_weak_modes_and_strong_equations(system):
    modes, m = system
    assert abs(modes.imbalance) < 1e-8
    assert m.freq[0] == pytest.approx(.02730971, rel=1e-5)
    assert modes.tone[0] < modes.omega < modes.tone[1] < modes.mass
    other = Modes(m.p, 32)
    assert other.mass == pytest.approx(modes.mass, rel=1e-7)
    assert other.time == pytest.approx(modes.time, rel=1e-7)
    T = modes.basis(m.nodes)
    for omega, shape in zip(modes.tone[:2], modes.normal.T[:2]):
        y = np.zeros_like(m.modes[0])
        y[6:] = shape.reshape(2, -1)@T.T
        # Only the packet equations are linear at fixed geometry.
        np.testing.assert_allclose(m.rhs(y, y*0)[6:], -omega**2*y[6:], atol=3e-5)


def test_zero_packet_recovers_vortex(system):
    _, m = system
    base = Vortex(m.p, m.n)
    a, b = base.initial(.00064)
    y, v = (np.pad(z, ((0, 2), (0, 0))) for z in (a, b))
    np.testing.assert_array_equal(m.rhs(y, v)[:6], base.rhs(a, b))
    assert not m.rhs(y, v)[6:].any()
    np.testing.assert_array_equal(m.energies(y, v), base.energies(a, b))


@pytest.mark.parametrize("phase", [0., np.pi/2])
def test_constraint_solution_and_packet_normalization(system, phase):
    modes, m = system
    J = .01*m.p["b"]**3
    E, detector = modes.static(J, phase, 0.)
    assert detector < 1e-15
    assert E >= J*modes.omega*(1-1e-10)
    y, v = m.launch(modes, J, phase, 1)
    assert m.detector(modes, y, v)/J < 1e-12
    assert max(m.residual(y, v)) < 1e-9
    assert abs(m.axis(y))+abs(m.axis(v)) < 1e-12
    assert abs(m.energy(y, v)) < 1e-12*E
    assert m.packet_terms(y, v).sum()/(2*K*modes.circle) == pytest.approx(E, rel=.001)
    slow, fast = m.amplitudes(y, v)
    assert slow.imag < 0 and abs(fast) < .001*abs(slow)
    assert abs(m.eq[1]@y[1]) < 1e-12


def test_canonical_readout_and_constraint_off_shell(system):
    modes, m = system
    y, v = m.launch(modes, 1e-5, .4, 1)
    y[7] += .0001*(1-m.nodes)**2
    v[7] += .0003
    direct = -2*m.integral@(np.exp(y[1]+3*y[2]-y[0])*m.rhs(y, v, True)[0])
    assert abs(direct) > 1e-8
    assert m.energy(y, v) == pytest.approx(direct, rel=1e-5)
    before = m.detector(modes, y, v)
    y[1] += .01
    y[2] -= .02
    v[6] *= np.exp(.05)
    v[7] *= np.exp(-.07)
    assert m.detector(modes, y, v) == pytest.approx(before, rel=1e-10)


def test_coupled_steps(system):
    modes, m = system
    trial = probe.Trial(m.p, modes, 48, .038)
    row = trial.run(.1, 0, 1, stop=.006)
    assert probe.accurate(row) and row["stopped"]
    assert .25 < row["crossing"] < .28
    assert row["share"] > 0


def test_archive_and_gates():
    folder = Path(probe.__file__).parent/"runs/20261226_vortex_packet_probe"
    data = json.loads((folder/"probe.json").read_text())
    rows, time = data["runs"], data["static"]["time"]
    assert data["result"] == probe.judge(rows, time)
    assert data["result"]["resolved"]
    extra = data["extensions"]
    assert len(extra) == 24 and len(data["diagnostics"]) == 18
    for coarse, fine in zip(extra[::2], extra[1::2]):
        assert probe.compare(coarse, fine)
        assert not fine["stopped"]
        assert fine["time"] == pytest.approx(time)
        if fine["size"] in probe.LIMITS:
            assert (fine["crossing"] is None) == (fine["size"] == min(probe.LIMITS))
    for r in rows+extra:
        series = np.loadtxt(folder/r["file"], delimiter=",", skiprows=1)
        np.testing.assert_allclose(series[0, 6:10], r["launch"])
        np.testing.assert_allclose(series[-1, [0, 4, 5]], [r["time"], r["share"], r["packet_ratio"]])
        assert np.all(abs(series[:, 10:]).max(axis=0) <= np.array(r["errors"])*1.000001)
    with pytest.raises(ValueError):
        probe.judge(rows[:-1], time)
    bad = deepcopy(rows)
    bad[0]["errors"][2] = .000002
    assert not probe.judge(bad, time)["resolved"]
    bad = deepcopy(rows)
    bad[0]["predicted"] *= 10
    assert probe.judge(bad, time)["verdict_class"] == "PREDICTION_FAILED"
