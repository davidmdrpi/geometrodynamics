"""Independent small wave replays and deliberate gate failures."""
import json
from dataclasses import dataclass

import numpy as np
import pytest

from experiments.delayed_maxwell import ports, meridian, score
from experiments.finite_width import maxwell as mw


@dataclass(frozen=True)
class Late(mw.Pulse):
    delay: float = .1

    def incoming(self, time, scale):
        return super().incoming(time-self.delay, scale)


def test_batch_agrees_with_original_nonstationary_ports():
    line = mw.mesh(8)
    x = line[0]
    times = np.arange(141)*.001
    medium = np.ones((len(times), 2, len(x)))
    medium[:, 0] = .3+.2*np.cos(x)+.4*times[:, None]
    medium[:, 1] = .4
    starts = [0, .1]
    wave = [Late(128, delay=t) for t in starts]
    scale = ports.ex.reference()[2]/ports.ex.Q
    ref = mw.solve(line, medium, wave, scale, 2)
    result = ports.evolve(line, medium, np.arange(len(x)), 2, drive=ports.drive(140, 2, starts))
    for j, r in enumerate(ref):
        expected = [r[k] for k in ("incoming", "T", "R", "W", "E")]
        np.testing.assert_allclose(result[-1, :5, j], expected, rtol=2e-10, atol=1e-13)
    assert result[-1, 3, 0] > 0
    assert not result[:101, :, 1].any()


def test_meridian_topology_and_cut_orientation():
    # A left-moving free wave initially straddling the left cut.
    line, x, ix, cuts = meridian.periodic(12, 16, 1.7)
    grid, mass, k = line
    left, right = cuts[:2]
    np.testing.assert_allclose(grid[[left, right]], [-.30, .30], atol=1e-15)
    assert k[0, -1] != 0 and mass.sum() == pytest.approx(6.8)
    assert np.max(abs(k@np.ones_like(grid))) < 1e-10
    assert ix[len(grid)//2] == ix[0] == 0
    z = np.zeros((2, len(grid), 4))
    y = grid+.30
    z[0, :, 0] = np.exp(-400*y*y)
    z[1, :, 0] = -800*y*z[0, :, 0]
    z[:, :, 2] = z[:, :, 0]
    z[1, :, 2] *= -1
    f = np.zeros((101, 2, len(x)))
    f[:, 0] = -40.
    rec = ports.evolve(line, f, ix, 2, closed=(*cuts, z))
    assert rec[-1, 1, 0] > .49*rec[0, 4, 0]
    assert rec[-1, 5, 1] > .49*rec[0, 4, 1]
    np.testing.assert_allclose(rec[:, 8]+rec[:, 1]+rec[:, 2]-rec[:, 5]-rec[:, 6],
                               np.broadcast_to(rec[0, 8], rec[:, 8].shape), atol=1e-7)


def test_known_energy_and_clock_mimic():
    t = ports.STARTS
    p = .5+.1*np.sin(4*t)
    e = .003*np.cos(7*t)
    a = score.fit([p, p-2*e, p+e, p-e])
    assert a["forward"]["ratio"] < 1e-10
    assert a["centered"]["coefficients"][0] == pytest.approx(-2)
    y = .001-2*e+.02*np.gradient(p, .1)
    a = score.fit([p, p+y, p+e, p-e])
    assert a["interior_floor"] < 1e-10
    assert a["with_clock"]["ratio"] < 1e-10
    y[1::2] += .004
    b = score.fit([p, p+y, p+e, p-e])
    assert b["with_clock"]["coefficients"] == pytest.approx(a["with_clock"]["coefficients"])
    assert 0 < b["interior_floor"] < 1
    assert b["with_clock"]["rms"] == pytest.approx(.004)
    assert score.fit([p, p+y, p, p])["forward"] is None
    assert score.above(.42, .46, .4, ratio=True) is None
    assert score.above(.395, .401, .4, ratio=True) is None


def test_reject_bad_interface():
    grid = mw.mesh(8)
    n = len(grid[0])
    f = np.zeros((101, 2, n))
    with pytest.raises(ValueError, match="drive"):
        ports.evolve(grid, f, np.arange(n), 2, drive=np.zeros((200, 56)))
    with pytest.raises(ValueError, match="invalid medium"):
        ports.evolve(grid, f, np.arange(n)+1, 2, drive=np.zeros((401, 56)))


def test_delay_archive_and_vetoes():
    data = json.loads((score.HERE/"ports.json").read_text())
    results = score.port_score(data)
    for key in ("deadline", "age"):
        s = results[key]
        assert s["sign_and_rms"] is True
        assert all(v is True for v in s["residual_tests"].values())
        assert s["resolved_positive"] > 0 and s["resolved_negative"] > 0
        assert .65 < s["models"][1]["interior_floor"] < .71
    for row in data["rows"]["static"]:
        assert np.max(np.ptp(np.array(row["age"]), axis=0)) < 1e-10
    # Keep the balance exact to the old accuracy, but spoil refinement.
    row = data["rows"]["minus"][1]["age"][1]
    row[1] += .005
    row[2] -= .005
    with pytest.raises(ValueError, match="refinement"):
        score.port_score(data)
    data["background"]["lower"]["grids"][0]["equal"] = False
    with pytest.raises(ValueError, match="background"):
        score.port_score(data)


def test_periodic_energy_and_work_for_uniform_oscillation():
    # With no spatial gradients every point solves the same oscillator.
    line, x, ix, cuts = meridian.periodic(8, 10, 1.7)
    t = np.arange(101)/1000
    f = np.zeros((len(t), 2, len(x)))
    f[:, 0] = -3.+t[:, None]
    f[:, 1] = 1.
    start = np.zeros((2, len(line[0]), 4))
    start[0] = 1.
    rec = ports.evolve(line, f, ix, 2, closed=(*cuts, start))
    assert rec[-1, 3].min() > 1.
    assert abs(rec[:, [1, 2, 5, 6]]).max() < 1e-9
    np.testing.assert_allclose(rec[:, 7], rec[:, 3]*.60/6.8, atol=1e-10)
    np.testing.assert_allclose(rec[:, 4]-rec[0, 4], rec[:, 3], atol=1e-8)


def test_meridian_archive_and_vetoes():
    data = json.loads((score.HERE/"ring.json").read_text())
    result = score.ring_score(data)
    assert result["resolved_at_four"] is True
    assert result["opposite_at_four"] is False
    assert result["reverse_at_eight"] is False
    assert np.array_equal(result["signs"], np.ones((2, 3)))
    assert result["energy"][0][0] < 0 < result["energy"][1][0]
    # At t=4 extra collar work is smaller than extra stored energy.
    # More goes left even though less arrived from the right.
    for grid in (0, 1):
        a, b = [np.asarray(data["rows"][name][grid]["samples"])
                for name in ("plus", "minus")]
        delta = b[:, 0]-a[:, 0]
        assert (delta[:, 0] > 0).all() and (delta[:, 1] < 0).all()
        assert (delta[:, 5] < 0).all() and (delta[:, 6] < delta[:, 7]).all()
    # Identical phases leave the direction undecided.
    for dst, src in zip(data["rows"]["minus"], data["rows"]["plus"]):
        dst.update(src, name="minus")
    assert score.ring_score(data)["opposite_at_four"] is None
    # Reverse flow counts with a minus sign. Add equal cumulative amounts
    # to both integrals to preserve the net energy at the last readout.
    for name in ("plus", "minus"):
        for row in data["rows"][name]:
            for samples in row["samples"]:
                samples[-1][0] += .02
                samples[-1][4] += .02
    assert score.ring_score(data)["reverse_at_eight"] is True
    data["rows"]["plus"][0]["samples"][0][-1][4] += .02
    with pytest.raises(ValueError, match="budget"):
        score.ring_score(data)


def test_carrier_time_diagnostic():
    times = meridian.static_travel()
    assert 8 < times["exterior"] < times["period"]
    assert times["exterior"] == pytest.approx(meridian.static_travel(4096)["exterior"],
                                               abs=1e-6)
