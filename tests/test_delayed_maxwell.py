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
    assert a["with_clock"]["ratio"] < 1e-10
    y[1::2] += .004
    b = score.fit([p, p+y, p+e, p-e])
    assert b["with_clock"]["coefficients"] == pytest.approx(a["with_clock"]["coefficients"])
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
