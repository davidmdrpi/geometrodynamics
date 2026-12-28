"""Independent checks on the radial barrier and its first omitted column."""

import json
from fractions import Fraction as Q

import numpy as np
import pytest

from experiments.closure_ledger import vortex_tail_probe as probe
from geometrodynamics.bulk import vortex_tail as tail

ARCHIVE = probe.ROOT/"runs/20261227_vortex_tail_probe/probe.json"


@pytest.fixture(scope="module")
def setup():
    return probe.reg.focus.opening.setup()[0]


def test_convolution_and_drop():
    for p, bound in ((2, 8), (3, 24)):
        a = tail.Cap(0, 1)
        assert tail.product(a, a, p) == tail.Cap(0, bound*tail.DELTA)
        for n in range(2, 100):
            assert sum(Q(n, k*(n-k))**p for k in range(1, n)) < bound
    assert tail.Cap(1, 3).shift() == tail.Cap(0, 4000)
    assert tail.Cap(0, 3).shift() == tail.Cap(0, 12)
    with pytest.raises(ValueError):
        tail.exp_cap(1, 200)
    with pytest.raises(ValueError):
        tail.Cap(.1, 3)


def test_exact_margins_and_disk_remainder():
    values = tail.force_caps()
    assert all(isinstance(x, Q) and 0 < x < 6 for x in values)
    assert all(x > Q(1, 3) for x in tail.inward_margins())
    assert all(x > Q(1, 20) for x in tail.refined_margins(5))
    assert tail.refined_margins(4)[1] < 0
    with pytest.raises(ValueError):
        tail.force_caps(0)
    weights = np.array(tail.WEIGHTS)
    row = abs(tail.feedback_matrix(-100, 100))@weights/weights
    assert max(row) == row[4] == 14760
    assert tail.feedback_bound() == 14760*tail.T_MAX/tail.RHO*2*tail.DELTA/9**3
    assert tail.feedback_bound() < Q(102, 10**20)
    decay = tail.D_MIN*Q(8, 9)
    assert decay == Q(88, 100)
    assert tail.feedback_bound()/decay < Q(1152, 10**21)
    y = 9*tail.T_MAX/tail.RHO
    assert 2*tail.DELTA*y**9/(729*(1-y)) < Q(3, 10**142)
    assert tail.DELTA*y**9/(81*(1-y)) < Q(13, 10**142)


def test_axis_spatial_costs():
    curvature = 4*tail.DELTA/tail.RHO
    assert curvature == 1
    t = tail.T_MAX
    support = 7*Q(1, 10**12)*100**2+2*t*100**2
    # Static log curvatures and alpha/c use the #437 parameter box.
    assert 14*(curvature+10**4*t)+2*curvature*Q(1, 2)+28*t*curvature+support < 16
    assert tail.K < Q(1, 4)


def example_state():
    state = np.random.default_rng(24).normal(size=(2, 8, 13))*.015
    state[:, 0, 0] = state[:, 1, 0]
    state[0, 4:6, 0] = [.63, -.34]
    return state


def test_all_columns_against_untruncated_equations(setup):
    # At this T the two bases coincide. Changing any higher velocity
    # or any position above 9 cannot affect orders <= 8.
    T = float(tail.RHO)/9
    state = example_state()
    state[:, 7, :] *= T
    state[0, :, 9] = 0.
    model = probe.reg.Disk(setup, state, T)
    low = state[:, :, :9].copy()
    base = probe.reg.Disk(setup, low, T).rhs(low)[1]
    for direction in np.eye(8):
        trial = state.copy()
        trial[0, :, 9] = direction
        trial[0, 7, 9] *= T
        change = model.rhs(trial)[1, :, :9]-base
        change[7] /= T
        np.testing.assert_allclose(change[:, :8], 0., atol=1.e-12)
        expected = tail.feedback_matrix(*state[0, 4:6, 0])@direction/9
        np.testing.assert_allclose(change[:, 8], expected, atol=2.e-12, rtol=1.e-12)


def test_change_of_basis_including_constraints(setup):
    state = example_state()
    normal = probe.Replay(setup, state, .3, 1)
    wide = probe.Replay(setup, state, .3, 64)
    powers = 64.**(2*np.arange(13))
    for constraints in (False, True):
        expected = normal.rhs(state, constraints)
        result = wide.rhs(wide.initial, constraints)/powers
        if constraints:
            result[1] /= 64  # momentum is divided by sqrt(z)
        np.testing.assert_allclose(result, expected, rtol=1.e-13, atol=1.e-13)


@pytest.mark.parametrize("index", [0, 1])
def test_replay_and_failures(index):
    data = json.loads(ARCHIVE.read_text())
    assert not data["continuum_verified"]
    assert data["force_caps"] == list(map(float, tail.force_caps()))
    g = data["grids"][index]
    rows = g["runs"]
    assert probe.score(rows) == g["summary"]
    assert all(g["summary"]["checks"].values())
    rows[0]["late"][0].update(axis=False, retained=1.1, force=1.e-16)
    rows[1]["late"][0]["tail"][0] = .01
    rows[3]["late"][0]["zeros"] = [[0, 7, 3]]
    assert not any(probe.score(rows)["checks"].values())
    with pytest.raises(ValueError):
        probe.score(rows[:-1])
