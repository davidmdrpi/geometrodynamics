"""Checks for continuation, invariant diagnostics and the two-grid verdict."""

from copy import deepcopy
import json

import numpy as np
import pytest

from experiments.closure_ledger import vortex_opening_probe as probe
from geometrodynamics.bulk.neck_opening import Radau5, expansions, geometry, kretschmann, rk4

DATA = probe.ROOT/"runs/20261226_vortex_opening_probe"


def test_constant_curvature_and_lorentzian_mixed_terms():
    # R_abcd R^abcd = 2d(d-1) k² for either sign of constant curvature.
    for k in (0., 1.3, -.75):
        h = (k, 0., -k)
        assert kretschmann(k, h, h, k, k) == pytest.approx(60*k**2)
    assert kretschmann(0, (0, 2, 0), (0, 1, 0), 0, 0) == -56


def test_null_signs_and_normalization():
    plus, minus = expansions(2, np.array([-3, -1, 0, 3]), 1)
    np.testing.assert_array_equal(plus, [-1, 0, .5, 2])
    np.testing.assert_array_equal(minus, [-2, -1, -.5, 1])


class Oscillator:
    matrix = np.array([[-1.]])

    @staticmethod
    def rhs(y, v):
        return -y


@pytest.mark.parametrize("implicit,order", [(True, 5), (False, 4)])
def test_orders(implicit, order):
    errors = []
    for n in (6, 12):
        m = Oscillator()
        step = Radau5(m, 1/n)
        y, v = np.ones((1, 1)), np.zeros((1, 1))
        for _ in range(n):
            y, v = step.advance(y, v) if implicit else rk4(m, y, v, 1/n)
        errors.append(np.linalg.norm(np.array([y.item(), v.item()])-[np.cos(1), -np.sin(1)]))
    assert errors[0]/errors[1] == pytest.approx(2**order, rel=.03)


def test_metric_trace_and_static_axis():
    p, modes = probe.setup()
    m = probe.ReturnTrial(p, modes, 48, .038).model
    y = np.zeros((8, m.n))
    g = geometry(m, y, y)
    np.testing.assert_allclose(g["plus"], -g["minus"])
    assert p["b"]**2*(m.tip[0]@g["angular"]) == pytest.approx(1, abs=1e-7)
    for phase in (0, np.pi/2):
        y, v = m.launch(modes, .00001, phase, -1)
        diag = probe.diagnose(m, y, v, p["b"])
        assert diag[3] < 1e-7
        assert abs(diag[4]) < 1e-7


@pytest.fixture(scope="module")
def archive():
    return json.loads((DATA/"probe.json").read_text())


def test_two_grid_evidence_and_stops(archive):
    runs = archive["runs"]
    assert len(runs) == 8
    for i, pair in enumerate(archive["pairs"]):
        rows = runs[2*i:2*i+2]
        assert probe.compare(rows) == pair
        assert pair["faster_at_four"]
        if pair["replay"]:
            assert pair["turnover"] and "back3" in pair["verified"]
        else:
            assert pair["verified"] == ([2, 4, 8] if pair["phase"] == 0 else [2, 4])
        for r in rows:
            x = np.loadtxt(DATA/r["file"], delimiter=",", skiprows=1)
            assert x.shape[1] == len(probe.HEADER.split(","))
            assert np.isfinite(x).all() and np.all(np.diff(x[:, 1]) > 0)
            assert r["end"] == "constraint" and not probe.accurate(x[-1, 7:13])
            assert probe.accurate(abs(x[:-1, 7:13]).max(axis=0))
            if not r["replay"]:
                continue
            events = {e["name"]: e for e in r["events"]}
            rev = events["turn"]["index"]
            assert x[rev-1, 3] > 0 >= x[rev, 3]
            late = events["back3"]["index"]
            assert np.max(x[:late+1, 21]) == 1
            assert np.max(x[late, 27:29]) < 0
            assert np.max(abs(x[:late+1, 17])) < 1e-6
            for e in r["events"][:len(pair["verified"])]:
                _, _, radius, rate, _, curve, *_ = e["cross"]
                # All time-space mixed components vanish by symmetry on the axis.
                assert curve >= 12*((1+rate**2)/radius**2)**2


@pytest.mark.parametrize("defect", ["axis", "integral", "direct", "clock", "rate", "K", "sign", "nan"])
def test_failed_milestone_cannot_be_skipped(archive, defect):
    rows = deepcopy(archive["runs"][-2:])
    e = rows[0]["events"][2]
    if defect in ("axis", "integral", "direct"):
        e["maxima"][{"axis": 3, "integral": 0, "direct": 5}[defect]] = .1
    elif defect == "sign":
        e["minimum_rate"] = -1.
    elif defect == "nan":
        e["cross"][5] = np.nan
    else:
        e["cross"][{"clock": 1, "rate": 3, "K": 5}[defect]] *= 1.1
    assert probe.compare(rows)["verified"] == [2, 4]
