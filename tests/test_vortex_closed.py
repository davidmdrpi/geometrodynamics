"""Closed reflection, constraint matching and the b/2 tail criterion."""
from copy import deepcopy
from fractions import Fraction as Q
import json

import numpy as np
import pytest

from experiments.closure_ledger import vortex_closed_probe as probe
from geometrodynamics.bulk import vortex_bridge as bridge, vortex_closed as closed
from geometrodynamics.bulk.vortex_handoff import certify, project


@pytest.fixture(scope="module")
def archive():
    return json.loads((probe.ARCHIVE/"probe.json").read_text())


@pytest.fixture(scope="module")
def disk():
    return probe.reg.Disk(probe.FOCUS.opening.setup()[0], np.zeros((2, 8, 7)), 1.)


def test_bounds():
    assert all(isinstance(m, Q) and m > 0 for m in bridge.bridge_margins().values())
    assert bridge.FIRST == 5 and bridge.STRETCH == 16
    assert bridge.VEL[7]/16**5 < Q("1e-10")
    assert 25*Q(1, 6)**5 > 36*Q(1, 6)**6
    with pytest.raises(ValueError):
        bridge.variation(Q(1, 8))


@pytest.mark.parametrize("i", [0, 1])
def test_northern_extension(disk, i):
    data = json.loads(probe.SOURCE.read_text())["local"][i]["data"]
    t = float(data["T"])
    flux = .06587
    for x in np.r_[t*np.linspace(.2, 4.2, 61), np.linspace(.05, 2, 54)]:
        jets, rates, reserve, residual = closed.extend(data, disk, x, flux)
        assert reserve > .4 and max(abs(residual)) < 1.e-11
        if x <= t:
            assert abs(rates[3]-float(data["velocities"][3][0])) < 1.6e-9
            assert abs(rates[0]-rates[1]) < 1.e-13
        if x >= 1:
            np.testing.assert_allclose(jets[[2, 3, 4], 0], [0., np.pi/2, flux], atol=1.e-13)
            np.testing.assert_allclose(jets[:, 1], [0., -1., 0., 0., 0., 0., 0., 0.], atol=1.e-13)
            assert rates[3] == rates[4] == 0
    with pytest.raises(ValueError):
        closed.extend(data, disk, 0., flux)


def test_jets_are_derivatives(disk):
    data = json.loads(probe.SOURCE.read_text())["local"][1]["data"]
    for x in [.46, .63, .81]:
        h = 1.e-5
        left, mid, right = [closed.profiles(data, x*np.exp(u), .07)[0] for u in (-h, 0, h)]
        np.testing.assert_allclose((right[:, :2]-left[:, :2])/(2*h), mid[:, 1:],
                                   atol=2.e-7, rtol=2.e-8)


def test_all_handoffs_and_failures(archive, disk):
    assert not archive["continuum_launch_verified"]
    rows, caps = deepcopy(archive["runs"]), deepcopy(archive["extensions"])
    assert all(archive["checks"].values()) and probe.score(rows, caps) == archive["checks"]
    for r in rows:
        proof = certify(r["data"])
        assert all(isinstance(x, Q) for x in proof.values())
        assert {k: float(x) for k, x in proof.items()} == r["proof"]
        initial, t = project(r["data"], disk)
        model = probe.MovingDisk(disk.p, initial, t)
        assert max(model.defects(initial)) < 1.e-12
        assert max(r["late"]) < 1.e-7
    bad = deepcopy(rows[0]["data"])
    bad["v"][3][0] = ".81"
    with pytest.raises(ValueError, match="contraction"):
        certify(bad)
    rows[0]["projected"]["transfer"][0] = 1.e-5
    rows[1]["peak"]["R"] = 1.01
    rows[2]["projected"]["axis"] = 1.01
    rows[3]["volume_gap"] = .011
    caps[0]["minimum"] = -.1
    assert [k for k, ok in probe.score(rows, caps).items() if ok] == ["barrier"]
    with pytest.raises(ValueError):
        probe.score(rows[:-1], caps)


def test_independent_clock_transform(disk):
    # Compare a nontrivial state and its basis-motion term with #442.
    record = json.loads((probe.ARCHIVE/"b96.json").read_text())
    a, _, _ = probe.fit(record, 6)
    T = record["clock"]
    n = np.arange(7)
    factor = (9*T/probe.RHO)**n
    fixed = probe.reg.Disk(disk.p, a*factor, T)
    moving = probe.MovingDisk(disk.p, a, T)
    l = a[1, 1, 0]+3*a[1, 2, 0]
    np.testing.assert_allclose(fixed.rhs(a*factor)/factor-l*n*a, moving.rhs(a),
                               atol=1.e-15, rtol=1.e-9)
    record["incoming"][1] = .5
    with pytest.raises(ValueError, match="incoming"):
        probe.fit(record, 6)
