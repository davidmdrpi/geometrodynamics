"""The gauge holonomy of a rigid handle as a detector variable."""

import math

import numpy as np
import pytest

from geometrodynamics.waves import antipodal_detector as det
from geometrodynamics.waves import holonomy_detector as hd
from geometrodynamics.waves import neck_launch as nl
from geometrodynamics.waves.antipodal_complex_structure import handle_geometry


@pytest.mark.parametrize("a", [0.05, 0.1, 0.3])
def test_mode_sits_in_the_neck(a):
    c, share = hd.loop_constant(a)
    assert share == pytest.approx(1 - math.sin(a) ** 2 / 2, abs=0.006)
    assert c == pytest.approx(math.sin(a) ** 4 / 2, rel=0.005)


@pytest.mark.parametrize("a", [0.1, 0.3])
@pytest.mark.parametrize("k", [0, 1])
def test_gauge_invariance_fixes_the_counterterm(a, k):
    row = hd.holonomy_channel(a, k, source="centre", omega_max=40.0)
    net = row["seagull"] - row["softening"]
    assert net > 0
    assert net == pytest.approx(hd.loop_stiffness(a, k), rel=1e-4)


def test_stiffness_vanishes_when_the_field_cannot_go_round():
    row = hd.holonomy_channel(0.3, 10, omega_max=40.0)
    assert row["seagull"] / row["softening"] == pytest.approx(1.0, abs=1e-9)


def test_uniform_background_does_not_couple():
    G = hd._matrices(0.3, 0, 40.0, 1, 12)[2]
    load = np.ones(len(G)) @ (G - G.T)
    assert np.max(np.abs(load[1:-1])) < 1e-12


def test_lattice_twist_gives_the_same_stiffness():
    """Response of a charged field on a ring of sites to a phase around the handle."""
    a, sites = 0.3, 4000
    b, S = handle_geometry(a)
    length = 2 * S + math.pi - 2 * a
    d = length / sites

    def radius(x):
        y = np.abs((x + length / 2) % length - length / 2)
        return np.where(y < S, np.hypot(y, b), np.sin(a + np.maximum(y - S, 0))), y < S
    import scipy.sparse as sp
    from scipy.sparse.linalg import spsolve
    s = np.arange(sites) * d
    r, inside = radius(s)
    middle = radius(s + d / 2)[0]
    link = middle ** 3 / d
    onsite = np.where(inside, 0, 2.25) * r ** 3 * d + link + np.roll(link, 1)
    share = middle ** -3 / np.sum(middle ** -3)
    i, j = np.arange(sites), (np.arange(sites) + 1) % sites
    unit = np.zeros(sites, complex)
    unit[0] = 1

    def response(theta):
        hop = -link * np.exp(1j * theta * share)
        K = sp.coo_matrix((np.r_[onsite, hop, hop.conj()], (np.r_[i, i, j], np.r_[i, j, i])))
        return spsolve(K.tocsc(), unit)[0].real
    theta = 0.05
    stiffness = (response(0) - response(theta)) / (2 * (1 - math.cos(theta)))
    assert stiffness == pytest.approx(hd.loop_stiffness(a, 0), rel=1e-3)


@pytest.mark.parametrize("factor, bound", [(10, 5e-3), (30, 4e-4)])
def test_fast_background_reduces_to_the_held_one(factor, bound):
    """Invented spectrum: background modes far above 1/tau follow the source."""
    tau, omega = 0.05, 2.5 + 2 * np.arange(60)
    h, even = omega * np.exp(-omega / 200), factor / 0.05 * np.linspace(1, 2, 4)
    kept = np.sum(h ** 2 / omega ** 2)
    channel = dict(omega=omega, h=h, even=even, static=np.full(4, 0.25), cross=np.tile(h, (4, 1)),
                   square=np.full((4, 4), kept), mixed=np.full(4, kept), multiplier=1.0)
    S, v = hd.radiating_contacts(channel, tau, 2.5)
    held, w = nl.pulsed_contacts(omega, h, tau, detector_frequency=2.5)
    assert np.allclose(v, w)
    assert np.max(np.abs(S - held)) < bound
    assert det.symplectic_defect(S) < 1e-9


def test_rejects_unknown_source():
    with pytest.raises(ValueError):
        hd.holonomy_channel(0.3, 2, source="nowhere", omega_max=10.0)
