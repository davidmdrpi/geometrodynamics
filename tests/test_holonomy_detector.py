"""The gauge holonomy of a rigid handle as a detector variable."""

import json
import math
from pathlib import Path

import numpy as np
import pytest

from geometrodynamics.waves import antipodal_detector as det
from geometrodynamics.waves import holonomy_detector as hd
from geometrodynamics.waves import neck_launch as nl
from geometrodynamics.waves.antipodal_complex_structure import handle_geometry
from geometrodynamics.waves.neck_restoring import pulse_multiplier

RUNS = Path(__file__).resolve().parents[1] / "experiments" / "closure_ledger" / "runs"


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


def test_mode_response_of_known_maps():
    v = np.array([0.6, 0.8])
    turn = np.zeros((6, 6))                     # z_d = i v.z
    turn[2, 3:5], turn[5, :2] = -v, v
    assert hd.mode_response(turn, v) == pytest.approx((1, 0, 1), abs=1e-12)
    single = np.zeros((6, 6))                   # reads one quadrature only
    single[2, :2] = v
    assert hd.mode_response(single, v)[1] == pytest.approx(1)


def test_background_modes_add_up_to_the_static_background():
    row = hd.holonomy_channel(0.3, 2, omega_max=200.0, background_modes=True)
    low = row["omega"] < 50
    total = row["static"] @ row["cross"]
    assert np.max(np.abs(total - row["h"])[low]) < 1e-5 * np.max(np.abs(row["h"][low]))


@pytest.fixture(scope="module")
def grazing():
    tau = 2 * math.sin(0.3) / 21
    return tau, hd.holonomy_channel(0.3, 20, omega_max=5 / tau, background_modes=True)


def test_pulse_wants_more_than_the_gauge_counterterm(grazing):
    tau, row = grazing

    def error(multiplier):
        return nl.score(*nl.pulsed_contacts(row["omega"], row["h"], tau, detector_frequency=2.5,
                                            counterterm=multiplier))[0]
    calculated = pulse_multiplier(row["omega"], row["h"], tau)
    assert calculated == pytest.approx(1.095, abs=0.005)
    assert error(row["multiplier"]) > 0.4
    assert error(calculated) < 0.1


def test_radiating_background_reads_the_wrong_vector_even_when_weak(grazing):
    tau, row = grazing
    held = hd.mode_response(*nl.pulsed_contacts(row["omega"], row["h"], tau, angle=1e-3,
                                                detector_frequency=2.5))
    free = hd.mode_response(*hd.radiating_contacts(row, tau, 2.5, angle=1e-3))
    assert held[1] < 0.01 and held[2] > 0.99
    assert free[1] > 0.2 and free[2] < 0.2


def test_held_weak_contact_has_a_gain_error_from_the_turning_detector(grazing):
    tau, row = grazing
    S, v = nl.pulsed_contacts(row["omega"], row["h"], tau, angle=1e-3, detector_frequency=2.5)
    size = hd.mode_response(S, v)[0] / 1e-3
    assert size == pytest.approx(np.linalg.norm(v * hd.turning_factor(row["omega"], tau, 2.5)), rel=3e-3)
    # The small antilinear part is not the accuracy.
    assert nl.score(S, v, 1e-3)[0] / math.sin(1e-3) ** 2 == pytest.approx(0.350, abs=0.003)


def first_order_response(row, tau, readout, reach=5.0):
    """``(|A|, |B|/|A|, overlap)`` per unit angle from integrals over the coupling, no stepping."""
    omega, even = row["omega"], row["even"]
    t = np.linspace(-reach * tau, readout, 24001)
    dt = t[1] - t[0]
    pulse = sum(g * np.exp(-((t - i * math.pi) / tau) ** 2 / 2) for i, g in enumerate((0.5, 1, 0.5)))
    pulse /= tau * math.sqrt(2 * math.pi)

    def running(f):
        return np.concatenate([np.zeros((len(f), 1)), np.cumsum((f[:, 1:] + f[:, :-1]) / 2, axis=1)], 1) * dt
    phase = np.outer(even, t)
    cos, sin = np.cos(phase), np.sin(phase)
    # Retarded solution of r'' + e^2 r = e^2 static pulse.
    r = (row["static"] * even)[:, None] * (sin * running(cos * pulse) - cos * running(sin * pulse))
    coupling = np.outer(row["h"] - row["static"] @ row["cross"], pulse) + row["cross"].T @ r
    coupling /= 2 * np.sqrt(omega)[:, None]              # the field is q = (z + conj z) / 2
    ends = np.ones_like(t)
    ends[[0, -1]] = 0.5
    A = (coupling * np.exp(1j * np.outer(2.5 - omega, t))) @ ends * dt
    B = (coupling * np.exp(1j * np.outer(2.5 + omega, t))) @ ends * dt
    v = row["h"] / np.sqrt(omega) * np.exp(-(omega * tau) ** 2 / 2)
    unit = np.linalg.norm(v)
    size = np.linalg.norm(A)
    return size / unit, np.linalg.norm(B) / size, abs(A @ v) / unit / size


@pytest.mark.parametrize("late", [False, True])
def test_weak_radiating_contact_against_a_first_order_integral(grazing, late):
    tau, row = grazing
    readout = 3 * math.pi if late else 3 * math.pi - 5 * tau
    size, ratio, overlap = hd.mode_response(
        *hd.radiating_contacts(row, tau, 2.5, angle=1e-3, readout=readout))
    expected = first_order_response(row, tau, readout)
    assert (size / 1e-3, ratio, overlap) == pytest.approx(expected, rel=5e-3)


def test_fixed_readout_does_not_depend_on_the_pulse_truncation(grazing):
    tau, row = grazing
    short, long = (hd.mode_response(*hd.radiating_contacts(
        row, tau, 2.5, angle=1e-3, reach=reach, readout=3 * math.pi)) for reach in (5.0, 7.0))
    assert short == pytest.approx(long, rel=1e-3)
    with pytest.raises(ValueError):
        hd.radiating_contacts(row, tau, 2.5, readout=2 * math.pi)


def test_archived_runs_agree_and_keep_the_failed_gate():
    first, second, third = (json.loads((RUNS / f"{stamp}_holonomy_detector_probe" / "probe.json").read_text())
                     for stamp in ("20261223T054750Z", "20261223T055159Z", "20261223T060816Z"))
    for other in (second, third):
        assert other["verdict_class"] == first["verdict_class"]
        assert [t["pass"] for t in other["tests"]] == [t["pass"] for t in first["tests"]]
        for group in ("k20_x2", "k0_same_tau", "k20_x0.5", "k20_x2_radiating"):
            for a, row in first[group].items():
                for key in ("response_error", "action_balance"):
                    assert other[group][a][key] == pytest.approx(row[key], rel=1e-8)
    passed = {t["name"].split("_")[0]: t["pass"] for t in first["tests"]}
    assert passed == {"G1": True, "G2": True, "G3": False,
                      "H1": False, "H2": True, "H3": False, "H4": True}
    assert first["verdict_class"] == "UNRESOLVED_GATE_FAILURE"
