"""The neck of the handle as a candidate antipodal detector."""

import json
import math
from pathlib import Path

import numpy as np
import pytest

from geometrodynamics.waves import antipodal_detector as det
from geometrodynamics.waves import neck_detector as neck
from geometrodynamics.waves.antipodal_complex_structure import (_solve_handle, handle_couplings,
                                                                handle_geometry)

ROOT = Path(__file__).resolve().parents[1]


def test_resonance_solver_on_a_known_barrier():
    exact = math.sqrt(2.75) - 0.5j
    found = neck.neck_resonance(lambda s: 3.0 / np.cosh(s) ** 2, 1.5 - 0.4j)
    assert abs(found - exact) < 1e-9


def test_potential_is_the_reduced_radial_operator():
    """V = k(k+2)/r^2 + (r^(3/2))''/r^(3/2) with r^2 = s^2 + 1, by finite differences."""
    s, step = np.linspace(-3, 3, 13), 1e-3
    root = lambda x: (x * x + 1.0) ** 0.75
    second = (root(s + step) - 2 * root(s) + root(s - step)) / step ** 2
    for k in (0, 2):
        expected = k * (k + 2) / (s * s + 1.0) + second / root(s)
        assert np.allclose(neck.neck_potential(k)(s), expected, atol=1e-6)


@pytest.mark.parametrize("k", range(4))
def test_isolated_resonance_decays_on_a_timescale_of_two_neck_radii(k):
    found = [neck.neck_resonance(neck.neck_potential(k), k + 1 - 0.5j, theta=t)
             for t in (0.9, 0.7)]
    assert abs(found[0] - found[1]) < 1e-9
    assert found[0].real == pytest.approx(k + 1, abs=0.005)
    assert 0.5 < -found[0].imag < 0.53


def test_leading_wkb_misses_the_lowest_resonance():
    """The reason registered prediction N1 failed."""
    found = neck.neck_resonance(neck.neck_potential(0), 1 - 0.5j)
    assert abs(found / neck.barrier_top_estimate(0) - 1) == pytest.approx(0.24, abs=0.005)


@pytest.mark.parametrize("a,returned,centre", [(0.15, 0.99899, -0.445), (0.3, 0.96431, -0.620)])
def test_closed_handle_returns_the_energy_after_half_a_period(a, returned, centre):
    """Decay of the isolated neck does not describe the closed handle."""
    start, middle, end = neck.closed_return(a, neck.gaussian_packet(a),
                                            [0.0, math.pi / 2, math.pi])
    assert start == (pytest.approx(1.0, abs=1e-6), pytest.approx(1.0))
    assert middle[0] < 1e-6
    assert end[0] == pytest.approx(returned, abs=1e-4)
    assert end[1] == pytest.approx(centre, abs=2e-3)


def test_packet_clears_the_neck_in_a_crossing_time_not_in_two_radii():
    for a, inside in ((0.15, 0.9999), (0.3, 0.927)):
        b, S = handle_geometry(a)
        at = [e for e, _ in neck.closed_return(a, neck.gaussian_packet(a), [2 * b, S, 2 * S])]
        assert at[0] > inside and 0.8 < at[1] < 0.84 and at[2] < 0.04


def test_sign_of_the_phase_correlation_depends_on_the_packet():
    narrow, _ = neck.neck_packet_defect(0.1)
    wide, _ = neck.neck_packet_defect(0.1, neck.wide_packet(0.1))
    assert neck.phase_correlation(narrow) == pytest.approx(-0.5328, abs=1e-3)
    assert neck.phase_correlation(wide) == pytest.approx(0.6945, abs=1e-3)
    assert neck.phase_correlation(0.0) == 1.0


def test_registered_packet_breaks_the_rule_and_the_outside_control_keeps_it():
    defect, mean = neck.neck_packet_defect(0.2)
    assert defect == pytest.approx(2.9205, abs=1e-3) and mean > 1
    finer, _ = neck.neck_packet_defect(0.2, refine=2)
    assert finer == pytest.approx(defect, rel=1e-5)
    outside = handle_couplings(0.2, det.gaussian_profile(0.35))
    assert neck.packet_defect(*outside) < 1e-3


def test_neck_packet_excites_only_even_modes_and_odd_ones_keep_the_rule():
    _, parity, overlap = zip(*_solve_handle(0.2, 0, 60.0, False, 1, 12,
                                            lambda s: np.exp(-(s / 0.04) ** 2), region=0))
    odd = np.array(parity) < 0
    assert np.max(np.abs(np.array(overlap)[odd])) < 1e-12 < np.max(np.abs(overlap))
    phases = neck.transport_phases(0.1, (0.2, 1.0, 1.5))
    assert abs(phases[1][0][1] - 1j) < 0.03
    assert abs(phases[1][1][1] + 1) < 0.02                  # at the first resonance
    assert phases[1][2][1].imag < -0.9 and phases[-1][2][1].imag > 0.9


def test_internal_oscillator_must_be_tuned():
    omega, parity, h = handle_couplings(0.1, det.gaussian_profile(0.35, 0.0), omega_max=20.0)
    coupling, rabi = h * (1 + parity), 0.02
    centre, half = neck.detuning_half_width(omega, coupling, 0, rabi)
    assert half / rabi == pytest.approx(2.0, abs=0.02)
    assert abs(centre - omega[0]) < rabi / 5
    assert neck.resonant_uptake(omega, coupling, 0, omega[0], rabi) > 0.99
    assert neck.resonant_uptake(omega, coupling, 0, omega[0] + 0.5, rabi) < 0.02


def test_constant_coupling_reduces_to_free_motion_and_is_symplectic():
    omega = np.array([1.5, 2.5, 3.5])
    S = neck.static_exchange(omega, np.zeros(3), 1.5, 0.0, [math.pi])[0]
    w = np.r_[omega, 1.5]
    assert np.allclose(S, np.block([[np.diag(np.cos(math.pi * w)), np.diag(np.sin(math.pi * w))],
                                    [-np.diag(np.sin(math.pi * w)), np.diag(np.cos(math.pi * w))]]))
    S = neck.static_exchange(omega, np.ones(3), 1.7, 0.3, [2.0])[0]
    assert det.symplectic_defect(S) < 1e-12
    with pytest.raises(ValueError):
        neck.static_exchange(omega, np.ones(3), 1.7, 50.0, [1.0])


def test_filled_cap_has_no_neck():
    with pytest.raises(ValueError):
        _solve_handle(0.2, 0, 10.0, True, 1, 12, np.cos, region=0)


def test_archives_keep_the_failed_gate_and_the_failed_predictions():
    runs = sorted((ROOT / "experiments/closure_ledger/runs").glob(
        "*_neck_detector_probe/probe.json"))
    first, last = json.loads(runs[0].read_text()), json.loads(runs[-1].read_text())
    assert first["verdict_class"] == "UNRESOLVED_GATE_FAILURE"
    assert all(t["pass"] for t in last["tests"][:3])
    assert {"inside_bisected", "inside_cutoff_8", "outside_bisected",
            "outside_cutoff_8"} <= set(last["g2_components"]["0.1"])
    assert first["failed_predictions"] == last["failed_predictions"] == [
        "N1_no_memory", "N2_wrong_phase"]
    assert last["verdict_class"] == "REGISTERED_PREDICTION_FAILED"
