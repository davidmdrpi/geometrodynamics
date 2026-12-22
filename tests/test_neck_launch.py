"""A detector that stays in the neck and reads the wave that comes back."""

import json
import math
from pathlib import Path

import numpy as np
import pytest

from geometrodynamics.waves import antipodal_detector as det
from geometrodynamics.waves import neck_launch as nl
from geometrodynamics.waves.antipodal_complex_structure import (handle_geometry,
                                                                handle_spectrum)

ROOT = Path(__file__).resolve().parents[1]
A = 0.1
TAU = 2 * handle_geometry(A)[0]


@pytest.fixture(scope="module")
def flux():
    return nl.breathing_couplings(A, "flux")


def result(modes, tau=TAU, w_d=2.5, **kwargs):
    S, v = nl.pulsed_contacts(*modes, tau, detector_frequency=w_d, **kwargs)
    return nl.score(S, v)


@pytest.mark.parametrize("background", ["flux", "uniform"])
@pytest.mark.parametrize("a", [0.06, 0.3])
def test_coupling_is_the_derivative_of_the_action(a, background):
    numerical, analytic = nl.couplings_by_finite_difference(a, background)
    assert numerical == pytest.approx(analytic, rel=1e-6)


@pytest.mark.parametrize("background", ["flux", "uniform"])
def test_modes_have_the_stated_parity(background):
    omega, h = nl.breathing_couplings(0.2, background, cutoff=0.4)
    expected = [w for w, p in handle_spectrum(0.2, 0, omega_max=0.4 / handle_geometry(0.2)[0])
                if p == nl.PARITY[background]]
    assert np.allclose(omega, expected, rtol=1e-10)
    assert np.all(np.isfinite(h)) and np.max(np.abs(h)) > 0


def test_flux_coupling_reads_both_quadratures(flux):
    error, balance = result(flux)
    assert error == pytest.approx(0.0661, abs=5e-4)
    assert balance == pytest.approx(0.0292, abs=5e-4)


def test_explicit_state_gives_the_one_particle_weight(flux):
    """One random state, both quadratures mixed, without the quadratic forms."""
    S, v = nl.pulsed_contacts(*flux, TAU, detector_frequency=2.5)
    m, rng = len(v), np.random.default_rng(5)
    x, p = (v * rng.normal() + 0.3 * rng.normal(size=m) / math.sqrt(m) for _ in range(2))
    size = math.sqrt(x @ x + p @ p)
    out = S @ np.r_[x, 0.0, p, 0.0] / size
    weight = ((v @ x) ** 2 + (v @ p) ** 2) / size ** 2
    assert weight > 0.5
    assert out[m] ** 2 + out[-1] ** 2 == pytest.approx(0.5 * weight, abs=0.0662)


def test_the_return_must_be_met_on_time(flux):
    b = handle_geometry(A)[0]
    assert result(flux, spacing=math.pi / 2)[0] > 0.5
    for shift in (-b, b):
        assert result(flux, spacing=math.pi + shift)[1] > 0.25


def test_detector_frequency_and_counterterm_are_needed(flux):
    assert result(flux, w_d=1.5)[1] > 1.0
    assert result(flux, w_d=0.5)[0] < 0.05                     # 1/2 = 5/2 modulo 2
    assert result(flux, counterterm=False)[0] > 0.5


def test_duration_error_alone_grows_with_duration():
    """At the slow-contact counterterm, part of why L3 failed. See docs/neck_launch.md."""
    b = handle_geometry(0.06)[0]
    omega, h = nl.breathing_couplings(0.06, "flux", cutoff=3.0)
    ideal = 2.5 + 2.0 * np.round((omega - 2.5) / 2.0)
    modes = (ideal, h * np.sqrt(ideal / omega))
    errors = [result(modes, t * b)[0] for t in (1.0, 2.0, 4.0)]
    assert errors[0] < errors[1] < errors[2]
    assert errors[2] == pytest.approx(0.0617, abs=1e-3)


def test_maps_are_symplectic(flux):
    S, _ = nl.pulsed_contacts(*flux, TAU, detector_frequency=2.5)
    assert det.symplectic_defect(S) < 1e-11


def test_short_contacts_reduce_to_kicks():
    omega = np.arange(20) + 1.5
    parity, h = (-1.0) ** np.arange(20), omega * np.exp(-omega / 4)
    S, v = nl.pulsed_contacts(omega, h, 1e-5, parity=parity, counterterm=False)
    assert np.allclose(v, det.one_particle_vector(omega, h), atol=1e-6)
    error, balance = nl.score(S, v)
    assert error < 1e-3 and balance < 1e-3


def test_archives():
    runs = sorted((ROOT / "experiments/closure_ledger/runs").glob("*_neck_launch_probe/probe.json"))
    first, last = json.loads(runs[0].read_text()), json.loads(runs[-1].read_text())
    for data in (first, last):
        assert data["failed_predictions"] == ["L3_longer_contacts_do_better"]
        assert all(t["pass"] for t in data["tests"][:3])
    for old, new in zip(first["tests"][3:], last["tests"][3:]):
        assert np.allclose(old["value"], new["value"], rtol=1e-6)
    same = last["after_registration"]["same_duration_2b_a_0.1"]
    assert same["gaussian_even"]["response_error"] > 4 * same["gaussian_odd"]["response_error"]
