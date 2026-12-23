"""Holonomy detector for a neutral field, with the spherical Gauss law solved."""

import math

import numpy as np
import pytest

from geometrodynamics.waves import antipodal_detector as det
from geometrodynamics.waves import flux_detector as fd
from geometrodynamics.waves import neck_launch as nl
from geometrodynamics.waves.antipodal_complex_structure import handle_geometry, handle_spectrum


@pytest.mark.parametrize("reflection", [-1, 1])
def test_modes_are_the_handle_modes(reflection):
    modes = fd.spherical_modes(0.3, reflection, 12.0)
    expected = [w for w, p in handle_spectrum(0.3, 0, omega_max=12.0) if p == reflection]
    assert modes["omega"] == pytest.approx(expected, rel=1e-8)
    gram = (modes["phi"].T * (modes["w"] * modes["rho"] ** 3)) @ modes["phi"]
    assert gram == pytest.approx(np.eye(len(gram)), abs=1e-9)


@pytest.mark.parametrize("zeta, Z", [(1.0, lambda p: 1 + p), (0.5, np.exp), (0.0, lambda p: 1 / (1 - p))])
def test_quadratic_form_is_the_expansion_of_the_exact_energy(zeta, Z):
    modes = fd.spherical_modes(0.3, -1, 12.0)
    density = modes["w"] / modes["rho"] ** 3
    flux = fd.shell_flux(modes["s"], 0.1, 0.02, -1)
    field = modes["phi"] @ np.linspace(1, 0.2, modes["phi"].shape[1])
    # Half-circle nodes: both signs of s are needed because the flux is odd.

    def energy(pi, amplitude):
        return sum(np.sum(density / 2 * (pi + sign * flux) ** 2 / Z(sign * amplitude * field)) / 2
                   for sign in (1, -1)) / 2
    e = 1e-3
    mixed = (energy(e, e) - energy(e, -e) - energy(-e, e) + energy(-e, -e)) / (4 * e * e)
    second = (energy(0, e) - 2 * energy(0, 0) + energy(0, -e)) / e ** 2
    assert mixed == pytest.approx(-np.sum(density * flux * field) / 2, rel=1e-4)
    assert second == pytest.approx(zeta * np.sum(density * flux ** 2 * field ** 2) / 2, rel=1e-4, abs=1e-4)


def test_static_charges_do_not_drive_the_holonomy():
    """Electrostatic field of a neutral charge: no net emf round the loop."""
    modes = fd.spherical_modes(0.3, 1, 12.0)
    density = modes["w"] / modes["rho"] ** 3
    enclosed = np.where(modes["s"] < 0.1, 1.0, 0.0)
    constant = -np.sum(density * enclosed) / np.sum(density)
    assert np.sum(density * (enclosed + constant)) == pytest.approx(0, abs=1e-9 * np.sum(density))
    assert np.sum(density * (enclosed + constant) * modes["phi"][:, 0]) != pytest.approx(0, abs=1e-3)


@pytest.mark.parametrize("reflection", [-1, 1])
def test_shells_start_neutral_and_leave_unit_flux(reflection):
    s = np.linspace(0, 1, 201)
    assert np.max(np.abs(fd.shell_flux(s, 0.0, 0.01, reflection))) < 1e-14
    flux = fd.shell_flux(s, 0.5, 0.01, reflection)
    assert flux[(s > 0.05) & (s < 0.45)] == pytest.approx(1)
    assert np.max(np.abs(flux[s > 0.55])) < 1e-6


def invented(tau, *, geometric=False):
    """A spectrum that obeys the half-period rule, with one node per mode."""
    omega = 2.5 + 2 * np.arange(40)
    t = np.linspace(-5, 5, 401) * tau
    pulse = np.exp(-(t / tau) ** 2 / 2)
    size = omega * np.exp(-omega / 60)
    return dict(t=t, flux=np.outer(pulse, size), load=np.outer(pulse, size), density=np.ones(40),
                phi=np.eye(40), omega=omega, loop=1.0, geometric=geometric)


def test_reduces_to_the_known_contacts_without_the_square():
    """Same detector rows as neck_launch, up to the normalisation of v and the coupling's sign."""
    tau, angle = 0.02, 1e-3
    one = invented(tau)
    new, _ = fd.flux_contacts(one, 2.5, zeta=0.0, angle=angle)
    coupling = one["load"][200]
    old, _ = nl.pulsed_contacts(one["omega"], coupling, tau, detector_frequency=2.5, angle=angle,
                                steps=40, counterterm=0.0)
    passed = np.linalg.norm(coupling / np.sqrt(one["omega"]) * np.exp(-(one["omega"] * tau) ** 2 / 2))
    scale = tau * math.sqrt(2 * math.pi) * passed / fd.contact_vector(one, 2.5)[1]
    field = np.r_[0:40, 41:81]
    late = 2.5 * one["t"][-1]                                # the old map stops before 3 pi
    q, p = old[40].copy(), old[81].copy()
    old[40], old[81] = math.cos(late) * q + math.sin(late) * p, math.cos(late) * p - math.sin(late) * q
    for row in (40, 81):
        assert new[row, field] == pytest.approx(-scale * old[row, field], abs=2e-3 * angle)


@pytest.mark.parametrize("geometric", [False, True])
def test_weak_contact_reads_its_own_vector_on_an_exact_spectrum(geometric):
    from geometrodynamics.waves.holonomy_detector import mode_response
    S, v = fd.flux_contacts(invented(0.02, geometric=geometric), 2.5, angle=1e-3)
    size, ratio, overlap = mode_response(S, v)
    assert size == pytest.approx(1e-3, rel=1e-3)
    assert ratio < 1e-3 and overlap == pytest.approx(1, abs=1e-6)
    assert det.symplectic_defect(S) < 1e-10


def test_repeated_weak_contacts_converge_on_an_exact_spectrum():
    one = invented(0.02)

    def error(triples):
        S, v = fd.flux_contacts(one, 2.5, zeta=0.0, angle=math.pi / 4 / triples)
        return nl.score(np.linalg.matrix_power(S, triples), v)[0]
    coarse, fine = error(64), error(256)
    assert fine < 0.02
    assert fine < coarse / 3


def test_coherence_is_the_closed_formula():
    defect = np.array([0.3, 1.1, math.pi, 5.0])
    for n in (1, 2, 7, 64):
        closed = np.exp(-0.5j * (n - 1) * defect) * np.sin(n * defect / 2) / (n * np.sin(defect / 2))
        assert fd.coherence(defect, n) == pytest.approx(closed, abs=1e-12)
    assert fd.coherence([0.0], 9)[0] == pytest.approx(1)


def detuned():
    one = invented(0.02)
    one["omega"] = one["omega"] + 0.04 * np.sin(3 * np.arange(40)) * np.linspace(0.2, 1, 40)
    return one


@pytest.mark.parametrize("triples", [1, 4, 32])
def test_weak_response_on_a_detuned_spectrum_follows_the_coherence_formula(triples):
    from geometrodynamics.waves.holonomy_detector import mode_response
    one = detuned()
    S, v = fd.flux_contacts(one, 2.5, angle=1e-4 / triples)
    size, ratio, overlap = mode_response(np.linalg.matrix_power(S, triples), v)
    A, B = fd.first_order_response(one, 2.5, triples)
    norm = np.linalg.norm(A)
    assert (size / 1e-4, ratio, overlap) == pytest.approx(
        (norm, np.linalg.norm(B) / norm, abs(A @ v) / norm), rel=2e-3, abs=2e-3)


def test_dephasing_alone_explains_the_error_of_many_weak_contacts():
    one = detuned()
    S, v = fd.flux_contacts(one, 2.5, zeta=0.0, angle=math.pi / 4 / 256)
    simulated = nl.score(np.linalg.matrix_power(S, 256), v)[0] / math.sin(math.pi / 4) ** 2
    predicted = fd.dephasing_error(one, 2.5, math.pi / 4, 256)
    assert simulated > 0.3
    assert simulated == pytest.approx(predicted, abs=0.02)
    assert fd.dephasing_error(invented(0.02), 2.5, math.pi / 4, 256) < 1e-9


def test_local_square_is_at_least_the_projected_one():
    """Cauchy-Schwarz: C int Phi^2 phi^2 / rho^3 >= (int Phi phi / rho^3)^2."""
    modes = fd.spherical_modes(0.2, -1, 40.0)
    one = fd.contact(0.2, modes, 2 * handle_geometry(0.2)[0])
    middle = len(one["t"]) // 2
    local = one["loop"] * (one["phi"].T * (one["flux"][middle] ** 2 * one["density"])) @ one["phi"]
    projected = np.outer(one["load"][middle], one["load"][middle])
    assert np.min(np.linalg.eigvalsh(local - projected)) > -1e-9 * np.max(np.abs(local))


def test_which_flat_bundles_have_a_holonomy_mode():
    sigma = [np.array(m, complex) for m in ([[0, 1], [1, 0]], [[0, -1j], [1j, 0]], [[1, 0], [0, -1]])]
    su2 = [1j * m for m in sigma]
    alice = 1j * sigma[1]
    assert fd.flat_directions(np.eye(2), su2[2:]) == 1          # U(1), charge kept
    assert fd.flat_directions(alice, su2[2:]) == 0              # Alice: charge flips
    assert fd.flat_directions(alice, su2) == 1                  # same monodromy, full SU(2)
    assert fd.flat_directions(-np.eye(2), su2) == 3


def test_five_plet_higgs_gives_the_alice_direction_a_mass_and_a_charge():
    T = [np.array(m, float) for m in ([[0, 0, 0], [0, 0, 1], [0, -1, 0]],
                                      [[0, 0, -1], [0, 0, 0], [1, 0, 0]],
                                      [[0, 1, 0], [-1, 0, 0], [0, 0, 0]])]
    higgs = np.diag([1, 1, -2.0]) / math.sqrt(6)
    monodromy = np.diag([1.0, -1, -1])

    def bracket(x, y):
        return x @ y - y @ x
    moved = [bracket(t, higgs) for t in T]
    mass = np.array([[np.sum(x * y) for y in moved] for x in moved])
    assert mass == pytest.approx(np.diag([3.0, 3.0, 0.0]))
    assert monodromy @ higgs @ monodromy.T == pytest.approx(higgs)
    signs = [np.sum((monodromy @ t @ monodromy.T) * t) / 2 for t in T]
    assert signs == pytest.approx([1, -1, -1])                 # T1 survives the twist
    assert bracket(T[2], bracket(T[2], T[0])) == pytest.approx(-T[0])          # and has charge 1
    # The charge-1 part of the 5-plet is exactly what the gauge field absorbs.
    for eaten in moved[:2]:
        assert bracket(T[2], bracket(T[2], eaten)) == pytest.approx(-eaten)
