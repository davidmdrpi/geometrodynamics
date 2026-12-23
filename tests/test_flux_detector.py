"""Holonomy detector for a neutral field, with the spherical Gauss law solved."""

import json
import math
from pathlib import Path

import numpy as np
import pytest
from scipy.interpolate import CubicSpline

from geometrodynamics.waves import antipodal_detector as det
from geometrodynamics.waves import flux_detector as fd
from geometrodynamics.waves import neck_launch as nl
from geometrodynamics.waves.antipodal_complex_structure import handle_geometry, handle_spectrum

RUNS = Path(__file__).resolve().parents[1] / "experiments" / "closure_ledger" / "runs"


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


def evolve_on_a_grid(a, modes, one, angle, amplitudes, *, zeta=1.0, per_b=16):
    """Detector amplitude after three contacts from phi(s, t), Pi and theta on a grid.

    Uses the modes only for the initial field. The loop integral is the closed form.
    """
    b, S = handle_geometry(a)
    length = S + math.pi / 2 - a
    n = round(length * per_b / b)
    h, s = length / n, np.linspace(0, length, n + 1)

    def cubed(x):
        return np.where(x < S, np.hypot(x, b), np.sin(np.minimum(a + np.maximum(x - S, 0), math.pi / 2))) ** 3
    here, between = cubed(s), cubed((s[1:] + s[:-1]) / 2)
    potential = np.where(s < S, 0.0, 2.25)
    loop = (2 * S / (b * b * math.sin(a)) + math.cos(a) / math.sin(a) ** 2 - math.log(math.tan(a / 2)))
    tau, frequency, omega = 2 * b, 2.5, modes["omega"]
    norm = fd.contact_vector(one, frequency)[1]
    start = amplitudes * np.exp(4j * omega * tau)                                  # at t = -4 tau
    nodes, first = np.unique(np.r_[0, modes["s"], length], return_index=True)
    basis = CubicSpline(nodes, np.vstack([0 * omega, modes["phi"], 0 * omega])[first])(s)
    phi, velocity = basis @ (start.real / np.sqrt(omega)), basis @ (start.imag * np.sqrt(omega))
    flux_round, theta, t = 0.0, 0.0, -4 * tau
    steps = math.ceil(3 * math.pi / (0.9 * h))
    dt = 3 * math.pi / steps

    def force():
        f = np.zeros_like(phi)
        f[1:-1] = np.diff(between * np.diff(phi)) / h ** 2 / here[1:-1] - potential[1:-1] * phi[1:-1]
        k, drive = round(t / math.pi), 0.0
        since = t - k * math.pi
        if 0 <= k < 3 and abs(since) <= 4 * tau * (1 + 1e-9):
            strength = (math.sin(angle) if k == 1 else math.tan(angle / 2)) / norm * math.sqrt(loop / frequency)
            flux = strength * fd.shell_flux(s, tau * math.exp(-since ** 2 / 2 / tau ** 2), b / 4, -1)
            f += (flux_round * flux - zeta * flux ** 2 * phi) / here ** 2
            drive = 2 * h * np.sum(flux * phi / here)
        return f, loop * flux_round - drive
    f, g = force()
    for _ in range(steps):
        velocity += dt / 2 * f
        theta += dt / 2 * g
        phi += dt * velocity
        flux_round -= dt * frequency ** 2 / loop * theta
        t += dt
        f, g = force()
        velocity += dt / 2 * f
        theta += dt / 2 * g
    scale = math.sqrt(loop / frequency)
    return (flux_round * scale - 1j * theta / scale) * np.exp(-4j * frequency * tau)


def test_grid_evolution_without_modes_gives_the_same_detector_amplitude():
    a, angle = 0.12, math.pi / 32                              # one triple of the N = 8 schedule
    b = handle_geometry(a)[0]
    modes = fd.spherical_modes(a, -1, 4 / b)
    one = fd.contact(a, modes, 2 * b)
    S, v = fd.flux_contacts(one, 2.5, angle=angle)
    m = len(v)
    row = S[:, :m] @ v
    assert evolve_on_a_grid(a, modes, one, angle, v + 0j) == pytest.approx(
        row[m] + 1j * row[2 * m + 1], rel=0.01)


def test_a_massive_flux_has_waves_above_the_constant_one():
    """mu in omega^2 = m^2 + mu^2 for spherical flux of a massive field round the whole loop."""
    from scipy.linalg import eigh
    a, n = 0.1, 800
    b, S = handle_geometry(a)
    half = S + math.pi / 2 - a
    s = b * np.sinh(np.linspace(-1, 1, n + 1) * math.asinh(half / b))
    middle = (s[1:] + s[:-1]) / 2

    def cubed(x):
        x = np.abs(x)
        return np.where(x < S, np.hypot(x, b), np.sin(np.minimum(a + np.maximum(x - S, 0), math.pi / 2))) ** 3
    gaps = np.r_[np.diff(middle), middle[0] + 2 * half - middle[-1]]
    link = 1 / (cubed(s[1:]) * gaps)
    matrix = np.diag(link + np.roll(link, 1))
    for i in range(n):
        j = (i + 1) % n
        matrix[i, j] -= link[i]
        matrix[j, i] -= link[i]
    # Phi_tt = rho^3 (Phi' / rho^3)': weight 1 / rho^3
    values = eigh(matrix, np.diag(np.diff(s) / cubed(middle)), eigvals_only=True, subset_by_index=[0, 3])
    assert abs(values[0]) < 1e-6
    assert np.sqrt(values[1:]) == pytest.approx([2.0, 3.16, 4.24], rel=0.01)


def test_archived_runs_agree_and_keep_the_failed_gate():
    first, second = (json.loads((RUNS / f"{stamp}_flux_detector_probe" / "probe.json").read_text())
                     for stamp in ("20261223T072025Z", "20261223T073204Z"))
    assert "after_registration" not in first
    for run in (first, second):
        passed = {t["name"].split("_")[0]: t["pass"] for t in run["tests"]}
        assert passed == {"G1": False, "G2": True, "G3": True, **{f"P{i}": True for i in range(1, 8)}}
        assert run["verdict_class"] == "UNRESOLVED_GATE_FAILURE"
        assert run["best_triples"] == 8
    for n, row in first["repeated_a_0.12"].items():
        assert second["repeated_a_0.12"][n]["relative_error"] == pytest.approx(row["relative_error"], rel=1e-8)
    assert second["after_registration"]["G1_against_bisected_reference"] < 1e-10


def test_archived_weak_contact_is_reproduced():
    archived = json.loads((RUNS / "20261223T072025Z_flux_detector_probe" / "probe.json").read_text())
    b = handle_geometry(0.12)[0]
    one = fd.contact(0.12, fd.spherical_modes(0.12, -1, 4 / b), 2 * b)
    S, v = fd.flux_contacts(one, 2.5, angle=1e-3)
    assert nl.score(S, v, 1e-3)[0] / math.sin(1e-3) ** 2 == pytest.approx(
        archived["weak"]["odd"]["0.12"]["relative_error"], rel=1e-5)
