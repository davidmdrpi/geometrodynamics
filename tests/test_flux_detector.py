"""Holonomy detector for a neutral field, with the spherical Gauss law solved."""

import json
import math
from pathlib import Path

import numpy as np
import pytest
from scipy.linalg import solve_banded

from experiments.closure_ledger import flux_detector_probe as probe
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
    assert flux[(s > 0.05) & (s < 0.45)] == pytest.approx(reflection)        # -1 right of the charge -2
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


def test_grid_evolution_of_all_24_contacts_gives_the_same_detector_amplitude():
    """Complex amplitude at t = 24 pi for the packets v and iv, 32 cells per b."""
    a, angle, triples = 0.12, math.pi / 4, 8
    b = handle_geometry(a)[0]
    modes = fd.spherical_modes(a, -1, 4 / b)
    one = fd.contact(a, modes, 2 * b, steps=40)
    modal = probe.modal_amplitudes(one, 2.5, angle, triples, len(one["omega"]))
    grid = probe.grid_run(a, modes, one, angle, triples, 32)["amplitudes"]
    assert np.max(np.abs(grid - modal) / np.abs(modal)) < 0.01
    assert np.mean(np.abs(grid) ** 2) == pytest.approx(0.22, abs=0.002)


def test_even_field_of_a_slow_contact_is_the_static_solution():
    """-(rho^3 u')'/rho^3 + V u = (g Phi)^2 / (2 rho^6), solved directly, without the balancing source."""
    a, angle, duration, cells = 0.12, 1e-3, 16, 16
    b, mouth = handle_geometry(a)
    modes = fd.spherical_modes(a, -1, 4 / b)
    one = fd.contact(a, modes, duration * b, steps=160, distance=2 / duration)
    moving = probe.grid_run(a, modes, one, angle, 1, cells, duration=duration, balanced=False)
    length = mouth + math.pi / 2 - a
    n = round(length * cells / b)
    s = np.linspace(0, length, n + 1)

    def cubed(x):
        return np.where(x < mouth, np.hypot(x, b), np.sin(np.minimum(a + np.maximum(x - mouth, 0), math.pi / 2))) ** 3
    link, width = cubed((s[1:] + s[:-1]) / 2) / s[1], s[1] * np.r_[0.5, np.ones(n - 1), 0.5]
    flux = math.sin(angle) / fd.contact_vector(one, 2.5)[1] * math.sqrt(one["loop"] / 2.5) * fd.shell_flux(
        s, 2 * b, b / 4, -1)
    diagonal = np.r_[link, 0] + np.r_[0, link] + width * cubed(s) * np.where(s < mouth, 0, 2.25)
    static = solve_banded((1, 1), np.array([np.r_[0, -link], diagonal, np.r_[-link, 0]]),
                          width * flux ** 2 / (2 * cubed(s)))
    assert moving["g_phi_even"][1] == pytest.approx(np.max(static), rel=5e-3)


def test_transfer_survives_without_the_balancing_source():
    a, triples = 0.12, 8
    b = handle_geometry(a)[0]
    modes = fd.spherical_modes(a, -1, 4 / b)
    one = fd.contact(a, modes, 2 * b, steps=40)
    run = probe.grid_run(a, modes, one, math.pi / 4, triples, 12, balanced=False,
                         project=fd.spherical_modes(a, -1, 8 / b))
    share = np.mean(np.abs(run["amplitudes"]) ** 2)
    assert share == pytest.approx(0.165, abs=0.01)                           # 0.17 on finer grids, 0.22 with it
    assert 1 - run["field_action"] == pytest.approx(share, abs=1e-3)
    assert run["g_phi_even"] == pytest.approx([-0.37, 0.51], abs=0.03)        # not a small correction


def test_shell_charges_follow_from_the_flux():
    """d_s Phi = charge: -2 at the centre and +1 on each side, or +1 and -1 on opposite sides."""
    def charge(reflection, left, right):
        return float(np.diff(fd.shell_flux(np.array([left, right]), 0.5, 0.01, reflection))[0])
    assert [charge(-1, *x) for x in ((-0.6, -0.4), (-0.1, 0.1), (0.4, 0.6))] == pytest.approx([1, -2, 1])
    assert [charge(1, *x) for x in ((-0.6, -0.4), (-0.1, 0.1), (0.4, 0.6))] == pytest.approx([1, 0, -1])


def test_flipping_every_charge_changes_no_score():
    b = handle_geometry(0.12)[0]
    one = fd.contact(0.12, fd.spherical_modes(0.12, -1, 3 / b), 2 * b)
    other = dict(one, flux=-one["flux"], load=-one["load"])
    scores, flipped = (probe.score((x, 2.5), angle=math.pi / 4, triples=4) for x in (one, other))
    assert flipped.keys() == scores.keys()
    for name in scores:
        assert flipped[name] == pytest.approx(scores[name], rel=1e-12), name


def test_packet_transfer_of_an_ideal_exchange():
    """A rotation by theta between the packet and the detector moves sin^2 of its action."""
    v, theta, n = np.array([0.6, 0.0, 0.8]), 0.7, 4
    turn = np.eye(n)
    turn[:3, :3] += (math.cos(theta) - 1) * np.outer(v, v)
    turn[3, :3], turn[:3, 3], turn[3, 3] = math.sin(theta) * v, -math.sin(theta) * v, math.cos(theta)
    zero = np.zeros((n, n))
    gain, loss = det.packet_transfer(np.block([[turn, zero], [zero, turn]]), 5 * v)
    assert np.r_[gain, loss] == pytest.approx([math.sin(theta) ** 2] * 4)


def test_eight_triples_move_a_finite_share_and_the_field_loses_as_much():
    b = handle_geometry(0.12)[0]
    built = fd.contact(0.12, fd.spherical_modes(0.12, -1, 4 / b), 2 * b, steps=40), 2.5
    row = probe.score(built, angle=math.pi / 4, triples=8)
    assert row["detector_action_gain"] == pytest.approx(0.2207, abs=1e-3)
    assert row["field_action_loss"] == pytest.approx(row["detector_action_gain"], abs=2e-4)
    assert row["gain_over_phase"] == pytest.approx([0.2190, 0.2223], abs=1e-3)
    assert row["relative_error"] > 0.6                                       # the target share is 1/2
    assert probe.direct_difference(built, 8) == pytest.approx(0.512, abs=0.01)
    assert probe.direct_difference(built, 64) < 0.01


def test_shell_energy_and_packet_amplitude():
    b = handle_geometry(0.12)[0]
    one = fd.contact(0.12, fd.spherical_modes(0.12, -1, 4 / b), 2 * b)
    norm = fd.contact_vector(one, 2.5)[1]
    s = np.linspace(-6 * b, 6 * b, 20001)                                     # rho is larger only outside
    flux = fd.shell_flux(s, 2 * b, b / 4, -1)
    field_energy = np.sum(flux ** 2 / np.hypot(s, b) ** 3) * (s[1] - s[0]) / 2
    assert fd.shell_energy(one, 2.5, 0.1) == pytest.approx(
        (math.sin(0.1) / norm) ** 2 * one["loop"] / 2.5 * field_energy, rel=1e-3)
    ones = {"t": np.zeros(1) + np.array([0.0, 1.0]), "omega": np.array([2.5]), "phi": np.array([[3.0], [-4.0]]),
            "load": np.array([[1.0], [1.0]])}
    assert fd.packet_amplitude(ones, 2.5) == pytest.approx(4 * math.sqrt(2 / 2.5))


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
    runs = [json.loads(path.read_text()) for path in sorted(RUNS.glob("*_flux_detector_probe/probe.json"))]
    assert len(runs) == 3 and "after_registration" not in runs[0]
    for run in runs:
        passed = {t["name"].split("_")[0]: t["pass"] for t in run["tests"]}
        assert passed == {"G1": False, "G2": True, "G3": True, **{f"P{i}": True for i in range(1, 8)}}
        assert run["verdict_class"] == "UNRESOLVED_GATE_FAILURE"
        assert run["best_triples"] == 8
        for n, row in runs[0]["repeated_a_0.12"].items():
            assert run["repeated_a_0.12"][n]["relative_error"] == pytest.approx(row["relative_error"], rel=1e-8)
    extra = runs[2]["after_registration"]
    assert extra["G1_against_bisected_reference"] < 1e-10
    cells = extra["grid_a_0.12_N8"]["by_cells_per_b"]
    assert max(cells["64"]["against_cutoff_8"]) < 1e-3
    free = extra["without_balancing_source_a_0.12"]
    assert [round(free[name]["detector_action_gain"], 2) for name in free] == [0.17, 0.20, 0.29, 0.41]


def test_archived_weak_contact_is_reproduced():
    archived = json.loads((RUNS / "20261223T072025Z_flux_detector_probe" / "probe.json").read_text())
    b = handle_geometry(0.12)[0]
    one = fd.contact(0.12, fd.spherical_modes(0.12, -1, 4 / b), 2 * b)
    S, v = fd.flux_contacts(one, 2.5, angle=1e-3)
    assert nl.score(S, v, 1e-3)[0] / math.sin(1e-3) ** 2 == pytest.approx(
        archived["weak"]["odd"]["0.12"]["relative_error"], rel=1e-5)
