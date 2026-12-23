"""Clouds of charge that circle the handle and work the flux detector by themselves.

Simulations here use mouth angles of 0.2 and more. The registered ones are 0.08, 0.10 and 0.12.
"""

import json
import math
from pathlib import Path

import numpy as np
import pytest

from experiments.closure_ledger import charge_clock_probe as probe
from geometrodynamics.waves import charge_clock as cc
from geometrodynamics.waves import flux_detector as fd

RUNS = Path(probe.__file__).parent / "runs"


@pytest.fixture(scope="module")
def wide():
    return cc.plan(0.25)


def test_complete_modes_extend_the_usual_ones():
    usual = fd.spherical_modes(0.3, 1, 12.0)
    every = fd.spherical_modes(0.3, 1, 12.0, complete=True)
    known = len(usual["omega"])
    assert len(every["omega"]) > 5 * known
    assert every["omega"][:known] == pytest.approx(usual["omega"], rel=1e-10)
    gram = (every["phi"].T * (every["w"] * every["rho"] ** 3)) @ every["phi"]
    assert gram[:60, :60] == pytest.approx(np.eye(60), abs=1e-8)


def test_the_charge_at_rest_is_even_in_the_volume(wide):
    s, step = np.array([0.1, 0.4, 1.2]), 1e-5
    density = (cc.neutral_flux(0.25, s + step, 1.0) - cc.neutral_flux(0.25, s - step, 1.0)) / (2 * step)
    mouth = wide["L"] - math.pi / 2 + 0.25
    rho = np.where(s < mouth, np.hypot(s, wide["b"]), np.sin(0.25 + s - mouth))
    volume = 2 * np.sum(wide["w"] * wide["rho"] ** 3)
    assert density == pytest.approx(-2 * rho ** 3 / volume, rel=1e-6)
    assert cc.neutral_flux(0.25, [0.0, wide["L"]], 1.0) == pytest.approx([0, -1], abs=1e-12)


@pytest.mark.parametrize("trips", [0.1, 0.5, 0.93, 2.31])
def test_shells_carry_the_closed_form_flux_and_it_is_odd(wide, trips):
    system = cc.ClosedSystem(wide)
    system.X += system.way * 2 * wide["L"] * trips                       # from the equator
    flux = system.cloud_flux()[0] + system.still
    half = len(flux) // 2
    known = cc.passing_flux(wide, wide["s"], 2 * wide["L"] * (trips % 1) - wide["L"])
    assert flux[half:] == pytest.approx(known, abs=2e-3 * wide["q"])
    assert flux[:half][::-1] == pytest.approx(-flux[half:], abs=1e-12)


def test_forces_are_the_gradient_of_the_energy(wide):
    """Shells out of order, across the seam and in the neck, with a field and a loop flux."""
    rng = np.random.default_rng(1)
    system = cc.ClosedSystem(wide, 1e-4, 0.3, shells=40)
    system.X += rng.normal(0, 0.05, 80) + system.way * 0.7 * wide["L"]
    for wave in system.waves:
        wave[2][:30] = rng.normal(0, 0.02, 30)
    system.Pi = 0.004

    def energy():
        flux, emf, _ = system.interaction()
        return np.sum(flux * emf) / 2
    before = system.P.copy(), [wave[3].copy() for wave in system.waves], system.theta
    system.kick(1.0)

    def slope(array, i, step=1e-6):
        keep, out = array[i], []
        for sign in (1, -1):
            array[i] = keep + sign * step
            out.append(energy())
        array[i] = keep
        return (out[0] - out[1]) / (2 * step)
    scale = np.max(np.abs(system.P - before[0]))
    for i in range(0, 80, 7):
        assert system.P[i] - before[0][i] == pytest.approx(-slope(system.X, i), abs=1e-5 * scale)
    for wave, old in zip(system.waves, before[1]):
        for j in (0, 3, 20):
            assert wave[3][j] - old[j] == pytest.approx(-slope(wave[2], j), rel=1e-5, abs=1e-9)
    keep, step = system.Pi, 1e-6
    system.Pi = keep + step
    up = energy()
    system.Pi = keep - step
    rate = (up - energy()) / (2 * step)
    assert system.theta - before[2] == pytest.approx(rate - wide["loop"] * keep, rel=1e-5)


def test_the_round_trip_is_a_wave_period_up_to_the_cube_of_the_mouth_angle():
    for a in (0.05, 0.1):
        assert cc.plan(a, gamma=None)["period"] - math.pi == pytest.approx(-4 / 3 * a ** 3, rel=0.02)


def test_light_like_clouds_keep_time_whatever_the_fields_do(wide):
    light = cc.plan(0.25, gamma=None)
    system = cc.ClosedSystem(light, 3 * light["b"] ** 3)
    start, momentum = system.X.copy(), system.P.copy()
    for _ in range(3):
        system.round_trip()
    assert system.X - start == pytest.approx(system.way * 6 * light["L"], abs=1e-11)
    assert np.max(np.abs(system.P / momentum - 1)) > 0.03                # but they do take up energy


def test_static_even_field_gives_the_frequency_shift():
    """Energy of a constant flux Pi: ``C Pi^2 / 2 - Pi^4 / (12 b^6)``, from all even modes."""
    p = cc.plan(0.08)
    omega, shape = p["even"]
    drive = (2 * p["w"] / p["rho"] ** 3 / 2) @ shape
    assert np.sum((drive / omega) ** 2) / 2 == pytest.approx(1 / (12 * p["b"] ** 6), rel=0.01)
    # <Pi^4> = 3/8 of the peak, and the peak is Pi^2 = 2 J w / C with C = 2 / b^2
    b, w, J = p["b"], 2.5, 1e-9
    peak = 2 * J * w / (2 / b ** 2)
    assert cc.frequency_shift(b, w, J) == pytest.approx(-2 * 3 / 8 * peak ** 2 / (12 * b ** 6) / J, rel=1e-12)


def test_flux_in_the_neck_softens_the_detector_as_calculated():
    """Second-order static response of the real handle to the clouds, against 3/4 - pi^2/16."""
    p = cc.plan(0.08)
    density = 2 * p["w"] / p["rho"] ** 3
    flux = cc.passing_flux(p, p["s"], 0.0)
    (odd, f), (even, g) = p["odd"], p["even"]
    response = np.sum((((flux * density) @ f) / odd) ** 2)
    response += np.sum(((flux ** 2 / 2 * density) @ g) * (density @ g) / even ** 2)
    slope = 2 * p["q"] / p["b"] / (math.sqrt(2 * math.pi) * p["width"])
    assert response / p["loop"] == pytest.approx(cc.SOFTENING * slope ** 2, rel=0.01)


def test_own_flux_slows_a_free_detector(wide):
    p = dict(cc.plan(0.2, gamma=None), q=0.0)
    system = cc.ClosedSystem(p)
    J, w = p["b"] ** 3, p["frequency"]
    system.Pi = math.sqrt(2 * J * w / p["loop"])
    weight = 2 * p["w"] / p["rho"] ** 3
    omega, shape = p["even"]
    for _ in range(40):                                                   # start on the slow branch
        field = shape @ system.waves[1][2]
        system.waves[1][2][:] = ((system.Pi ** 2 / 2 * np.exp(-field) * weight) @ shape) / omega ** 2
    zeros, before = [], system.theta
    system.kick(system.h / 2)
    for i in range(1, 8001):
        system.drift(system.h)
        if before * system.theta < 0:
            zeros.append((i - system.theta / (system.theta - before)) * system.h)
        before = system.theta
        system.kick(system.h)
    seen = math.pi * (len(zeros) - 1) / (zeros[-1] - zeros[0]) - w
    assert seen == pytest.approx(cc.frequency_shift(p["b"], w, J), rel=0.05)


def test_capacity_is_the_largest_share_of_a_shifted_exchange(wide):
    assert cc.capacity(0) == pytest.approx(1)
    perfect = dict(wide, defects=0 * wide["defects"], square=0 * wide["square"], angle=wide["angle"] / 10)
    for x in (1.0, 5.0):
        action = x * perfect["angle"] / -cc.frequency_shift(perfect["b"], perfect["frequency"], 1.0) / perfect["period"]
        shares = cc.calculated_shares(perfect, action, round(1.5 * wide["contacts"] * 10))
        assert shares.max() == pytest.approx(cc.capacity(x), abs=1e-3)


def test_transfer_agrees_with_the_grid_and_the_calculation(wide):
    size, contacts = 1.0, round(wide["contacts"])
    light = probe.simulate(0.25, size, 0.3, gamma=None)
    grid = probe.grid_shares(0.25, size, 0.3, cells_per_b=8)
    assert np.max(np.abs(light["share"] - grid["share"])) < 2e-3
    known = cc.calculated_shares(cc.plan(0.25, gamma=None), size * wide["b"] ** 3, contacts)
    assert light["share"][-1] == pytest.approx(known[-1], abs=0.05)
    assert light["share"][-1] > 0.75


def test_clouds_with_mass_pay_for_the_frequency_gap(wide):
    J = wide["b"] ** 3
    empty, runs = cc.evolve(wide), [cc.evolve(wide, J, phase) for phase in probe.PHASES]

    def change(name):
        return (np.mean([r["last"][name] - r["first"][name] for r in runs])
                - empty["last"][name] + empty["first"][name])
    gain = change("detector")
    assert gain / wide["frequency"] / J == pytest.approx(np.mean([r["share"][-1] for r in runs]))
    assert change("total") == pytest.approx(0, abs=1e-4 * gain)
    assert change("odd") < -2 * gain
    assert change("clouds") == pytest.approx(1.24 * gain, rel=0.02)
    assert np.mean([r["lost"][-1] for r in runs]) == pytest.approx(np.mean([r["share"][-1] for r in runs]), abs=5e-3)


def test_controls_fail_for_the_calculated_reasons(wide):
    J = 0.03 * wide["b"] ** 3
    weak = cc.plan(0.25, margin=0.5)
    assert cc.evolve(weak)["stopped"] == pytest.approx(weak["contacts"] / 2, rel=0.15)
    assert cc.evolve(wide, J, delay=math.pi / 2)["share"].max() < 0.01
    # A slower cloud returns later than the waves by a growing phase.
    late = cc.plan(0.25, gamma=5.0, margin=20.0)
    assert late["period"] > math.pi + 0.04
    assert cc.evolve(late, J)["share"].max() < 0.5


def test_a_shift_of_the_clouds_grows_as_calculated():
    """The detector's ringing pushes one cloud ahead and the other back. Contact by contact, no packet."""
    p, late = cc.plan(0.2, gamma=5.0, margin=20.0), 1e-6
    move, amplitude = cc.shift_map(p), []
    state = np.r_[np.full(160, late), np.zeros(162)]
    for _ in range(round(p["contacts"])):
        state = move @ state
        amplitude.append(math.sqrt((p["loop"] * state[-2] ** 2 + p["frequency"] ** 2 / p["loop"] * state[-1] ** 2) / 2))
    held = probe.uneven_start(0.2, 5.0, margin=20.0, late=late)["held"]
    seen = np.sqrt(held * p["frequency"] * p["b"] ** 3)
    # Later the clouds' own field has changed their energies, which the linear map leaves out.
    assert np.array(amplitude[:18]) == pytest.approx(seen[:18], abs=0.05 * seen.max())
    assert amplitude[-1] == pytest.approx(seen[-1], rel=0.1)
    assert np.prod(np.abs(np.linalg.eigvals(move))) == pytest.approx(1)
    assert cc.growth(p) > 5 * cc.growth(cc.plan(0.2)) > 0
    assert cc.growth(cc.plan(0.2, gamma=None)) == pytest.approx(0, abs=1e-6)


def test_unequal_clouds_carry_charge_round_the_loop_without_filling_the_detector():
    held = probe.uneven_start(0.3, None, excess=1e-3)["held"]
    assert 0 < held[len(held) // 2:].max() < 2 * held[:len(held) // 2].max()


def test_only_the_square_of_the_coupling_delays_the_transfer():
    p = cc.plan(0.3, gamma=None)
    known = cc.calculated_shares(p, probe.SMALL * p["b"] ** 3, 9)[-1]
    full, linear = (np.mean([probe.light_like_transfer(0.3, phase, square)["share"][8] for phase in probe.PHASES])
                    for square in (True, False))
    assert linear == pytest.approx(known, abs=0.002)
    assert full < known - 0.015


def test_archived_runs_agree_and_keep_the_failed_predictions():
    runs = [json.loads(path.read_text()) for path in sorted(RUNS.glob("*_charge_clock_probe/probe.json"))]
    assert len(runs) == 3 and "after_registration" not in runs[0]
    for run in runs:
        passed = {t["name"].split("_")[0]: t["pass"] for t in run["tests"]}
        assert len(passed) == 11 and [name for name, ok in passed.items() if not ok] == ["P3", "P4", "P5"]
        assert run["verdict_class"] == "REGISTERED_PREDICTION_FAILED"
    for a, row in runs[0]["by_mouth_angle"].items():
        p = cc.plan(float(a))
        for run in runs[1:]:
            again = run["by_mouth_angle"][a]
            assert again["share_by_contact"] == pytest.approx(row["share_by_contact"], rel=1e-6)
            assert again["budget"] == pytest.approx(row["budget"], rel=1e-6)
        known = cc.calculated_shares(p, probe.SMALL * p["b"] ** 3, round(p["contacts"]))[-1]
        assert row["calculated_share_there"] == pytest.approx(known, abs=1e-6)
        assert row["share_at_calculated_contact"] > 0.977
        assert abs(row["budget"]["total_over_gain"]) < 1e-3


def test_two_checks_that_passed_in_code_fail_as_written():
    """The code of P2 subtracts the run without a packet. The code of P6 delays by half a return, not a quarter."""
    run = json.loads(sorted(RUNS.glob("*_charge_clock_probe/probe.json"))[-1].read_text())
    written = {t["name"]: t for t in run["as_written"]["tests"]}
    assert not any(t["pass"] for t in written.values())
    assert run["as_written"]["failed_predictions"] == ["P2", "P3", "P4", "P5", "P6"]
    total = written["P2_total_energy_closes"]["value"]
    assert [a for a, x in total.items() if abs(x) > 1e-3] == ["0.08"]
    assert abs(run["as_written"]["with_half_the_step_a_0.08"]["total_over_gain"]) < 5e-4
    late = written["P6_a_packet_a_quarter_return_out_of_step"]["value"]
    assert [late[a]["best_share"] for a in ("0.12", "0.1", "0.08")] == pytest.approx([0.0446, 0.0475, 0.0532], abs=1e-4)
    for a, row in run["by_mouth_angle"].items():
        raw, empty, packet = row["raw_budget_over_gain"], row["empty_budget_over_gain"], row["budget"]
        assert raw["total"] - empty["total"] == pytest.approx(packet["total_over_gain"], abs=1e-12)
        assert raw["even"] == pytest.approx(0.1, abs=0.01) and empty["even"] == pytest.approx(0.1, abs=0.01)
        # The delayed packet still overlaps the one that the contacts read, unless it is half a return late.
        p = cc.plan(float(a))
        overlap = [abs(np.sum(p["v"] ** 2 * np.exp(1j * p["odd"][0][:len(p["v"])] * delay))) ** 2
                   for delay in (p["period"] / 4, math.pi / 2)]
        assert overlap[0] == pytest.approx(0.06, abs=0.004) and overlap[1] < 2e-6


def test_lighter_clouds_follow_the_calculation_in_the_archive():
    path = sorted(RUNS.glob("*_charge_clock_probe/probe.json"))[-1]
    extra = json.loads(path.read_text())["after_registration"]
    for row in extra["gamma_1000_packets_a_0.08"].values():
        assert row["best_share"] == pytest.approx(row["calculated"], abs=0.003)
    for row in extra["gamma_1000_half_power"].values():
        assert row["stops_at"] == pytest.approx(row["predicted"], abs=1)
    for a, row in extra["growth_per_contact"].items():
        assert row["calculated_gamma_5"] == pytest.approx(cc.growth(cc.plan(float(a), gamma=5.0, margin=20.0)), rel=1e-6)
        assert 1 < row["simulated_gamma_5"] / row["calculated_gamma_5"] < 1.15
        assert row["calculated_gamma_1000"] < 0.003
    for row in extra["energy_scales"].values():
        assert 4 < row["gravitational_radius_squared_over_b_squared"]["kaluza_klein"] < 6
    loans = [row["loan_over_gain_there"] for row in extra["flux_detector_runs_revisited"]]
    assert loans == pytest.approx([162, 76, 61], abs=1)
