"""Controls for the nonlinear evolution of the round two-flux sector."""

from __future__ import annotations

from copy import deepcopy
from pathlib import Path
import json

import numpy as np
import pytest

from experiments.closure_ledger import two_flux_evolution_probe as probe
from geometrodynamics.bulk import two_flux_evolution as ev


@pytest.fixture(scope="module")
def grid():
    return ev.Radial(ev.tf.static_space(0.1, ev.RESONANCE), 44)


def test_static_and_zero_data(grid):
    z = np.zeros((5, grid.n))
    assert np.max(abs(grid.rhs(z, z))) == 0
    assert grid.energy(z, z) == 0
    assert np.max(grid.residual(z, z)) == 0
    y, v = ev.Step(grid, 2).advance(z, z)
    assert np.max(abs(y)) == np.max(abs(v)) == 0


def test_modes_match_independent_gauge(grid):
    np.testing.assert_allclose(grid.freq, [0.0112596872, 0.0225194906], rtol=0.0002)
    np.testing.assert_allclose(grid.project@grid.modes.reshape(2, -1).T, np.eye(2), atol=1e-10)
    zero = np.zeros_like(grid.modes[0])
    mass = [grid.energy(zero, m) for m in grid.modes]
    np.testing.assert_allclose(mass, [-0.00228794944, 0.00222832372], rtol=0.002)


def test_constraint_solve_and_reversed_phase(grid):
    y, v = grid.initial(1e-6)
    yy, vv = grid.initial(1e-6, -1)
    np.testing.assert_array_equal(yy, y)
    np.testing.assert_array_equal(vv, -v)
    assert max(grid.residual(y, v)) < 1e-14
    assert max(abs(grid.axis(y)), abs(grid.axis(v))) < 1e-18
    assert max(abs(grid.rhs(y, v)-grid.rhs(y, -v)).ravel()) == 0
    kinetic, potential = grid.energies(y, v)
    assert kinetic > 0 > potential
    assert abs(1+potential/kinetic) < 1e-8
    assert grid.energy(y, v*0) < 0
    assert grid.energy(y, 1.1*v) > 0


def test_unintegrated_hamiltonian_matches_energy_off_shell(grid):
    # Deliberately violate the equations on smooth regular data. This also probes the axis term.
    y = 0.014*grid.modes[0]
    y[0] -= grid.axis(y)
    v = 0.03*grid.modes[1]
    v[0] -= grid.axis(v)
    y[3:] *= -0.3
    v[1] += 0.012*(1+grid.nodes)
    local = grid.rhs(y, v, True)[0]
    direct = -2*grid.integral@(np.exp(y[1]+3*y[2]-y[0])*local)
    assert abs(direct) > 1e-7
    assert grid.energy(y, v) == pytest.approx(direct, rel=1e-5)


def test_short_free_evolution(grid):
    r = ev.evolve(grid, 1e-6, 1, 2, end=100, samples=10)
    assert max(r["maxima"][k] for k in ("hamiltonian", "momentum", "axis", "flux_change")) < 1e-10
    assert r["initial_check"]["energy"] < 0.01
    assert r["maxima"]["energy"] < 0.01
    assert r["trace"][0][0] == 0 and r["trace"][-1][0] == 100


@pytest.fixture(scope="module")
def archive():
    path = Path(probe.__file__).parent / "runs/20261226_two_flux_evolution_probe/probe.json"
    return json.loads(path.read_text())


def test_scan_and_gates(archive):
    rows = deepcopy([r for r in archive["runs"] if not r.get("extension")])
    static = archive["static"]
    assert probe.judge(rows, static)["verdict_class"] == "PHASE_DEPENDENT_GROWTH_IN_RADIAL_EQUATIONS"
    with pytest.raises(ValueError):
        probe.judge(rows[1:], static)
    rows[0]["initial_check"]["energy"] = 0.02
    assert probe.judge(rows, static)["verdict_class"] == "UNRESOLVED"
    rows[0]["initial_check"]["energy"] = 0
    for r in rows:
        if r["Q"] == ev.DETUNED:
            r["gain"][0] = 1.5
    assert probe.judge(rows, static)["verdict_class"] == "PREDICTION_FAILED"


def test_extended_crossings(archive):
    extension = [r for r in archive["runs"] if r.get("extension") and r["max_dt"] == 1]
    first, second = [r["doubling_times"][0] for r in extension]
    assert second/first == pytest.approx(2, rel=0.02)


def test_archived_fields_satisfy_local_constraints(grid):
    folder = Path(probe.__file__).parent / "runs/20261226_two_flux_evolution_probe"
    model = ev.Radial(grid.p, 52)
    for name in ("full", "half"):
        data = np.loadtxt(folder/f"initial_{name}.csv", delimiter=",", skiprows=1).T
        np.testing.assert_allclose(data[0], model.ell, rtol=1e-10)
        y, v = data[1:6], data[6:]
        kinetic, potential = model.energies(y, v)
        assert abs(1+potential/kinetic) < 0.01
        assert max(model.residual(y, v)) < 1e-10
