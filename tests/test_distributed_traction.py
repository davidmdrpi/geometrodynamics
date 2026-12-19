"""Metric, symmetry, energy and propagation checks for the scalar stress test."""

import json

import numpy as np
import pytest
from scipy.integrate import solve_ivp

from experiments.closure_ledger.antipodal_network import certify_traction as proof
from experiments.closure_ledger.antipodal_network import distributed_traction as model
from experiments.closure_ledger.antipodal_network import source_only as so


@pytest.fixture(scope="module")
def data():
    return json.loads((model.OUT / "response.json").read_text())


def lagrangian(band, charge, shift, wave):
    """Direct angular integral of area plus scalar action on the induced metric."""
    s = 0.43
    g, w = model.surface.weights(s, band)
    r = np.sqrt(w / g)
    dr = (-1 if band else 1) * r * np.tanh(s)
    phi = 2 * np.pi * np.arange(64) / 64
    c, d = np.cos(phi), np.sin(phi)
    o = 0 * c
    a = np.array(
        [
            [o + 1, o + shift * 0.74, o, o],
            [o, dr * c - shift * 0.37, dr * d, o + r * np.sqrt(g)],
            [o, -r * d, r * c, o],
        ]
    ).transpose(2, 0, 1)
    met = a @ np.diag([-1, 1, 1, 1]) @ a.transpose(0, 2, 1)
    grad = np.array([charge + wave * 0.25 * c, wave * 0.82 * c, -wave * 0.63 * d]).T
    kinetic = np.einsum("ij,ijk,ik->i", grad, np.linalg.inv(met), grad)
    return 2 * np.mean(np.sqrt(-np.linalg.det(met)) * (-1 - kinetic / 2))


@pytest.mark.parametrize("band", [False, True])
def test_full_metric_expansion_and_winding(band):
    e = 0.5
    s = 0.43
    g, w = model.surface.weights(s, band)
    r = np.sqrt(w / g)
    dr = (-1 if band else 1) * r * np.tanh(s)
    # Half-turn invariance for a pure winding-one scalar even at finite amplitude.
    assert lagrangian(band, 0, 0.14, 1.2) == pytest.approx(
        lagrangian(band, 0, -0.14, 1.2), abs=1e-14
    )
    h = 1e-4
    dd = (
        lagrangian(band, 1, h, h)
        + lagrangian(band, 1, -h, -h)
        - 2 * lagrangian(band, 1, 0, 0)
    ) / h**2
    elastic = (1 + e) * w * 0.74**2 - (1 - e) * g * 0.37**2
    scalar = r**2 * 0.25**2 - 0.82**2 - 0.63**2
    mixed = 2 * (-0.74 * (dr * 0.82 + r * 0.63) - 0.37 * dr * 0.25)
    assert dd == pytest.approx(elastic + scalar + mixed, abs=2e-7)


@pytest.mark.parametrize("fixed", [False, True])
def test_pressure_from_independent_neck_shape_derivative(data, fixed):
    # Differentiate the on-shell scalar impedance of a family at fixed rim.
    z = data["z"]
    L = model.L
    a = np.sin(1) ** 2

    def impedance(waist):
        b = np.arccosh(a * np.cosh(L) / waist) / L

        def rhs(s, y):
            r = waist * np.cosh(b * s)
            jac = np.hypot(a, waist * b * np.sinh(b * s))
            return jac / r * y[1], jac * (1 / r - z * z * r) * y[0]

        sol = solve_ivp(
            rhs,
            (0, L),
            (int(not fixed), int(fixed)),
            method="DOP853",
            rtol=1e-12,
            atol=1e-14,
        )
        return sol.y[1, -1] / sol.y[0, -1]

    h = 1e-6
    derivative = (impedance(a - h) - impedance(a + h)) / (8 * h)
    assert model.breathing(z, fixed) == pytest.approx(derivative, rel=1e-7)


def test_slope_certificate():
    cert = proof.certificate()
    assert cert == json.loads((proof.OUT / "certificate.json").read_text())
    assert cert["ramp_bound"][1] < 17 * proof.S
    assert min(row["margin"][0] for row in cert["sectors"]) > 2 * proof.S


def test_independent_continuum_and_grid_derivatives(data):
    z = data["z"]
    for row in data["shooting"]:
        e, f, project = row["bias"], row["waist"] == "D", row["projected"]
        continuum = model.continuum(z, e, f, project)
        assert continuum["A"] == pytest.approx(row["A"], rel=1e-9)
        assert continuum["B"] == pytest.approx(row["B"], rel=2e-7)
        errors = []
        for n in (1024, 2048, 4096):
            sol = model.driven(n, z, e, f, project)
            assert sol["energy"] == pytest.approx(sol["A"] + 2 * sol["B"], rel=1e-8)
            assert sol["B"] > -2.5 * sol["A"]
            if e and not f:
                assert 0 < sol["force_shares"]["first"] < 0.0033
            errors.append([abs(sol[k] - continuum[k]) for k in ("A", "B")])
        errors = np.array(errors)
        assert np.all(errors[1:] < 0.30 * errors[:-1])
        assert max(errors[-1]) < 0.46


def test_zero_bias_and_shift_constraint(data):
    z = data["z"]
    a, b = model.scalar.response(z)
    for i in range(2):
        sol = model.continuum(z, 0, bool(i))
        assert sol["A"] == pytest.approx(a[i], rel=1e-9)
        assert sol["B"] == pytest.approx(b[i], rel=1e-7)
    m = model.parts(1024)[0]
    for projected in (False, True):
        _, u = model.driven(1024, z, 0.5, False, projected, True)
        assert (abs(m @ u) < 1e-10) == projected
    with pytest.raises(ValueError):
        model.driven(1024, z, 1, False)


def test_retarded_front_convergence(data):
    arrivals = np.array([model.pulse(n)["above_1e-5"] for n in (256, 512, 1024)])
    err = abs(arrivals - data["fronts_at_half_bias"])
    assert np.all(err[1:] < err[:-1])
    assert max(err[-1]) < 0.015
    assert model.pulse(256, e=0)["above_1e-5"][2:] == [None, None]


def test_local_recoil_sensitivity():
    rows = json.loads((so.OUT / "fold_recoil.json").read_text())
    assert max(r["square_norm"] for r in rows) < 1e-8
    for pole in (4.002631, 4.0026318, so.RATIO):
        left, right = [r for r in rows if r["ratio"] == pole]
        assert 1.049 < left["B_expansion"] < right["B_expansion"] < 1.05
    for row, name in zip((left, right), ("left", "right"), strict=True):
        replay = json.loads((so.OUT / (name + ".json")).read_text())
        assert row["B_expansion"] == pytest.approx(replay["B_soft_ratio"], abs=2e-9)
