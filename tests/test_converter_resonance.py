"""Independent checks on the pole, susceptibility and geometric slope bound."""

import json

import numpy as np
import pytest

from experiments.closure_ledger.antipodal_network import certify_converter as proof
from experiments.closure_ledger.antipodal_network import converter_resonance as cr
from experiments.closure_ledger.antipodal_network import curvature_barrier as ellis


@pytest.fixture(scope="module")
def archive():
    return json.loads((cr.OUT / "response.json").read_text())


def test_incoming_clock_and_reference():
    e = cr.encounter()
    assert e["speed"] == pytest.approx(0.802, abs=1e-13)
    assert e["rate"] == pytest.approx(
        e["scale"] * np.sqrt(1 - e["speed"] ** 2), abs=1e-13
    )
    assert cr.CARRIER / e["rate"] == pytest.approx(
        1024 / (cr.handle.cycle.H(e["eta"], 1.568157584679071, 1) + 1.568157584679071)
    )


def test_static_limit_and_flux_derivative():
    A, B = cr.response(0.0)
    assert 1 / A == pytest.approx(cr.rim_force.green(), abs=1e-11)
    assert np.array_equal(B, np.zeros(2))
    z = cr.rim_force.calibration()[0] * cr.CARRIER / cr.encounter()["rate"]
    A, B = cr.response(z)
    eps = 1e-6
    a1, a2 = [cr.response(z * np.sqrt(1 + sign * eps))[0] for sign in (1, -1)]
    assert -(a1 - a2) / (2 * eps) == pytest.approx(B, rel=5e-8)
    assert np.all(1 / A < cr.rim_force.green())


def test_free_modes_and_residues(archive):
    for i in (0, 1, 9, 35):
        row = archive["lines"][i]
        fixed = bool(i % 2)
        nu, weight = cr.mode(row["nu"], fixed)
        assert nu == pytest.approx(row["nu"], abs=1e-10)
        A, B = cr.response(nu)
        assert abs(A[i % 2]) < 1e-7
        assert weight == pytest.approx(nu**2 / B[i % 2], rel=1e-9)
        if i < 2:
            w, u = cr.handle.shoot(1.0, fixed)
            assert nu == pytest.approx(w, abs=1e-10)
            assert weight == pytest.approx(u * u, abs=1e-10)
    assert archive["proper"]["comparison"]["radial"] == 17
    assert archive["proper"]["comparison"]["waist"] == "D"


@pytest.mark.parametrize("clock", ["proper", "conformal"])
def test_mass_lumped_refinement(archive, clock):
    data = archive[clock]
    target = cr.response(data["z"])
    errors = [
        np.abs(
            np.array([cr.discrete(data["z"], bc, n) for bc in (False, True)]).T - target
        )
        for n in (1024, 2048, 4096)
    ]
    assert np.all(errors[2] < 0.27 * errors[1])
    assert np.all(errors[1] < 0.27 * errors[0])
    assert data["checks"][-1]["max_eigenvalue_error"] < 0.00015


def test_directed_certificate(archive):
    cert = proof.certificate()
    assert cert == json.loads((cr.OUT / "certificate.json").read_text())
    assert proof.S == cert["denominator"]
    length = cr.rim_force.calibration()[0]
    # The directed proof encloses the frozen input. A fresh eigensolve
    # can move by more than the box width across LAPACK implementations.
    assert cert["length"][0] / proof.S < archive["length"] < cert["length"][1] / proof.S
    assert length == pytest.approx(archive["length"], rel=1e-9, abs=0)
    for key in ("proper", "conformal"):
        test = cert[key]
        z = archive[key]["z"]
        assert test["z"][0] / proof.S < z < test["z"][1] / proof.S
        a, b = cr.response(z)
        for i, sector in enumerate(test["sectors"]):
            for name, value in (("A", a[i]), ("B", b[i])):
                lo, hi = sector[name]
                assert lo / proof.S < value < hi / proof.S
        assert (
            archive[key]["max_equivalent_ratio"]
            <= test["equivalent_ratio_upper"] / proof.S
            < 1.038662
        )
        assert test["matched_band_error_lower"] / proof.S > 0.2524
        assert test["free_band_error_lower"] / proof.S > 0.1981
        assert test["extra_inertia_lower"] / proof.S > 0.99475


def test_passive_mixed_elastic_contact(archive):
    row = archive["proper"]
    static = np.diag(1 / cr.rim_force.green())
    dynamic = np.diag(row["A"])
    # A genuine tether, with a non-diagonal coupling of the two rim sectors.
    stiffness = np.array([[120.0, 8.0], [8.0, 140.0]])
    drive = np.array([0.7, -0.3])
    r = np.linalg.solve(stiffness + dynamic, stiffness @ drive)
    force = drive @ stiffness @ (drive - r)
    kinetic = r @ np.diag(row["B"]) @ r
    relaxed = (drive - r) @ stiffness @ (drive - r) + r @ static @ r
    assert force == pytest.approx(relaxed - r @ np.diag(row["delta"]) @ r)
    assert force < 0 and kinetic / (-force) >= row["min_slope"]


def test_open_barrier_outgoing_convention():
    # Reconstruct the real-axis scattering from the two parity solutions.
    k = 0.58
    u, v = cr.outgoing(k, 0.0, 80.0)
    r, t = ellis.jost(k, 80.0)
    assert r + t == pytest.approx(-v.conjugate() / v, abs=2e-9)
    assert r - t == pytest.approx(-u.conjugate() / u, abs=2e-9)
    assert (u.conjugate() * v).imag == pytest.approx(k, abs=2e-10)
    with pytest.raises(ValueError):
        cr.outgoing(0.68 - 0.62j, 0.4, 30)


def test_open_barrier_pole(archive):
    k = cr.ellis_pole(1.0, 80.0)
    assert k.real > 0 > k.imag
    for row in archive["ellis"]["outgoing"]:
        assert abs(complex(*row["k"]) - k) < 1e-9
    coarse, fine = [cr.box_pole(1.0, 48.0, n) for n in (4096, 8192)]
    assert abs(fine - k) < 0.26 * abs(coarse - k)
    assert abs((4 * fine - coarse) / 3 - k) < 1e-8
