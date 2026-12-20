"""Check the physical area, recoil projection, slope and exploratory contact."""

import json

import numpy as np
import pytest
from scipy.integrate import quad

from experiments.closure_ledger.antipodal_network import certify_inertia as proof
from experiments.closure_ledger.antipodal_network import throat_inertia as model


@pytest.fixture(scope="module")
def data():
    return model.run()


@pytest.mark.parametrize("band", [False, True])
def test_unexpanded_world_volume(band):
    # Build the induced metric directly. Differentiate the integrated area
    # twice in a perturbation with nonzero spatial slope and velocity.
    s, velocity, slope = 0.41, 0.37, -0.73
    g, w = model.weights(s, band)
    radius = np.sqrt(w / g)
    height_prime = radius * np.sqrt(g)
    radius_prime = (-1 if band else 1) * radius * np.tanh(s)
    phi = 2 * np.pi * np.arange(64) / 64

    def area(eps):
        zero = np.zeros_like(phi)
        one = np.ones_like(phi)
        tangents = np.array(
            [
                [one, eps * velocity * one, zero, zero],
                [
                    zero,
                    radius_prime * np.cos(phi) + eps * slope,
                    radius_prime * np.sin(phi),
                    height_prime * one,
                ],
                [zero, -radius * np.sin(phi), radius * np.cos(phi), zero],
            ]
        ).transpose(2, 0, 1)
        metric = tangents @ np.diag([-1, 1, 1, 1]) @ tangents.transpose(0, 2, 1)
        return 2 * np.pi * np.sqrt(-np.linalg.det(metric)).mean()

    eps = 0.0003
    assert (area(eps) + area(-eps) - 2 * area(0)) / eps**2 == pytest.approx(
        np.pi * (g * slope**2 - w * velocity**2), rel=2e-7
    )


def test_fixed_rim_area_and_velocity(data):
    d = data["breathing"]
    a = d["waist"]
    h = a * model.L
    rim = a * np.cosh(model.L)

    def radius(r, z):
        return r * np.cosh(z * np.arccosh(rim / r) / h)

    def area(r):
        beta = np.arccosh(rim / r) / h
        return (
            4
            * np.pi
            * quad(
                lambda z: radius(r, z) * np.hypot(1, r * beta * np.sinh(beta * z)), 0, h
            )[0]
        )

    e = a * 1e-4
    assert (area(a + e) + area(a - e) - 2 * area(a)) / e**2 == pytest.approx(
        d["stiffness_per_tension"], rel=1e-6
    )
    mass = (
        4
        * np.pi
        * a
        * quad(lambda z: ((radius(a + e, z) - radius(a - e, z)) / (2 * e)) ** 2, 0, h)[
            0
        ]
    )
    assert mass == pytest.approx(d["mass_per_tension"], rel=1e-7)


def test_projection_and_static_limit(data):
    total, static = model.moments()
    assert model.response(0.001)[0] == pytest.approx(static, rel=0.001)
    x = data["x"]
    left = model.segment(x, True)
    right = model.segment(x, False)
    assert 1 / data["A"][0] - 1 / (left + right)[0] == pytest.approx(1 / (total * x))
    assert data["max_B_difference"] < 2e-5
    for key in ("static", "A", "B"):
        errors = np.array([r[key] for r in data["mesh_errors"]])
        assert np.all(errors[1:] < 0.27 * errors[:-1])


def test_enclosures(data):
    cert = proof.certificate()
    assert cert == json.loads((proof.OUT / "certificate.json").read_text())
    for j, row in enumerate(cert["sectors"]):
        for key in ("A", "B", "delta_over_B"):
            lo, hi = np.array(row[key], dtype=float) / cert["denominator"]
            assert lo < data[key][j] < hi
        assert row["delta_over_B"][1] < cert["scalar_beta_lower"]
    assert cert["joint_extra_inertia_lower"] / cert["denominator"] > 0.99475
    for a, bounds in zip(data["static"], proof.statics()[1:], strict=True):
        assert a == pytest.approx(bounds.lo / proof.S, abs=1e-12)


def test_effective_mass_and_narrow_band_fit(data):
    rows = data["exploratory_distributed"]
    for row in rows:
        assert row["mean_residual"] < 1e-10
        assert row["first_weight"] > 0.99997
        assert row["first_pole_ratio"] == pytest.approx(7.700776, abs=3e-6)
        assert row["slope"] == pytest.approx(data["required_slope"], abs=1e-9)
        assert max(abs(r["difference_over_b"]) for r in row["samples"][1:4]) < 2.12e-5
        assert row["samples"][0]["load_over_b"] > 0.048
        assert row["samples"][4]["difference_over_b"] > 0.62
        m = (
            row["carrier_mass_per_tension_gain_squared"]
            * row["tension_times_fractional_gain_squared"]
        )
        assert m / data["rate"] == pytest.approx(
            data["target_follower_mass"] * data["required_slope"] ** 2,
            rel=1e-8,
            abs=1e-16,
        )
    assert abs(rows[-1]["coupling"] - rows[-2]["coupling"]) < 0.002


def test_distributed_modal_sum(data):
    # Independent dense diagonalization on a coarse grid, including the free shift.
    n = 48
    out = model.distributed(
        n, data["x"], data["required_slope"], data["b"], data["length"], data["rate"]
    )
    m, r, k, diag = model.matrices(n)
    a = np.diag(diag) - np.diag(k, 1) - np.diag(k, -1)
    d, u = np.linalg.eigh(a / np.sqrt(np.outer(m, m)))
    p = u.T @ (np.sqrt(m) * (r - m @ r / m.sum()))
    assert d[0] == pytest.approx(0, abs=1e-9)
    assert abs(p[0]) < 1e-12
    c = out["coupling"]
    for sample in out["samples"]:
        v = d - data["x"] * sample["y"]
        load = out["gain"] * c * (p**2 @ (v / (c + v)))
        assert load / data["b"] == pytest.approx(sample["load_over_b"], abs=1e-9)
