"""Solver checks for the antipodal-redshift test. Development cases only: none is a registered emission time."""
import numpy as np
import pytest
from scipy.integrate import quad
from scipy.special import eval_gegenbauer

from experiments.closure_ledger import antipodal_redshift as ar


@pytest.mark.parametrize("d", [3, 4])
def test_zonal_norms_match_quadrature(d):
    p = (d - 1) / 2
    for n in (0, 3, 11):
        q = quad(lambda x: eval_gegenbauer(n, p, np.cos(x)) ** 2 * np.sin(x) ** (d - 1), 0, np.pi, limit=400)[0]
        assert ar.zonal_norm(n, d) == pytest.approx(q * ar.sphere_area(d - 1), rel=1e-10)


@pytest.mark.parametrize("d", [3, 4])
def test_packet_is_localized_and_grid_energy_matches_spectrum(d):
    packet = ar.Packet(d, 12, 3.0, 64)
    c = packet.coefficients()
    field = ar.reconstruct(packet, c, np.zeros_like(c))
    assert field["total"] == pytest.approx(1.0, rel=1e-6)
    pole, anti = ar.cap_fractions(packet, field)
    assert pole > 0.99 and anti < 1e-6


def test_conformal_identity_at_a_development_time():
    for d in (3, 4):
        r = ar.case(d, "conformal", 1.0, 12, 3.0, 64)
        assert r["absorb"]["E_hat"] == pytest.approx(r["emit"]["E_hat"], rel=1e-10)
        assert r["absorb"]["E_phys"] / r["emit"]["E_phys"] == pytest.approx(r["redshift"], rel=1e-10)


def test_four_dimensional_conformal_field_refocuses_as_its_antipodal_image():
    r = ar.case(3, "conformal", 1.0, 12, 3.0, 64)
    assert r["absorb"]["cap_antipode"] == pytest.approx(r["emit"]["cap_pole"], abs=1e-9)


def test_minimal_coupling_conserves_the_adiabatic_action_at_a_development_time():
    for d in (3, 4):
        r = ar.case(d, "minimal", 1.0, 12, 3.0, 64)
        assert r["absorb"]["J"] / r["emit"]["J"] == pytest.approx(1.0, abs=1e-3)
        wkb = ar.wkb_energy_ratio(ar.Packet(d, 12, 3.0, 64), 1.0, 1.0 + np.pi, "minimal")
        assert r["absorb"]["E_ad"] / r["emit"]["E_ad"] == pytest.approx(wkb, rel=1e-3)
