"""The closed space at rest with two fluxes, and one of its necks in flat space."""

import math

import numpy as np
import pytest

from geometrodynamics.bulk import two_flux_space as space


@pytest.mark.parametrize("b, flux", [(0.03, 0.55), (0.105, 0.55), (0.105, 0.2), (0.22, 0.8)])
def test_the_space_is_at_rest(b, flux):
    p = space.static_space(b, flux)
    out = space.checks(p)
    assert abs(out["equation"]) < 1e-8 and abs(out["relation"]) < 1e-8
    f = space.fields(p, np.array([p["end"]]))
    assert [f[x][0] for x in ("N", "R", "dN", "dW", "dR")] == pytest.approx([1, 1, 0, 0, 0], abs=1e-9)
    assert f["chi"][0] == pytest.approx(math.pi / 2, abs=1e-9)


def test_every_equation_in_the_middle_of_the_space():
    """Ricci's tensor of the metric against the fields, with slopes from finite differences"""
    p, h = space.static_space(0.105, 0.55), 1e-3
    for l in (0.05, 0.2, 0.9):
        f = {x: [space.fields(p, np.array([l + n * h]))[x][0] for n in (-1, 0, 1)] for x in ("N", "W", "R", "chi")}
        here = space.fields(p, np.array([l]))
        first = {x: (v[2] - v[0]) / (2 * h) for x, v in f.items()}
        second = {x: (v[2] - 2 * v[1] + v[0]) / h ** 2 for x, v in f.items()}
        N, W, R, chi = (f[x][1] for x in ("N", "W", "R", "chi"))
        n, w, r = first["N"] / N, first["W"] / W, first["R"] / R
        three, two, F = here["H"][0] ** 2 / 4, here["B"][0] ** 2 / 4, p["wound"]
        rest = p["Lambda"] / 2
        ricci = [-second["N"] / N - n * (w + 3 * r), -second["N"] / N - second["W"] / W - 3 * second["R"] / R,
                 -second["W"] / W - w * (n + 3 * r), -second["R"] / R + 2 / R ** 2 - r * (n + w + 2 * r)]
        matter = [rest - three - two, rest - three + 3 * two + F * first["chi"] ** 2, rest - three + 3 * two,
                  rest + three - two + F * math.sin(chi) ** 2 / R ** 2]
        assert ricci == pytest.approx(matter, abs=2e-3 * max(map(abs, matter)))
        wave = second["chi"] + first["chi"] * (n + w + 3 * r) - 3 * math.sin(chi) * math.cos(chi) / R ** 2
        assert abs(wave) < 1e-3 * abs(3 * math.sin(chi) * math.cos(chi) / R ** 2)


@pytest.mark.parametrize("flux", [0.45, 0.6, 0.8])
def test_without_a_second_flux_one_neck_is_known_exactly(flux):
    """N^2 = 1 - Q / R^2 and W^2 = L^2 (1 - 1 / R^2) give A = Q / 2, C = 1 / 2, and the two numbers by hand"""
    neck = space.flat_neck(flux, 0.0)
    assert [neck["A"], neck["C"], neck["circle"], neck["lapse"]] == pytest.approx(
        [flux / 2, 0.5, 1 / math.sqrt(1 - flux), math.sqrt(1 - flux)], rel=1e-5)
    out = space.two_numbers(flux, 0.0)
    assert [out[x] for x in ("Lambda", "neck", "light", "firmness")] == pytest.approx(
        [1.5 * (1 + flux), -3 * (3 - flux) * (1 - flux) / (3 * flux - 1), 3 * (1 - flux),
         -12 * (1 - flux) ** 2 / (3 * flux - 1)], rel=1e-4)


@pytest.mark.parametrize("flux, part", [(0.3, 1.0), (0.6, 1.0), (0.6, 0.5), (0.85, 1.0)])
def test_mass_and_pull_obey_the_first_law(flux, part):
    """At fixed fluxes the mass of a neck changes with the length of the circle by its pull. Nothing enforces this."""
    assert space.two_numbers(flux, part)["mass_check"] == pytest.approx(1, abs=2e-5)


def test_slow_motion_follows_from_the_energy():
    """The rates against the equations of motion of the energy in the module, with necks as firm as given"""
    Lambda, m = 2.2, 0.9
    rates, circles = space.slow_motion(Lambda, m)
    for rate, circle in zip(rates, circles):                 # -24 x'' - 8 y'' = -16 Lambda x and -8 x'' = -m y
        assert 24 * rate + 8 * rate * circle == pytest.approx(16 * Lambda) and 8 * rate == pytest.approx(m * circle)
    firm, _ = space.slow_motion(Lambda, 1e6)
    assert firm[0] == pytest.approx(2 * Lambda / 3, rel=1e-4)                       # only the volume is left


def test_small_necks_need_lambda_of_one_neck():
    one = space.two_numbers(0.65)
    p = space.static_space(0.04, 0.65)
    assert p["Lambda"] / p["b"] ** 2 == pytest.approx(one["Lambda"], rel=2e-3)
    assert (3 - p["wound"]) / p["Lambda"] == pytest.approx(1, abs=5e-3)
    assert p["circle"] / p["b"] == pytest.approx(one["circle"], rel=0.01)
