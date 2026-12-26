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


@pytest.mark.parametrize("volume, circle", [(0, -1), (0, 0), (4, -1), (4, 0), (2, -1), (4, -5)])
def test_other_matter_follows_from_the_energy(volume, circle):
    """The rates against the energy of volume, circle and necks, with its second derivatives from finite differences"""
    one = space.two_numbers(0.7, 0.6)
    neck, out = space.flat_neck(0.7, one["second"]), space.with_matter(one, volume, circle)
    mass, pull = 9 * neck["A"] + 3 * neck["C"], 3 * neck["A"] + 9 * neck["C"]
    curvature = 2 * out["Lambda"] + mass + out["energy"]     # the total energy is zero

    def energy(a, L):
        return (-curvature * a ** 2 * L + 2 * out["Lambda"] * a ** 4 * L + mass + pull * (L - 1)
                + one["neck"] * (L - 1) ** 2 / 2 + out["energy"] * a ** volume * L ** circle)

    h = 1e-3
    push = [energy(1 + h, 1) - energy(1 - h, 1), energy(1, 1 + h) - energy(1, 1 - h)]
    assert push == pytest.approx([0, 0], abs=1e-6) and energy(1, 1) == pytest.approx(0, abs=1e-12)
    mixed = (energy(1 + h, 1 + h) - energy(1 + h, 1 - h) - energy(1 - h, 1 + h) + energy(1 - h, 1 - h)) / 4
    second = np.array([[energy(1 + h, 1) + energy(1 - h, 1), mixed], [mixed, energy(1, 1 + h) + energy(1, 1 - h)]])
    rates = np.linalg.eigvals(np.linalg.solve([[24, 8], [8, 0]], second / h ** 2))
    assert sorted(out["rates"], key=np.real) == pytest.approx(sorted(rates, key=np.real), rel=1e-4)
    if volume == 0 and circle == -1:
        assert out["rates"] == pytest.approx(space.slow_motion(one["Lambda"], one["firmness"])[0])


def test_what_can_hold_the_circle():
    """For small necks and Q = 0.7 only matter whose energy grows with the volume can stop both slow changes. It has to
    leave a part of the second flux."""
    def calm(part, *powers):
        out = space.with_matter(space.two_numbers(0.7, part), *powers)
        assert out["energy"] > 0 and out["Lambda"] > 0
        return bool(np.all(out["rates"].real < 0) and np.all(out["rates"].imag == 0))

    assert [calm(part, 4, -1) for part in (0.60, 0.47, 0.40)] == [False, True, False]
    assert [calm(part, 4, 0) for part in (0.70, 0.63, 0.55)] == [False, True, False]
    assert not any(calm(part, 0, circle) for part in (0.8, 0.6, 0.47, 0.2) for circle in (-1, 0))


def test_the_condition_for_matter_that_holds_the_circle():
    """Nothing grows slowly exactly if 0 <= m <= X^2 / (16 Lambda - S), as the report says"""
    seen = set()
    for flux, parts in ((0.6, (0.75, 0.70, 0.5)), (0.7, (0.63, 0.47, 0.3)), (0.85, (0.505, 0.24, 0.15))):
        for one in (space.two_numbers(flux, part) for part in parts):
            for s, d in ((0, -1), (0, 0), (1, 0), (2, -1), (4, 0), (4, -1), (4, -5)):
                out = space.with_matter(one, s, d)
                e, m = out["energy"], out["firmness"]
                X, room = s * (1 - d) * e, 16 * out["Lambda"] - s * (2 - s) * e
                assert e > 0 and room > 0
                calm = bool(np.all(out["rates"].real < 0) and np.all(np.abs(out["rates"].imag) < 1e-12))
                assert calm == (0 <= m <= X ** 2 / room), (flux, s, d)
                seen.add((calm, s, d))
    assert {(True, 4, 0), (True, 4, -1), (False, 4, -1)} <= seen and not any(calm and s == 0 for calm, s, _ in seen)


@pytest.mark.parametrize("way", [1, -1])
def test_necks_with_the_same_fluxes(way):
    """Their radius and their pull change with the circle as ``two_numbers`` says"""
    one, necks = space.two_numbers(0.65), space.same_fluxes(0.65, way, count=4, step=0.004)
    b, L = necks["radius"], necks["circle"]
    assert len(b) == 4 and np.all(way * np.diff(L) > 0) and b[0] == L[0] == 1
    through = [space.flat_neck(Q, second)["through"] for Q, second in zip(necks["flux"], necks["second"])]
    assert b * through == pytest.approx(through[0], rel=1e-8) and necks["flux"] * b ** 4 == pytest.approx(0.65)
    assert np.polyfit(L - 1, b, 2)[1] == pytest.approx(one["radius_per_circle"], rel=1e-3)
    assert np.polyfit(L - 1, necks["pull"], 2)[1] == pytest.approx(one["firmness"], rel=1e-3)
    assert np.polyfit(L - 1, L * necks["mass"], 2)[1] == pytest.approx(necks["pull"][0], rel=1e-3)


@pytest.mark.parametrize("change", [0.01, -0.01])
def test_large_motion_starts_with_the_growing_change(change):
    out = space.large_motion(0.7, change)
    early = np.interp(0.5, out["folds"], out["circle"]) - 1, np.interp(0.5, out["folds"], out["volume"]) - 1
    one = space.two_numbers(0.7)
    rates, circles = space.slow_motion(one["Lambda"], one["firmness"])
    assert out["rate"] ** 2 == pytest.approx(rates[0].real, rel=1e-4)
    assert early == pytest.approx([change * math.exp(0.5), change * math.exp(0.5) / circles[0].real], rel=0.02)
    assert out["constraint"] < 1e-8 and out["first_law"] < 1e-4
    if change > 0:                                           # it runs away, and the neck stays
        assert out["circle"][-1] == pytest.approx(20) and out["volume"][-1] > 2 and out["smallest"] is None
    else:                                                    # there is no smaller circle for these fluxes
        assert out["circle"][-1] == pytest.approx(out["smallest"]) and 0.7 < out["smallest"] < 0.85
