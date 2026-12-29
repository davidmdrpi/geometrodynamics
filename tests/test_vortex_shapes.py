"""Small changes of the closed space with a vortex on each neck: the simple theory, the space, and what grows."""

import json
import math
from pathlib import Path

import numpy as np
import pytest

from experiments.closure_ledger import second_flux_vortex_probe as vortex
from experiments.closure_ledger import vortex_shapes_probe as probe
from geometrodynamics.bulk import closed_shapes as cs
from geometrodynamics.bulk import neck_shapes as ns
from geometrodynamics.bulk import two_flux_space as two

RUNS = Path(probe.__file__).resolve().parent / "runs"


@pytest.fixture(scope="module")
def later():
    """The space of docs/vortex_push.md and later tests"""
    assert probe.SPACES["D"] == (0.10, 0.70, 3.0, 0.52)
    return probe.space("D")


# ---- what one neck in flat space tells ------------------------------------------------------------------------------

def test_a_heavy_field_is_one_with_the_same_strength_everywhere():
    """Energy ~ a^4 / L, as in ``with_matter``"""
    one = two.two_numbers(0.7, 0.48)
    heavy, simple = two.with_vortex(one, 1e5), two.with_matter(one, 4, -1)
    assert heavy["rates"] == pytest.approx(simple["rates"], rel=1e-8)
    assert heavy["Lambda"] == pytest.approx(simple["Lambda"], rel=1e-8)


def test_without_a_new_field_the_old_rates_are_back():
    one = two.two_numbers(0.7, 1 - 1e-6)
    out = two.with_vortex(one, 3.0)
    assert out["rates"].real == pytest.approx(two.slow_motion(one["Lambda"], one["firmness"])[0], rel=2e-6)
    assert [out["wound"], out["Lambda"]] == pytest.approx([one["Lambda"]] * 2, rel=1e-6)


@pytest.mark.parametrize("flux, part, mass", [(0.7, 0.52, 3.0), (0.66, 0.746, 1.7), (0.75, 0.3567, 4.0)])
def test_the_slow_changes_follow_from_an_action_for_two_radii(flux, part, mass):
    """The volume has the radius a and the circle in it the radius c, both slow, and b = 1.

    The kinetic term K = 12 a^2 c (da/dt)^2 + 8 a^3 (da/dt)(dc/dt) is that of ``large_motion``. The rest is P, and
    K + P = 0. The field has the lowest energy for each c. The slopes are taken by differences here.
    """
    one = two.two_numbers(flux, part)
    out, L = two.with_vortex(one, mass), one["circle"]
    A, C = one["Lambda"] / 6 - one["light"] / 12, one["Lambda"] / 6 + one["light"] / 12

    def rest(a, c):
        g = out["strength"] * math.sqrt(1 - 2 / (mass * c) ** 2)
        field = g ** 2 / (2 * c ** 2) + mass ** 2 * (g ** 2 - out["strength"] ** 2) ** 2 / (8 * out["strength"] ** 2)
        necks = (9 * A + 3 * C) * L + (3 * A + 9 * C) * (c - L) + one["neck"] / L * (c - L) ** 2 / 2
        return 4 * out["wound"] * a * a * c - 2 * (out["Lambda"] + field) * a ** 4 * c - necks

    h = 1e-3
    grid = np.array([[rest(1 + i * h, L + j * h) for j in (-1, 0, 1)] for i in (-1, 0, 1)])
    size = one["Lambda"] * L
    assert abs(grid[1, 1]) < 1e-9 * size                     # the constraint and both equations at rest
    assert abs(grid[2, 1] - grid[0, 1]) / (2 * h) < 3e-5 * size and abs(grid[1, 2] - grid[1, 0]) / (2 * h) < 3e-5 * size
    aa, cc = (grid[2, 1] - 2 * grid[1, 1] + grid[0, 1]) / h ** 2, (grid[1, 2] - 2 * grid[1, 1] + grid[1, 0]) / h ** 2
    ac = (grid[2, 2] - grid[2, 0] - grid[0, 2] + grid[0, 0]) / (4 * h * h)
    rates = np.roots([64, 16 * ac - 24 * L * cc, ac ** 2 - aa * cc])
    assert rates[np.argsort(-rates.real)] == pytest.approx(out["rates"], rel=2e-4)


@pytest.mark.parametrize("flux, mass", [(0.7, 3.0), (0.66, 1.7), (0.8, 5.0)])
def test_the_window_is_where_both_slow_changes_only_swing(flux, mass):
    low, high = two.vortex_window(flux, mass)
    width = high - low

    def rates(part):
        return two.with_vortex(two.two_numbers(flux, part), mass)["rates"]

    for part in (low + 0.05 * width, (low + high) / 2, high - 0.05 * width):
        assert np.all(rates(part).real < 0) and np.abs(rates(part).imag).max() < 1e-9
    above, below = rates(high + 0.05 * width), rates(low - 0.05 * width)
    assert above[0].real > 0 > above[1].real and np.abs(above.imag).max() < 1e-9
    assert below[0].imag > 1e-3 and below[0] == pytest.approx(np.conj(below[1]))


@pytest.mark.parametrize("flux, part", [(0.7, 0.52), (0.74, 0.4166), (0.62, 1.0)])
def test_the_energy_of_a_neck_changes_with_its_flux_by_the_field(flux, part):
    """dM = 2 P dPhi for M = (6 A + 2 C) L, at fixed L and q. Nothing enforces this, and ``shift`` relies on it."""
    second, h = part * two.at_rest(flux), 1e-4
    here = two.flat_neck(flux, second)

    def logs(flux, second):                                  # ln of circle, flux and energy for b = 1
        neck = two.flat_neck(flux, second)
        return np.log([neck["circle"], neck["through"], (6 * neck["A"] + 2 * neck["C"]) * neck["circle"]])

    by_flux = (logs(flux + h, second) - logs(flux - h, second)) / (2 * h)
    by_second = (logs(flux, second + h) - logs(flux, second - h)) / (2 * h)
    # with ln b the three change by 1, 1 and 3, and ln q by 2
    change = np.linalg.solve([[1, by_flux[0], by_second[0]], [1, by_flux[1], by_second[1]], [2, 1 / (2 * flux), 0]],
                             [0, 1, 0])
    energy = change @ [3, by_flux[2], by_second[2]] * (6 * here["A"] + 2 * here["C"]) * here["circle"]
    assert energy == pytest.approx(2 * math.sqrt(second) * here["lapse"] * here["through"], rel=2e-5)


def test_the_five_forbidden_changes_of_the_last_test_are_explained():
    """Its archive has them for three necks without the new field. The simple theory was found afterwards."""
    done = json.loads(sorted(RUNS.glob("*_second_flux_probe/probe.json"))[0].read_text())["done"]
    for name, (b, flux) in {"A": (0.060, 0.62), "B": (0.085, 0.74), "C": (0.130, 0.67)}.items():
        theory = two.between_necks(flux)
        fall, = done[f"shapes | {name} | 1 | 0 | 1 | first"]["grow"]
        shift, = done[f"shapes | {name} | 0 | 0 | -1 | first"]["grow"]
        assert (fall[1] / b) ** 2 == pytest.approx(theory["fall"], rel=0.011) and fall[2] == pytest.approx(0, abs=1e-6)
        assert (shift[1] / b) ** 2 == pytest.approx(theory["shift"], rel=0.10)
        assert shift[2] == pytest.approx(0, abs=1e-6)


@pytest.mark.parametrize("x", [0.02, 0.1, 0.19, 0.21, 0.3])
def test_a_wave_around_the_circle(x):
    """On a tube of radius 1 it is an eigenvalue of two equations for the strength and the phase of the field"""
    mass2 = 1 / x                                            # M^2 with W = 1, and g^2 = v^2 (1 - 2 x)
    for m in (1, 2, 3):
        steep, flat = mass2 * (1 - 2 * x) - 1, -1.0          # U'' and U' / g at rest
        matrix = np.array([[-(m * m + 1) - steep, -2j * m], [2j * m, -(m * m + 1) - flat]])
        assert two.wave_around(x, m) == pytest.approx(np.linalg.eigvals(matrix).real.max(), rel=1e-12)
    assert (two.wave_around(x) > 0) == (mass2 < 5) and two.wave_around(x, 2) < 0


# ---- the space at rest ----------------------------------------------------------------------------------------------

def test_the_space_with_a_vortex_is_at_rest_in_every_point(later):
    """The second derivatives come from the field equations. Here they are compared with the slopes of the solution."""
    h, l = 1e-4, np.array([0.05, 0.1, 0.3, 0.8, 1.4])
    f, up, down = (later["fields"](x) for x in (l, l + h, l - h))
    for name in ("N", "W", "R", "chi", "g", "U"):
        assert (up[name] - down[name]) / (2 * h) == pytest.approx(
            f["d" + name] * (f["dg"] if name == "U" else 1), rel=1e-4, abs=1e-6), name
    for name in ("N", "W", "R", "chi", "g"):
        assert (up["d" + name] - down["d" + name]) / (2 * h) == pytest.approx(f["dd" + name], rel=2e-4, abs=1e-4), name
    bend = (up["dU"] - down["dU"]) / (up["g"] - down["g"])
    assert f["ddU"][0] == pytest.approx(bend, rel=2e-3) and f["ddU"][1] == pytest.approx(f["dU"] / f["g"], rel=1e-9)
    assert max(map(abs, later["solution"].errors())) < 1e-8


# ---- its small changes ----------------------------------------------------------------------------------------------

@pytest.mark.parametrize("k, m, mirror, count", [(0, 0, 1, 5), (0, 1, -1, 3), (1, 0, 1, 2), (1, 2, 1, 1), (2, 1, 1, 0)])
def test_the_exact_space_with_the_field_on_top_of_its_potential(k, m, mirror, count):
    exact = probe.exact_rates(k, m, mirror)
    out = cs.growing(probe.exact_space(), k, m, mirror, least=0.02)
    assert out["unmatched"] == 0 and len(exact) == len(out["shapes"]) == count
    assert sorted(q.real for _, q in out["shapes"]) == pytest.approx(exact, rel=1e-9)


@pytest.mark.parametrize("mirror", [1, -1])
def test_a_separate_derivation_gives_the_same_slow_changes(later, mirror):
    values = vortex.radial_changes(super(probe.Space, later["solution"]).fields, 0.10, later["end"], mirror, points=70)
    slow = np.sort(values[(np.abs(values) > 1e-6) & (np.abs(values) < 0.02)].real)
    module = cs.true_changes(later, 0, 0, mirror, reach=0.15)
    assert len(slow) == (2 if mirror > 0 else 1)
    for z in slow:
        assert np.abs(module - z).min() < 1e-6


def test_bams_rule_leaves_nothing_that_grows_on_the_space_of_the_later_tests(later):
    """Only for low k and m. The archive has the whole scan."""
    for k, m, mirror, rates in ((0, 0, 1, []), (1, 0, -1, []), (2, 0, 1, []), (0, 1, 1, []), (0, 1, -1, []),
                                (1, 1, 1, []), (1, 1, -1, []), (0, 0, -1, [0.050217]), (1, 0, 1, [0.110595])):
        out = cs.growing(later, k, m, mirror, least=0.002)
        assert out["unmatched"] == 0 and [q.real for _, q in out["shapes"]] == pytest.approx(rates, abs=2e-6)


def test_the_third_version_of_the_rule_excludes_the_same_changes(later):
    """If the map turns the circle round, the phase of the field turns as well. The two changes that grow do not."""
    turn = np.where(np.arange(6) == ns.CIRCLE, -1.0, 1.0)
    metric = np.einsum("pab,a,b,pab->p", ns.TENSORS, turn, turn, ns.TENSORS)
    signs = np.concatenate([metric, -turn, np.ones(4), [1, -1]])
    for k, mirror, rate in ((0, -1, 0.050217), (1, 1, 0.110595)):
        found = 0
        for part in cs.sector(k, k, vortex=True):
            values, _, equator = cs.modes(part, later, 0, mirror, vectors=True)
            for mode in equator[np.abs(np.sqrt(values.astype(complex)) - rate) < 2e-6]:
                change = np.abs(part["basis"] @ mode).reshape(48, k + 1)
                assert change.max() > 1e-4 and change[signs < 0].max() < 1e-6 * change.max()
                found += 1
        assert found == 1


def test_the_field_n_can_turn_against_the_necks_and_nothing_pushes_back(later):
    """As without the vortex: four changes with q = 0 that the rule allows"""
    values = np.concatenate([cs.modes(part, later, 0, -1, points=50) for part in cs.sector(1, 1, vortex=True)])
    assert np.abs(values).min() < 1e-6 < 0.5 < np.sort(np.abs(values))[1]
