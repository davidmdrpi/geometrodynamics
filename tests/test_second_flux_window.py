"""The narrow range of the first flux where no change grows that BAM's rule allows, and the stricter form of P4.

Both come from the review of pull request 430. Neither is registered. The registered probe is tested in
test_second_flux_probe.py.
"""

import copy
import functools
import json
import math
import re
from pathlib import Path

import numpy as np
import pytest

from experiments.closure_ledger import second_flux_probe as registered
from experiments.closure_ledger import second_flux_window_probe as probe
from geometrodynamics.bulk import two_flux_space

DOCS = Path(__file__).resolve().parents[1] / "docs"
REPORT, README = (DOCS / "second_flux.md").read_text(), (DOCS.parent / "README.md").read_text()
NAN = math.nan
BEFOREHAND = "TWO_FLUXES_HOLD_THE_NECKS_BUT_NOTHING_HOLDS_THE_CIRCLE_IN_THIS_MODEL"


@functools.lru_cache(None)
def archive(name="second_flux_window", which=-1):
    return json.loads(sorted((probe.HERE / "runs").glob(f"*_{name}_probe/probe.json"))[which].read_text())


def done(*names):
    """The numbers of the latest run of the probe"""
    whole = {tuple(place.split(" | ")): x for place, x in archive()["done"].items()}
    return {place[1:]: x for place, x in whole.items() if place[0] == names[0]} if names else whole


def registered_run():
    return {tuple(place.split(" | ")): copy.deepcopy(x) for place, x in archive("second_flux", 0)["done"].items()}


def ends(b):
    x = done("window")[str(b),]["first"]
    return x["begin"], x["end"]


# ---- the stricter form of P4 -----------------------------------------------------------------------------------------

def test_the_stricter_check_passes_on_the_registered_run_and_on_new_numbers():
    then, now = probe.whole_change(registered_run()), archive()["p4_with_the_whole_rate"]
    fresh = {("rest", "B"): probe.again("B")}
    fresh.update({("shapes", "B", "0", "0", "1", way): probe.again("B", way) for way in probe.WAYS})
    others = {place: x for place, x in registered_run().items() if "B" not in place}
    for checks in (then, now, probe.whole_change({**others, **fresh})):
        assert [x["name"][0] for x in checks] == ["A", "B", "C"] and all(x["pass"] for x in checks)
        assert max(y for x in checks for z in x["value"]["rate"].values() for y in z) < 8e-8
        assert max(y for x in checks for y in x["value"]["phase"]) < 4e-9
    assert "The archived numbers agree within 8·10⁻⁸ and 4·10⁻⁹. New ones pass as well." in words(REPORT)


def test_a_change_that_also_oscillates_passes_the_registered_p4_but_not_the_stricter_check():
    """The example of the review: the same growth in both ways, with an oscillation that P4 does not look at"""
    record = registered_run()
    for way in probe.WAYS:
        record["shapes", "A", "0", "0", "1", way]["grow"][0][2] = 0.2
    assert registered.judge(record)["verdict_class"] == BEFOREHAND
    assert [x["pass"] for x in probe.whole_change(record)] == [False, True, True]


@pytest.mark.parametrize("entry, value", [
    ("circle", [5.3, 1e-4]), ("neck", [-0.8, 1e-4]), ("rate2", [0.0043, 1e-7]), ("rate2", [-0.0043, 0]),
    ("rate2", [0.0044, 0]), ("rate2", [NAN, 0]), ("circle", [NAN, 0])])
def test_the_slow_change_has_to_be_real_and_to_have_the_same_rate(entry, value):
    record = registered_run()
    record["rest", "B"]["slow"][0][entry] = value
    assert [x["pass"] for x in probe.whole_change(record)] == [True, False, True]


def test_a_neck_that_keeps_its_radius_has_no_phase():
    record = registered_run()
    record["rest", "B"]["slow"][0]["neck"] = [0.0, 0.0]
    assert all(x["pass"] for x in probe.whole_change(record))


@pytest.mark.parametrize("grow", [[], [[0, 0.06558693, 0], [0, 0.02, 0]], [[0, NAN, 0]], [[0, 0.0657, 0]]])
def test_both_ways_have_to_find_this_change_alone(grow):
    record = registered_run()
    record["shapes", "B", "0", "0", "1", "second"]["grow"] = grow
    assert [x["pass"] for x in probe.whole_change(record)] == [True, False, True]


def test_a_neck_without_a_slow_change_does_not_pass():
    record = registered_run()
    record["rest", "C"] = {"found": False}
    assert [x["pass"] for x in probe.whole_change(record)] == [True, True, False]


# ---- the narrow range ------------------------------------------------------------------------------------------------

@pytest.mark.parametrize("b", [0.1, 0.35])
def test_what_grows_below_inside_and_above_the_range(b):
    begin, end = ends(b)
    width = end - begin
    for way in probe.WAYS:
        below, inside, above = (probe.two_slow(b, flux, way) for flux in
                                (begin - width / 4, (begin + end) / 2, end + width / 4))
        assert abs(below[0].imag) > 0.01 and below[1] == pytest.approx(below[0].conjugate(), rel=1e-4)     # one pair
        assert np.all(inside.real < 0) and np.abs(inside.imag).max() < 1e-4 * np.abs(inside).min()
        assert above[0].real > 0 > above[1].real and np.abs(above.imag).max() < 1e-4 * np.abs(above).min()
    assert probe.fastest(b, (begin + end) / 2) < 1e-5 and probe.fastest(b, end + width / 4) > 0.01


def test_both_ends_are_the_same_in_two_ways_and_the_third_way_agrees():
    values, apart, third = done("window"), [], []
    assert [float(b) for b, in values] == sorted(probe.RADII, key=lambda b: b not in probe.NEXT)
    for (b,), x in values.items():
        first, second = x["first"], x["second"]
        assert (first["begin"] is None) == (second["begin"] is None) == (b == "0.6") == (first["sum_at_end"] > 0)
        apart.append(abs(first["end"] - second["end"]))
        if b != "0.6":
            assert first["begin"] < first["end"]
            apart.append(abs(first["begin"] - second["begin"]))
    for x in [*done("rates").values(), *(y["inside"] for y in values.values() if "inside" in y)]:
        for i in (0, 1):
            assert x["first"][i] == pytest.approx(x["second"][i], abs=1e-7)
            third.append(abs(complex(*x["first"][i]) - complex(*x["third"][i])))
    assert max(apart) < 3.1e-8 and max(third) < 8e-7
    narrow = values["0.05",]["inside"]
    assert abs(narrow["third"][0][0] / narrow["first"][0][0] - 1) == pytest.approx(0.05, abs=0.005)
    text = words(section("A narrow range where nothing grows"))
    assert "agree within 3·10⁻⁸." in text and "the same squared rates within 8·10⁻⁷. This is 5% of the" in text


def test_the_numbers_of_the_review():
    """Squared rates and frequencies as they stand in the review of pull request 430"""
    rates = {tuple(map(float, place)): [complex(*z) for z in x["first"]] for place, x in done("rates").items()}
    assert set(rates) == set(probe.REVIEW)
    pair = np.sqrt(rates[0.1, 0.5454][0])
    assert [pair.real, abs(pair.imag)] == pytest.approx([0.007603, 0.019258], abs=1e-6)
    assert [z.real for z in rates[0.1, 0.5455]] == pytest.approx([-9.692e-5, -5.3778e-4], abs=2e-8)
    assert math.sqrt(rates[0.1, 0.5456][0].real) == pytest.approx(0.010283, abs=1e-6)
    for place in probe.REVIEW[3:]:
        assert max(z.real for z in rates[place]) < 0 and ends(place[0])[0] < place[1] < ends(place[0])[1]


def test_the_upper_end_is_where_both_fluxes_turn_round():
    """This uses spaces at rest and no equation for changes"""
    end = ends(0.2)[1]
    below, above = (probe.along(0.2, end + step, exact=False) for step in (-1e-3, 1e-3))
    assert np.all(below[:2] * above[:2] < 0) and below[2] * above[2] > 0          # the circle does not turn round
    turning = done("turning")
    assert [float(b) for b, in turning] == list(probe.TURNING)
    assert max(abs(flux - ends(b)[1]) for (b,), x in turning.items() for flux in x["flux"]) < 4e-9
    assert "this gives the same end within 4·10⁻⁹." in words(REPORT)


def test_the_next_space_at_rest_has_almost_the_same_fluxes_and_one_change_grows():
    found = {b: x["next"] for (b,), x in done("window").items() if "next" in x}
    assert [float(b) for b in found] == list(probe.NEXT)
    for b, x in found.items():
        assert x["flux"] > ends(b)[1] and abs(x["changed"][0]) < 1e-12 and abs(x["changed"][1]) < 3e-9
        assert x["rate2"][0][0] > 0 > x["rate2"][1][0]
    x = found["0.35"]
    here, there = probe.scale_free(0.35, ends(0.35)[0]), probe.scale_free(x["b"], x["flux"])
    assert there[0] == pytest.approx(here[0], rel=1e-10)                          # the same action
    assert (there / here - 1)[1:] == pytest.approx(x["changed"], abs=1e-9)
    longer = [100 * x["changed"][2] for x in found.values()]
    text = words(REPORT)
    assert "is longer by {:.3f}% for b = 0.1, by {:.2f}% for 0.2 and by {:.2f}% for 0.35.".format(*longer) in text
    assert "is only 0.009% longer" in text and "is only 0.009% longer" in README


def test_no_shape_that_the_rule_allows_grows_inside_the_range():
    shapes, (b, flux) = done("shapes"), probe.INSIDE
    begin, end = ends(b)
    assert begin < flux < end and archive()["unmatched"] == 0 and sum(x["false"] for x in shapes.values()) > 500
    assert set(shapes) == {(str(k), str(m), str(mirror), way) for k in range(9) for m in range(5) for mirror in (1, -1)
                           for way in probe.WAYS}
    grow = {tuple(map(int, place[:3])): x["grow"] for place, x in shapes.items() if x["grow"]}
    assert set(grow) == {(0, 0, -1), (1, 0, 1)}                                  # five changes, four of them with k = 1
    assert not any(registered.allowed(*place, turn) for place in grow for turn in (False, True))
    text = words(section("A narrow range where nothing grows"))
    assert "at the rate {:.3f}, and the four even ones with k = 1 at {:.3f}.".format(
        *(x[0][1] for _, x in sorted(grow.items()))) in text
    for place in ((0, 0, 1), (0, 0, -1), (1, 0, 1), (2, 1, 1)):
        now, then = probe.shapes(*place, "first"), shapes[(*map(str, place), "first")]
        assert [now["false"], now["unmatched"], len(now["grow"])] == [then["false"], 0, len(then["grow"])]
        assert [x[1] for x in now["grow"]] == pytest.approx([x[1] for x in then["grow"]], rel=1e-5)


def test_no_second_range_shows_up():
    scan = {float(flux): x for (b, flux), x in done("scan").items()}
    assert list(scan) == [round(0.2 + 0.01 * i, 2) for i in range(76)] and probe.SCAN[0] == 0.1
    assert [flux for flux, x in scan.items() if x < 0.5] == [0.54, 0.55] and min(scan.values()) > 0.3
    assert "Except at 0.54 and 0.55, on both sides of the range, at least one change grows faster than 0.5 b" in words(
        REPORT)


def test_the_simple_theory_does_not_decide_where_m_is_zero():
    """Below this flux both slow changes grow, above it one. At m = 0 both rates are zero."""
    zero = done("no firmness")
    assert [x for x in zero.values()] == pytest.approx([0.5330422] * 3, abs=8e-7)            # read at three distances
    assert "has m = 0 at q²/b⁴ = 0.5330." in words(REPORT)
    grown = []
    for step in (-1e-3, 1e-3):
        one = two_flux_space.two_numbers(zero["400.0",] + step)
        rates, _ = two_flux_space.slow_motion(one["Lambda"], one["firmness"])
        grown.append((np.sign(one["firmness"]), sum(np.sqrt(rates.astype(complex)).real > 1e-9)))
    assert grown == [(-1, 2), (1, 1)]


# ---- report and README -----------------------------------------------------------------------------------------------

def words(text):
    return " ".join(text.split())


def section(title):
    return REPORT.split(f"\n## {title}\n")[1].split("\n## ")[0]


def test_the_table_of_the_narrow_range():
    rows = [x.split("|")[1:-1] for x in section("A narrow range where nothing grows").splitlines()
            if re.match(r"\| 0\.", x)]
    values, shown = done("window"), []
    for b, begin, end, width, both in rows:
        x = values[str(float(b)),]
        shown.append(float(b))
        if x["first"]["begin"] is None:
            assert begin.strip() == "none"
            continue
        assert [float(begin), float(end)] == pytest.approx([x["first"]["begin"], x["first"]["end"]], abs=5.1e-7)
        assert float(width) == pytest.approx(1e6 * (x["first"]["end"] - x["first"]["begin"]), abs=0.051)
        assert [float(y) for y in both.split(",")] == pytest.approx(
            [math.sqrt(-z[0]) for z in x["inside"]["first"]], abs=5.1e-5)
    assert shown == [0.05, 0.1, 0.2, 0.35, 0.5, 0.6]
    exist = [float(b) for (b,), x in values.items() if x["first"]["begin"] is not None]
    assert len(exist) == 12 and (min(exist), max(exist)) == (0.05, 0.5)
    assert "for twelve radii from 0.05 to 0.5." in words(REPORT)


def test_the_corrected_claims():
    """The range is named wherever the old conclusion stood, and the old one is only quoted where it is taken back"""
    text, readme = words(REPORT), words(README)
    changes = words((DOCS.parent / "CHANGELOG.md").read_text().split("](docs/second_flux.md)")[1].split("\n\n")[0])
    begin, end = ends(0.1)
    said = "from {:.5f} to {:.5f}".format(begin, end)
    assert said in text and said in changes and said.replace("0.", "`0.", 1).replace(" to ", "` to `") + "`" in readme
    for place in (text, readme, changes):
        assert "exploratory" in place and "circle, whatever the two fluxes are. " not in place
        assert "these fields nothing can hold the circle" not in place
    assert text.count("whatever the two fluxes are") == 1 and 'whatever the two fluxes are" was wrong.' in text
    assert f"The verdict** is `{BEFOREHAND}`." in text and "and it says too much." in text
    chi = [registered_run()["rest", name]["chi"] for name in "ABC"]
    assert "On the first neck χ is {:.3f}, {:.3f} and {:.3f} for A, B and C".format(*chi) in text
