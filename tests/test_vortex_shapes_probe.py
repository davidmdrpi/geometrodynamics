"""The registered test of the shapes with a vortex on each neck: what its judge accepts, and the texts' numbers."""

import copy
import functools
import json
import math
import re
from pathlib import Path

import numpy as np
import pytest

from experiments.closure_ledger import second_flux_vortex_probe as static
from experiments.closure_ledger import vortex_shapes_limits_probe as limits
from experiments.closure_ledger import vortex_shapes_probe as probe
from geometrodynamics.bulk import closed_shapes
from geometrodynamics.bulk import two_flux_space as two

DOCS = Path(__file__).resolve().parents[1] / "docs"
PROTOCOL, REPORT = (DOCS / "vortex_shapes_prereg.md").read_text(), (DOCS / "vortex_shapes.md").read_text()
README, CHANGES = (DOCS.parent / "README.md").read_text(), (DOCS.parent / "CHANGELOG.md").read_text()
HOLDS = "NO_SMALL_CHANGE_THAT_BAMS_RULE_ALLOWS_GROWS_ON_THESE_SPACES"
RUNS = sorted((probe.HERE / "runs").glob("*_vortex_shapes_probe/probe.json"))
NAN = math.nan


@functools.lru_cache(None)
def archive(name="vortex_shapes"):
    """The registered run, which is the first one, or the latest exploratory one"""
    runs = sorted((probe.HERE / "runs").glob(f"*_{name}_probe/probe.json"))
    return json.loads(runs[0 if name == "vortex_shapes" else -1].read_text())


def done(name="vortex_shapes"):
    return {tuple(place.split(" | ")): copy.deepcopy(x) for place, x in archive(name)["done"].items()}


def values():
    return {t["name"].split("_")[0]: t["value"] for t in archive()["tests"]}


def failed(record):
    result = probe.judge(record)
    return result["verdict_class"], [t["name"].split("_")[0] for t in result["tests"] if not t["pass"]]


def both(name, k, m, mirror):
    return [("shapes", name, str(k), str(m), str(mirror), way) for way in probe.WAYS]


# ---- the judge -------------------------------------------------------------------------------------------------------

def test_the_archived_run_is_the_registered_one_and_passes(about):
    run = archive()
    again = json.loads(json.dumps(probe.judge(done())))
    assert again == about({name: run[name] for name in again})
    assert run["timestamp_utc"].startswith("2026-12-28T21:11")
    assert run["verdict_class"] == HOLDS and not run["failed_predictions"] and all(t["pass"] for t in run["tests"])
    assert [t["name"][:2] for t in run["tests"]] == ["G1", "G2", "G3", "G4", "G5", "P1", "P2", "P3", "P4", "P5", "P6"]


def test_only_the_last_digits_may_differ_from_the_archive(about):
    def verdict(change=lambda tests: None):
        run = {name: copy.deepcopy(archive()[name]) for name in ("tests", "failed_predictions", "verdict_class")}
        change({t["name"][:2]: t for t in run["tests"]})
        return run
    kept = about(verdict())
    assert verdict(lambda t: t["G5"]["value"].update(A=t["G5"]["value"]["A"] * (1 + 1e-14))) == kept
    for change in (lambda t: t["G5"]["value"].update(A=t["G5"]["value"]["A"] * (1 + 1e-6)),
                   lambda t: t["G3"]["value"].append(0), lambda t: t["P5"].update({"pass": False}),
                   lambda t: t["P1"]["value"].pop("A"), lambda t: t["P3"].update(name="P3")):
        assert verdict(change) != kept


def test_the_code_still_gives_the_archived_numbers():
    then, now = done()["rest", "C"], probe.rest("C")
    for name in ("Lambda", "wound", "strength", "circle", "end", "lapse", "share", "mass_times_circle"):
        assert now[name] == pytest.approx(then[name], rel=1e-7), name
    for name in ("slow", "expected"):
        for x, y in zip(now[name].values(), then[name].values(), strict=True):
            assert np.array(x) == pytest.approx(np.array(y), rel=1e-5, abs=2e-5), name
    assert now["wave"] == pytest.approx(then["wave"], abs=1e-6)
    for place in (("A", 0, 0, -1, "second"), ("B", 1, 0, 1, "first"), ("E", 0, 1, 1, "first"), ("H", 0, 0, 1, "second"),
                  ("D", 3, 2, -1, "first")):
        old, new = done()[("shapes", *map(str, place))], probe.shapes(*place)
        assert [new["false"], new["unmatched"]] == [old["false"], old["unmatched"]]
        assert [x[0] for x in new["grow"]] == [x[0] for x in old["grow"]] and bool(new["grow"]) == (place[1] < 3)
        assert sorted(x[1] for x in new["grow"]) == pytest.approx(sorted(x[1] for x in old["grow"]), rel=1e-5)


def largest_rate(way):
    """Of all changes in the case in which rounding nearly decided the fourth gate, also far below the limit"""
    out = closed_shapes.growing(probe.space("B"), 0, 1, -1, least=1e-6, reach=probe.REACH, **probe.WAYS[way])
    return max([0.0, *(q.real for _, q in out["shapes"])])


def test_rounding_does_not_decide_the_fourth_gate():
    """Three oscillations nearly coincide there, so that small errors look like growth. The limit is 0.001"""
    assert largest_rate("first") < 1e-4 and largest_rate("second") < 6e-4


def test_the_finer_start_at_the_neck_has_a_smaller_error():
    """With one more term of the series the error falls with the fourth power of the first distance"""
    class Finer(static.Space):
        FINER_START = True

    b, flux, mass, share = 0.1, 0.70, 3.0, 0.52
    near = Finer(b, flux, 0.8, mass)
    exact = Finer(b, flux, share, mass, near, tip=1e-3, tol=1e-9).end
    plain, one, two_ = (abs(kind(b, flux, share, mass, near, tip=tip, tol=1e-9).end - exact) for kind, tip in
                        ((static.Space, 0.02), (Finer, 0.04), (Finer, 0.02)))
    assert two_ < plain / 100 and 10 < one / two_ < 24


def test_the_repeated_runs():
    """The registered code with other libraries, where rounding fails one gate, and the more precise code"""
    registered, repeated, precise = (json.loads(x.read_text()) for x in RUNS)
    assert [x["verdict_class"] for x in (registered, repeated, precise)] == [HOLDS, "UNRESOLVED_GATE_FAILURE", HOLDS]
    assert [t["name"][:2] for t in repeated["tests"] if not t["pass"]] == ["G4"] and not repeated["failed_predictions"]
    close = "shapes | B | 0 | 1 | -1 | second"
    seems = [q[1] for q in repeated["done"][close]["grow"]]
    assert len(seems) == 2 and all(0.001 < q < 0.00104 for q in seems)
    assert registered["done"][close]["grow"] == precise["done"][close]["grow"] == []
    for run in (repeated, precise):
        assert set(run["done"]) == set(registered["done"])
        for place, x in run["done"].items():
            then = registered["done"][place]
            if place.startswith("rest"):
                for name in ("Lambda", "wound", "strength", "circle", "end", "lapse", "share", "mass_times_circle"):
                    assert x[name] == pytest.approx(then[name], rel=1e-7), (place, name)
            else:
                assert [x["false"], x["unmatched"]] == [then["false"], then["unmatched"]], place
                if place != close:
                    rates = [sorted(q[1] for q in y["grow"]) for y in (x, then)]
                    assert rates[0] == pytest.approx(rates[1], rel=1e-5), place


@pytest.mark.parametrize("lacks", [
    ("rest", "A"), ("shapes", "B", "8", "4", "-1", "second"), ("shapes", "E", "2", "2", "1", "first"),
    ("shapes", "product", "2", "2", "1", "second")])
def test_a_partial_run_gets_no_verdict(lacks):
    record = done()
    del record[lacks]
    result = probe.judge(record)
    assert result["verdict_class"] == "PARTIAL_RUN_WITHOUT_A_VERDICT" and not result["tests"]
    assert result["not_as_registered"] == [" ".join(lacks)]


def slow(name, mirror, entry, value):
    """What the archive says about the slow changes of a space, with another number for one of them"""
    out = done()["rest", name]["slow"]
    out[str(mirror)][entry] = [value, 0.0]
    return out


FAILURES = [
    ("G1", [("rest", "A")], "equation", 1.1e-8), ("G1", [("rest", "H")], "relation", -1.1e-8),
    ("G1", [("rest", "E")], "relation", NAN),
    ("G2", both("product", 1, 2, 1), "grow", []), ("G2", both("product", 0, 0, 1), "grow", [[0, 1.0, 0]]),
    ("G3", both("C", 8, 4, 1)[1:], "unmatched", 1), ("G3", both("G", 1, 0, -1)[:1], "unmatched", 1),
    ("G4", both("E", 1, 1, 1)[1:], "grow", []),
    ("G5", [("rest", "B")], "missed", 5.1e-4), ("G5", [("rest", "F")], "missed", math.inf),
    ("P1", [("rest", "A")], "Lambda", 2.29), ("P1", [("rest", "G")], "wound", NAN),
    ("P3", both("D", 2, 0, 1), "grow", [[2, 0.0011, 0]]), ("P3", both("A", 1, 1, 1), "grow", [[1, 0.0011, 0.3]]),
    ("P4", both("B", 1, 0, 1), "grow", [[1, 0.13, 0]]), ("P4", both("C", 1, 0, 1), "grow", []),
    ("P5", [("rest", "E")], "wave", [0.2256, 0]), ("P5", [("rest", "F")], "wave", [NAN, 0]),
    ("P5", both("F", 0, 1, 1), "grow", [[0, 0.1, 0]]), ("P5", both("E", 2, 2, 1), "grow", [[2, 0.1, 0]]),
    ("P6", both("G", 1, 0, -1), "grow", [[1, 0.1, 0]])]


@pytest.mark.parametrize("name, places, entry, value", FAILURES)
def test_every_gate_and_most_predictions_can_fail_alone(name, places, entry, value):
    record = done()
    for place in places:
        record[place][entry] = value
    assert failed(record) == ("UNRESOLVED_GATE_FAILURE" if name[0] == "G" else "REGISTERED_PREDICTION_FAILED", [name])


@pytest.mark.parametrize("name, mirror, entry, value, wrong", [
    ("A", 1, 1, -0.27, ["P2"]), ("B", 1, 0, 0.05, ["G5", "P2"]), ("C", -1, 0, -0.44, ["P4"]),
    ("D", -1, 0, 0.33, ["G5", "P4"])])
def test_the_slow_changes_have_to_be_the_expected_ones(name, mirror, entry, value, wrong):
    """If the separate derivation shows growth that the scan does not have, a gate fails as well"""
    record = done()
    record["rest", name]["slow"] = slow(name, mirror, entry, value)
    verdict = "UNRESOLVED_GATE_FAILURE" if "G5" in wrong else "REGISTERED_PREDICTION_FAILED"
    assert failed(record) == (verdict, wrong)


def test_round_changes_outside_the_window_have_to_grow():
    record = done()
    for place in both("G", 0, 0, 1):
        record[place]["grow"] = []
    assert failed(record) == ("UNRESOLVED_GATE_FAILURE", ["G5", "P6"])
    record["rest", "G"]["slow"] = slow("G", 1, 0, -0.01)
    assert failed(record) == ("REGISTERED_PREDICTION_FAILED", ["P6"])


def test_a_forbidden_change_that_nobody_predicted_fails_the_fourth_prediction_only():
    record = done()
    for place in both("B", 2, 0, -1):
        record[place]["grow"] = [[2, 0.02, 0]]
    assert failed(record) == ("REGISTERED_PREDICTION_FAILED", ["P4"])


def test_a_space_that_does_not_exist_fails_all_predictions_that_need_it():
    record = done()
    record["rest", "B"] = {"found": False, "expected": record["rest", "B"]["expected"]}
    assert failed(record) == ("REGISTERED_PREDICTION_FAILED", ["P1", "P2", "P3", "P4", "P5", "P6"])


# ---- the exploratory probe -------------------------------------------------------------------------------------------

def test_the_wider_scan_finds_nothing_that_the_rule_allows():
    run, record = archive("vortex_shapes_limits"), done("vortex_shapes_limits")
    says = limits.summary(record)
    assert set(record) == set(limits.jobs()) and {name: run[name] for name in says} == says
    assert (says["cases"], says["unmatched"]) == (296, 0) and all(says["checks"].values()) and len(says["checks"]) == 3
    falls = {f"faster oscillations {name} 1 0 1" for name in probe.MAIN}
    assert set(says["grown"]) == falls | {f"faster oscillations {name} 0 0 -1" for name in "AD"}
    for place, entry, value, check in ((("more", "finer bumps", "B", "9", "1", "-1"), "grow", [[9, 0.002, 0.1]], 0),
                                       (("more", "shorter waves", "C", "3", "8", "1"), "unmatched", 1, 1),
                                       (("light", "0.7", "1.65"), "wave", [-0.01, 0], 2)):
        changed = done("vortex_shapes_limits")
        changed[place][entry] = value                        # each of the three flags can turn
        assert [i for i, x in enumerate(limits.summary(changed)["checks"].values()) if not x] == [check]


def test_a_light_field_and_the_square_root_of_five():
    """The formula for a long tube, with the circle of the full space, says which of them have a growing wave"""
    record = {place[1:]: x for place, x in done("vortex_shapes_limits").items() if place[0] == "light"}
    assert len(record) == 16
    for x in record.values():
        assert (x["wave"][0] > 0) == (x["mass_times_circle"] < math.sqrt(5)) and abs(x["wave"][1]) < 1e-9
        assert x["wave"][0] == pytest.approx(two.wave_around(x["mass_times_circle"] ** -2), abs=0.003)
        assert x["wave"][0] == pytest.approx(x["expected"]["wave"], abs=0.0062)
    then, now = record["0.78", "1.4"], limits.light(0.78, 1.40)
    assert [now[x] for x in ("share", "circle")] == pytest.approx([then[x] for x in ("share", "circle")], rel=1e-6)
    assert now["wave"][0] == pytest.approx(then["wave"][0], abs=1e-6)


def test_the_rough_estimate_for_the_opening_neck():
    """Only that both grids agree, and the rate itself. The run takes ten seconds or more."""
    a, b = (done("vortex_shapes_limits")["later", str(nodes)] for nodes in (80, 96))
    for name in a:
        assert np.array(a[name]) == pytest.approx(np.array(b[name]), rel=2e-3), name
    x = 0.21                                                 # at rest it is the rate of the wave
    vev, g = 0.3, 0.3 * math.sqrt(1 - 2 * x)
    rate = limits.soft(np.array([0.7]), g, x ** -0.5 / 0.7, vev)[0]
    assert (rate * 0.7) ** 2 == pytest.approx(two.wave_around(x), rel=1e-9)
    assert limits.soft(np.array([0.7]), vev, 9.0, vev)[0] == 0


# ---- protocol, report, README and changelog --------------------------------------------------------------------------

def numbers(text):
    return [float(x) for x in re.findall(r"-?\d+\.?\d*", text.replace("−", "-"))]


def section(title, text=REPORT):
    return text.split(f"\n## {title}\n")[1].split("\n## ")[0]


def rows(text, columns):
    """The rows of all tables with this many columns, as lists of cells without the first one, by the first one"""
    out = {}
    for line in text.splitlines():
        cells = [x.strip() for x in line.split("|")[1:-1]]
        if len(cells) == columns:
            out.setdefault(cells[0], []).append(cells[1:])
    return out


def words(text):
    return " ".join(text.split())


def test_the_table_of_the_protocol():
    """It was made with one neck in flat space only, and the archive has the same numbers"""
    table = rows(PROTOCOL, 13)
    for name, (b, flux, mass, share) in probe.SPACES.items():
        (cells,), expected = table[name], done()["rest", name]["expected"]
        cells = [numbers(x.replace("+", "")) for x in cells]
        assert sum(cells[:4], []) == [b, flux, mass, share]
        slow_ones = expected["rates"][0] if name == "H" else [x[0] for x in expected["rates"]]
        wanted = [expected["Lambda"], expected["wound"], *map(abs, slow_ones), expected["fall"], expected["shift"],
                  expected["mass_times_circle"], expected["wave"]]
        shown = sum(cells[5:7], []) + [abs(x) for x in cells[7]] + sum(cells[8:], [])
        for x, y in zip(shown, wanted, strict=True):
            assert x == pytest.approx(y, abs=5.1e-3 if y == expected["mass_times_circle"] else 5.1e-4), (name, y)
    for name in "BE":                                        # and the code still gives them
        b, flux, mass, share = probe.SPACES[name]
        assert numbers(table[name][0][4]) == pytest.approx(two.vortex_window(flux, mass), abs=5.1e-4)
        between, slow_ones = two.between_necks(flux, share), two.with_vortex(two.two_numbers(flux, share), mass)
        expected = done()["rest", name]["expected"]
        assert [between["fall"], between["shift"]] == pytest.approx([expected["fall"], expected["shift"]], rel=1e-7)
        assert slow_ones["Lambda"] == pytest.approx(expected["Lambda"], rel=1e-9)


def signed(text):
    return [float(x) for x in re.findall(r"[-+]?\d+\.?\d*", text.replace("−", "-"))]


def test_the_two_tables_of_the_report():
    """Every number against the archive, with the limits of the protocol"""
    text, value = section("The test"), values()
    left, right = rows(text, 6), rows(text, 6)
    places = {**{name: (left, 0, i) for i, name in enumerate("ABCD")},
              **{name: (right, 1, i) for i, name in enumerate("EFGH")}}
    for name, (table, half, column) in places.items():
        def shown(start, which=None):
            """The cell of this space. Both tables have some rows in common"""
            found = [x for title, cells in table.items() if title.startswith(start) for x in cells]
            return signed(found[half if len(found) == 2 and which is None else which or 0][1 + column])

        x, (b, flux, mass, share) = done()["rest", name], probe.SPACES[name]
        assert shown("b, q²/b⁴ and M b") == [b, flux, mass] and shown("Share of the second flux") == [share]
        assert shown("M W") == pytest.approx([x["mass_times_circle"]], abs=5.1e-3)
        assert shown("**P1.**") == pytest.approx([100 * value["P1"][name][0]], abs=0.051)
        assert shown("— (3 − κf²)/b²") == pytest.approx([100 * value["P1"][name][1]], abs=0.051)
        if name in "ABCD":
            assert shown("Λ/b²") == pytest.approx([x["Lambda"]], abs=5.1e-4)
            wish = sorted(math.sqrt(-z[0]) * b for z in x["expected"]["rates"])
            have = sorted(math.sqrt(-z[0]) * b for z in x["slow"]["1"])
            assert shown("**P2.**") == pytest.approx(have, abs=5.1e-5)
            assert shown("— against one flat neck") == pytest.approx(
                [100 * (p / q - 1) for p, q in zip(have, wish)], abs=0.051)
            assert shown("**P3.**") == [0, 0] and not value["P3"][name]
            (fall,), (shift,) = value["P4"]["fall"][name], value["P4"]["shift"][name]
            assert shown("**P4.**") == pytest.approx([done()["shapes", name, "1", "0", "1", "first"]["grow"][0][1]],
                                                     abs=5.1e-5)
            assert shown("— its λ = q²") == pytest.approx([100 * (fall[0] - 1)], abs=0.051)
            assert shown("— shift of the second") == pytest.approx([x["slow"]["-1"][0][0]], abs=5.1e-4)
            assert shown("— its difference from one flat") == pytest.approx([shift], abs=5.1e-4)
        elif name in "EF":
            wave, formula = value["P5"]["wave"][name]
            assert shown("**P5.**") == pytest.approx([wave], abs=5.1e-4)
            assert shown("— its difference from a long") == pytest.approx([wave - formula], abs=5.1e-4)
        else:
            grow = done()["shapes", name, "0", "0", "1", "first"]["grow"][0]
            assert shown("**P6.**") == pytest.approx([grow[1], abs(grow[2])][:1 if name == "G" else 2], abs=5.1e-5)
            miss = 100 * value["P6"]["misses"][name][0]
            assert shown("— λ against one flat neck") == pytest.approx([miss], abs=0.051)
    for start, name in (("**P1.**", "P1"), ("— (3 − κf²)/b²", "P1"), ("— against one flat neck", "P2"),
                        ("— its λ = q²", "P4_fall"), ("— λ against one flat neck", "P6")):
        for cells in left[next(x for x in left if x.startswith(start))]:
            assert signed(cells[0]) == [pytest.approx(100 * probe.LIMITS[name])], start
    for start, name in (("— its difference from one flat", "P4_shift"), ("— its difference from a long", "P5")):
        assert signed(left[next(x for x in left if x.startswith(start))][0][0]) == [probe.LIMITS[name]]


def test_the_sentences_about_the_registered_run():
    head, test, value = words(REPORT.split("\n## ")[0]), words(section("The test")), values()
    rates = [done()["shapes", name, "1", "0", "1", "first"]["grow"][0][1] for name in probe.MAIN]
    assert "in the times {:.1f}, {:.1f}, {:.1f} and {:.1f}.".format(*(1 / q for q in rates)) in head
    assert max(abs(x[0][0] - 1) for x in value["P4"]["fall"].values()) < 0.042 and "within 4.2%" in head
    assert "On two of the four spaces" in head and sorted(
        name for name, x in value["P4"]["places"].items() if "0 0 -1" in x) == ["A", "D"]
    assert {len(x) for x in value["P4"]["places"].values()} == {1, 2}                # Nothing else grows on A to D
    assert f"with M W = {done()['rest', 'D']['mass_times_circle']:.2f}" in head and f"√5 = {math.sqrt(5):.2f}" in head
    equation, relation = (max(abs(x[i]) for x in value["G1"].values()) for i in (0, 1))
    assert equation < 3e-11 and relation < 8e-10 and "within 3·10⁻¹¹/b²" in test and "within 8·10⁻¹⁰" in test
    assert value["G2"] < 1e-10 and "with rates within 10⁻¹⁰" in test
    assert value["G3"] == [0, 3090] and "All 3090 false changes" in test and value["G4"] == []
    assert max(value["G5"].values()) < 7e-5 and "within 7·10⁻⁵. The limit was 5·10⁻⁴" in test
    assert probe.LIMITS["G5"] == 5e-4 and probe.LIMITS["G1"] == 1e-8 and probe.LIMITS["G2"] == 1e-6
    slower = {}
    for name in "CE":
        x = done()["rest", name]
        have, wish = (min(-z[0] for z in rates) for rates in (x["slow"]["1"], x["expected"]["rates"]))
        slower[name] = 100 * (1 - math.sqrt(have / wish))
    assert f"On C the slower frequency is {slower['C']:.1f}% below" in test
    assert f"On E it is even {slower['E']:.0f}% below" in test
    grown = {name: {tuple(map(int, x.split())) for x in value["P5"]["by_rule"][name]} for name in "EF"}
    assert {m for _, m, _ in grown["E"]} == {1} and {k for k, _, _ in grown["E"]} == {0, 1, 2} and not grown["F"]
    assert "for all three degrees k" in test and f"`{HOLDS}`" in REPORT


def test_the_exploratory_sentences():
    title = "Exploratory: more shapes and lighter fields"
    text, record = words(section(title)), done("vortex_shapes_limits")
    light = {place[1:]: x for place, x in record.items() if place[0] == "light"}
    table = [[signed(x) for x in line.split("|")[1:-1]] for line in section(title).splitlines()
             if re.match(r"\| 0\.\d\d \|", line)]
    assert len(table) == len(light) == 16
    for row, ((q, m), x) in zip(table, light.items(), strict=True):
        flux, mass, share, times, wave, formula = sum(row, [])
        assert [flux, mass] == [float(q), float(m)] and share == pytest.approx(x["share"], abs=5.1e-5)
        assert [times, wave, formula] == pytest.approx([x["mass_times_circle"], x["wave"][0], x["expected"]["wave"]],
                                                       abs=5.1e-4)
    near = sorted(x["mass_times_circle"] for x in light.values())
    below, above = max(x for x in near if x < math.sqrt(5)), min(x for x in near if x > math.sqrt(5))
    assert f"have M W = {below:.2f} and {above:.2f}" in text and "is at most 0.006" in text
    assert max(abs(x["wave"][0] - x["expected"]["wave"]) for x in light.values()) < 0.0062
    assert f"These are {archive('vortex_shapes_limits')['cases']} more cases" in text

    old = json.loads(sorted((probe.HERE / "runs").glob("*_second_flux_probe/probe.json"))[0].read_text())["done"]
    miss = {"fall": [], "shift": []}
    for name, (b, flux) in {"A": (0.060, 0.62), "B": (0.085, 0.74), "C": (0.130, 0.67)}.items():
        theory = two.between_necks(flux)
        for change, place in (("fall", "1 | 0 | 1"), ("shift", "0 | 0 | -1")):
            grow, = old[f"shapes | {name} | {place} | first"]["grow"]
            miss[change].append(abs((grow[1] / b) ** 2 / theory[change] - 1))
    assert 0.010 < max(miss["fall"]) < 0.011 and 0.09 < max(miss["shift"]) < 0.10
    assert "the fall within 1.1% and that of the shift within 10%" in text


def test_the_sentences_about_the_later_tests():
    title = "Do the later tests stay round?"
    text, x = words(section(title)), done("vortex_shapes_limits")["later", "96"]
    places, times = ([signed(y) for y in line.split("|")[2:-1]] for line in section(title).splitlines()
                     if line.startswith("| ") )
    assert [y[0] for y in places[:4]] == list(limits.PLACES)
    assert places[4] == pytest.approx([done()["rest", "D"]["end"] / 0.10], abs=0.051)
    assert sum(times, []) == pytest.approx([*x["at_places"], x["at_the_equator"]], abs=0.051)
    least = f"{x['least_mass_times_circle']:.2f}"
    assert f"falls from 4.21 to {least}" in text and f"M W falls to {least}" in words(REPORT.split("\n## ")[0])
    assert f"only {x['below']:.2f}b of its time" in text and math.exp(x["at_places"][0]) > 200
    assert f"when the neck has opened to {x['start']:.2f}b" in text


def test_the_section_about_rounding():
    text, runs = words(section("One gate hung on rounding")), [json.loads(x.read_text()) for x in RUNS]
    seems = max(q[1] for q in runs[1]["done"]["shapes | B | 0 | 1 | -1 | second"]["grow"])
    assert f"the rate in that case was {seems:.5f}. So G4 failed, and the verdict was `{runs[1]['verdict_class']}`" in text
    for path, says in zip(RUNS, ("All gates and predictions pass", "**G4 fails**, the rest passes",
                                 "All gates and predictions pass"), strict=True):
        row, = (x for x in section("One gate hung on rounding").splitlines()
                if x.startswith(f"| `{path.parent.name.split('_')[0]}`"))
        assert row.endswith(f"| {says} |")


def test_readme_changelog_and_the_other_reports_say_the_same():
    row, = (x for x in README.splitlines() if x.startswith("| The closed space keeps its shape if each neck carries"))
    readme, changes = (words(x.split("](docs/vortex_shapes.md)")[1].split("\n\n")[0]) for x in (README, CHANGES))
    rates = [done()["shapes", name, "1", "0", "1", "first"]["grow"][0][1] for name in probe.MAIN]
    fall = [x[0][0] for x in values()["P4"]["fall"].values()]
    assert "`{:.4f}, {:.4f}, {:.4f}, {:.4f}`".format(*rates) in row
    assert max(abs(x - 1) for x in fall) < 0.042 and "squared rate of the fall within 4.2%" in row
    assert max(abs(math.sqrt(x) - 1) for x in fall) < 0.021 and probe.REACH == 12
    assert "gives this rate within 2.1%" in readme and "predicts the rate within 2.1%" in changes
    assert all("√5" in x for x in (row, readme, changes)) and "two registered and 16 exploratory spaces" in row
    assert "`k = 0` to `8` on the sphere and `m = 0` to `4`" in row and "Growth faster than `0.001`" in row
    assert (probe.DEGREES["A"], probe.TURNS["D"], probe.SLOWEST["B"]) == (range(9), range(5), 0.001)
    for name in ("second_flux", "vortex_opening"):
        assert "](vortex_shapes.md" in (DOCS / f"{name}.md").read_text()
    for run in ("vortex_shapes", "vortex_shapes_limits"):
        name = sorted((probe.HERE / "runs").glob(f"*_{run}_probe"))[0 if run == "vortex_shapes" else -1].name
        assert f"`{name}`" in REPORT
