"""The registered test of the two fluxes: what its judge accepts, and the numbers in the protocol and the report."""

import copy
import functools
import json
import math
import re
from pathlib import Path

import numpy as np
import pytest
from scipy.integrate import quad

from experiments.closure_ledger import second_flux_limits_probe as limits
from experiments.closure_ledger import second_flux_probe as probe
from experiments.closure_ledger import second_flux_vortex_probe as vortex

DOCS = Path(__file__).resolve().parents[1] / "docs"
PROTOCOL, REPORT = (DOCS / "second_flux_prereg.md").read_text(), (DOCS / "second_flux.md").read_text()
README = (DOCS.parent / "README.md").read_text()
HOLDS = "TWO_FLUXES_HOLD_THE_NECKS_BUT_NOTHING_HOLDS_THE_CIRCLE_IN_THIS_MODEL"
NAN = math.nan


@functools.lru_cache(None)
def archive(name="second_flux"):
    """The registered run, which is the first one, or the latest exploratory one"""
    runs = sorted((probe.HERE / "runs").glob(f"*_{name}_probe/probe.json"))
    return json.loads(runs[0 if name == "second_flux" else -1].read_text())


def done(name="second_flux"):
    return {tuple(place.split(" | ")): copy.deepcopy(x) for place, x in archive(name)["done"].items()}


def failed(record):
    result = probe.judge(record)
    return result["verdict_class"], [t["name"].split("_")[0] for t in result["tests"] if not t["pass"]]


# ---- the judge -------------------------------------------------------------------------------------------------------

def test_the_archived_run_is_the_registered_one_and_passes(about):
    run = archive()
    again = json.loads(json.dumps(probe.judge(done())))
    assert again == about({name: run[name] for name in again})
    assert run["timestamp_utc"].startswith("2026-12-26T06:09")
    assert run["verdict_class"] == HOLDS and not run["failed_predictions"] and all(t["pass"] for t in run["tests"])
    assert [t["name"][:2] for t in run["tests"]] == ["G1", "G2", "G3", "G4", "P1", "P2", "P3", "P4", "P5", "P6"]


def test_the_code_still_gives_the_archived_numbers():
    then = done()
    now = probe.rest(*probe.NECKS["C"])
    for name in ("second", "Lambda", "wound", "chi", "end", "circle", "lapse"):
        assert now[name] == pytest.approx(then["rest", "C"][name], rel=1e-8), name
    for x, y in zip(now["slow"], then["rest", "C"]["slow"]):
        assert [x[name][0] for name in x] == pytest.approx([y[name][0] for name in x], rel=1e-5)
    for place in (("A", 0, 0, -1, "second"), ("B", 1, 0, 1, "first"), ("C", 0, 0, 1, "first"),
                  ("C", 3, 2, -1, "first")):
        old, new = then[("shapes", *map(str, place))], probe.shapes(*place)
        assert [new["false"], new["unmatched"]] == [old["false"], old["unmatched"]]
        assert [x[0] for x in new["grow"]] == [x[0] for x in old["grow"]] and len(new["grow"]) == (place[1] < 3)
        assert [x[1] for x in new["grow"]] == pytest.approx([x[1] for x in old["grow"]], rel=1e-5)


@pytest.mark.parametrize("lacks", [
    ("rest", "A"), ("shapes", "B", "8", "4", "-1", "second"), ("shapes", "too little", "1", "0", "1", "first"),
    ("shapes", "product", "4", "2", "1", "second")])
def test_a_partial_run_gets_no_verdict(lacks):
    record = done()
    del record[lacks]
    result = probe.judge(record)
    assert result["verdict_class"] == "PARTIAL_RUN_WITHOUT_A_VERDICT" and not result["tests"]
    assert result["not_as_registered"] == [" ".join(lacks)]


def test_a_run_with_more_than_was_registered_gets_no_verdict():
    record = done()
    record["shapes", "A", "9", "0", "1", "first"] = {"grow": [], "false": 0, "unmatched": 0}
    assert probe.judge(record)["not_as_registered"] == ["shapes A 9 0 1 first"]


def both(name, k, m, mirror):
    return [("shapes", name, str(k), str(m), str(mirror), way) for way in probe.WAYS]


def first_slow(name, **change):
    """What the archive says about the slow changes of a neck, with other numbers for the first one"""
    slow = done()["rest", name]["slow"]
    slow[0].update(change)
    return slow


FAILURES = [
    ("G1", [("rest", "A")], "equation", 1.1e-8), ("G1", [("rest", "C")], "relation", -1.1e-8),
    ("G1", [("rest", "B")], "relation", NAN),
    ("G2", both("product", 0, 0, 1), "grow", [[0, 2.4664142, 0]]), ("G2", both("product", 0, 0, 1), "grow", []),
    ("G2", both("product", 3, 1, -1), "grow", [[3, 0.03, 0]]),
    ("G3", both("C", 8, 4, 1)[1:], "unmatched", 1), ("G3", both("too little", 1, 0, -1)[:1], "unmatched", 1),
    ("G4", both("too little", 1, 0, 1)[1:], "grow", [[1, 0.5, 0]]),
    ("G4", both("too little", 1, 0, 1)[1:], "grow", []),
    ("P1", [("rest", "A")], "second", 1.86), ("P1", [("rest", "B")], "Lambda", 0.0186),
    ("P1", [("rest", "C")], "wound", 2.9589), ("P1", [("rest", "C")], "second", NAN),
    ("P2", both("A", 2, 0, 1), "grow", [[2, 0.02, 0]]), ("P2", both("B", 1, 1, -1), "grow", [[1, 0.02, 0.1]]),
    ("P3", both("C", 0, 0, -1), "grow", []), ("P3", both("A", 1, 0, 1), "grow", [[1, 0.05, 0], [1, 0.06, 0]]),
    ("P4", [("rest", "A")], "slow", first_slow("A", neck=[2.6, 0])),
    ("P4", [("rest", "C")], "slow", first_slow("C", neck=[NAN, 0])),
    ("P6", both("too little", 0, 0, 1), "grow", [[0, 2.35, 0]])]


@pytest.mark.parametrize("name, places, entry, value", FAILURES)
def test_every_gate_and_most_predictions_can_fail_alone(name, places, entry, value):
    record = done()
    for place in places:
        record[place][entry] = value
    assert failed(record) == ("UNRESOLVED_GATE_FAILURE" if name[0] == "G" else "REGISTERED_PREDICTION_FAILED", [name])


@pytest.mark.parametrize("name, change, wrong", [
    ("A", dict(circle=[2.99, 0]), ["P4", "P5"]), ("A", dict(circle=[4.0, 0]), ["P5"]),
    ("B", dict(circle=[4.36, 0]), ["P5"]), ("B", dict(rate2=[-0.004, 0]), ["P4", "P5"]),
    ("C", dict(rate2=[0.0095, 0.001]), ["P4"]), ("C", dict(rate2=[0.0090, 0]), ["P4", "P5"]),
    ("C", dict(rate2=[NAN, 0]), ["P4", "P5"])])
def test_the_last_growing_change_has_to_be_the_expected_one(name, change, wrong):
    record = done()
    record["rest", name]["slow"] = first_slow(name, **change)
    assert failed(record) == ("REGISTERED_PREDICTION_FAILED", wrong)


def test_an_extra_change_that_the_rule_forbids_or_allows():
    """The sign -1 for k = 2 and m = 1 is allowed only with half a turn, and then P2 fails as well as P3"""
    record = done()
    for place in both("B", 2, 1, -1):
        record[place]["grow"] = [[2, 0.02, 0]]
    assert failed(record) == ("REGISTERED_PREDICTION_FAILED", ["P2", "P3"])
    record = done()
    for place in both("B", 2, 0, -1):
        record[place]["grow"] = [[2, 0.02, 0]]
    assert failed(record) == ("REGISTERED_PREDICTION_FAILED", ["P3"])


def test_a_rate_that_is_no_number_fails_two_gates():
    record = done()
    for place in both("product", 0, 0, 1):
        record[place]["grow"] = [[0, NAN, 0]]
    assert failed(record) == ("UNRESOLVED_GATE_FAILURE", ["G2", "G4"])


def test_a_space_that_does_not_exist_fails_the_predictions_about_it():
    record = done()
    record["rest", "B"] = {"found": False}
    assert failed(record) == ("REGISTERED_PREDICTION_FAILED", ["P1", "P4", "P5"])


# ---- the exploratory probes ------------------------------------------------------------------------------------------

def test_a_space_with_a_vortex_on_each_neck_and_its_false_changes():
    """What is left of the choice of coordinates moves at the speed 1 between fixed ends. So -(n pi / X)^2 has to be
    among the values, with the time X that light needs from the neck to the equator. All equations take part in this."""
    p = vortex.Space(0.1, 0.70, 0.52, 3.0, vortex.Space(0.1, 0.70, 0.8, 3.0))
    assert max(map(abs, p.errors())) < 2e-6 and sum(p.support()) == pytest.approx(1, abs=2e-6)
    X = quad(lambda l: 1 / p.fields(np.array([l]))["N"][0], 0, p.end, epsabs=1e-11, limit=200)[0]
    for mirror in (1, -1):
        values = vortex.radial_changes(p.fields, p.b, p.end, mirror)
        for n in (1, 2, 3):
            assert np.abs(values / (n * math.pi / X) ** 2 + 1).min() < 1e-6
    then, = [row for row in archive("second_flux_vortex")["cases"]["first"] if row["part"] == 0.52]
    now = vortex.look(p)
    names = ("Lambda", "strength", "support")
    assert [now[x] for x in names] == pytest.approx([then[x] for x in names], rel=1e-5)
    assert np.array(now["second"]["slow"]) == pytest.approx(np.array(then["second"]["slow"]), abs=1e-4)
    assert not now["first"]["grow"] and not now["second"]["grow"]


def test_the_windows_are_those_without_growth():
    run = archive("second_flux_vortex")
    assert list(run["cases"]) == list(vortex.CASES) == list(run["windows"])
    for name, rows in run["cases"].items():
        assert [row["part"] for row in rows] == list(vortex.PARTS) and vortex.window(rows) == run["windows"][name]
        low, high = run["windows"][name]
        for row in rows:
            assert max(map(abs, row["errors"])) < 2e-6
            assert np.array(row["first"]["slow"]) == pytest.approx(np.array(row["second"]["slow"]), abs=5e-4)
            for way in ("first", "second"):
                assert len(row[way]["slow"]) == 2 and (not row[way]["grow"] or not low < row["part"] < high)
            assert row["second"]["grow"] or low - 0.02 < row["part"] < high + 0.01      # the slowest are not listed
        assert vortex.support(rows) == pytest.approx(run["support"][name], rel=1e-9)
    wide, = [row for row in run["cases"]["wide neck"] if row["part"] == 0.52]       # both numbers are from the review
    assert [run["flat_over_closed"]["wide neck"], wide["support"]] == pytest.approx([1.063226, 0.65845], abs=6e-6)
    assert vortex.flat_over_closed("wide neck") == pytest.approx(run["flat_over_closed"]["wide neck"], rel=1e-8)


def test_the_map_is_the_same_on_two_grids_and_the_code_still_gives_it():
    record = done("second_flux_limits")
    assert set(record) == set(limits.jobs()) and archive("second_flux_limits")["unmatched"] == 0
    for place, x in record.items():
        if place[0] in ("map", "last"):
            assert x["allowed"]["second"], place                 # something grows in each of these spaces
            for name in limits.PLACES:
                a, b = x[name]["first"], x[name]["second"]
                slack = 0.02 if "0.03" in place else 1e-3    # on the narrowest neck the coarser grid is less exact
                assert len(a) == len(b) and np.array(a) == pytest.approx(np.array(b), rel=slack, abs=1e-5), place
    assert all(not x["grow"] for place, x in record.items() if place[0] == "higher")
    now, then = limits.slow(0.1, 0.7), record["map", "0.1", "0.7"]
    for name in limits.PLACES:
        assert np.array(now[name]["second"]) == pytest.approx(np.array(then[name]["second"]), abs=1e-5)
    now, then = limits.matter(0.7), record["matter", "0.7"]
    assert [name for name, x in now.items() if x] == [name for name, x in then.items() if x]
    for name, x in now.items():
        assert x is None or [x["from"], x["to"]] == pytest.approx([then[name]["from"], then[name]["to"]], abs=2.6e-4)


# ---- protocol, report and README -------------------------------------------------------------------------------------

def numbers(text):
    return [float(x) for x in re.findall(r"-?\d+\.?\d*", text.replace("−", "-"))]


def section(title):
    return REPORT.split(f"\n## {title}\n")[1].split("\n## ")[0]


def cells(title, start):
    """The numbers in a row of the report, for every column after the first"""
    line, = [x for x in section(title).splitlines() if x.startswith(f"| {start}")]
    return [numbers(cell) for cell in line.split("|")[2:-1]]


def words(text):
    return " ".join(text.split())


def verdicts():
    return {t["name"].split("_")[0]: t["value"] for t in archive()["tests"]}


def rate(name, k=0, mirror=1):
    return done()["shapes", name, str(k), "0", str(mirror), "second"]["grow"][0][1]


def test_the_table_of_the_protocol():
    rows = [[numbers(x)[0] for x in line.split("|")[2:-1]] for line in PROTOCOL.splitlines()
            if re.match(r"\| [ABC] \|", line)]
    assert len(rows) == 3
    for (b, flux, second, Lambda, q, circle), (name, neck) in zip(rows, probe.NECKS.items()):
        one, first = (done()["rest", name][x] for x in ("one_neck", "expected"))
        assert (b, flux) == neck and [second, Lambda] == pytest.approx([one["second"], one["Lambda"]], abs=5.1e-4)
        assert [q ** 2, circle] == pytest.approx([first[0]["rate2"][0], first[0]["circle"][0]], rel=2e-3)


def test_the_table_of_the_report():
    title = "The test"
    for i, (name, (b, flux)) in enumerate(probe.NECKS.items()):
        x, values = done()["rest", name], verdicts()
        slow, against, fits = values["P4"][name], values["P1"][name], values["P5"][name]
        for start, wanted, slack in (
                ("b and q²/b⁴", [b, flux], 1e-12), ("Second flux P²/b⁴", [x["second"]], 5.1e-4),
                ("Λ/b²", [x["Lambda"] / b ** 2], 5.1e-4), ("Radius of the circle", [x["circle"]], 5.1e-5),
                ("Distance from the neck", [x["end"]], 5.1e-4), ("**P1.**", [100 * against[0]], 0.051),
                ("— Λ/b²", [100 * against[1]], 0.051), ("— (3 − κf²)/b²", [100 * against[2]], 0.051),
                ("**P2.**", [1, 1], 0), ("**P3.**", [1, 4], 0),
                ("— their rates", [rate(name, 0, -1), rate(name, 1, 1)], 5.1e-4),
                ("**P4.**", [slow["circle"][0]], 0.051),
                ("— change of the neck", [-slow["neck"][0] / slow["circle"][0]], 5.1e-3),
                ("**P5.**", [rate(name)], 5.1e-5), ("— against one flat neck", [100 * fits[0]], 0.051),
                ("— the circle's growth", [100 * fits[1]], 0.051)):
            assert cells(title, start)[-3:][i] == pytest.approx(wanted, abs=slack), (name, start)
        assert cells(title, "Strength κf²")[-3:][i][-1] == pytest.approx(x["wound"], abs=5.1e-5)
        assert len(done()["shapes", name, "1", "0", "1", "first"]["grow"]) == 1            # k = 1 has four functions
    for start, name in (("**P1.**", "P1"), ("**P4.**", "P4_circle"), ("— change of the neck", "P4_neck"),
                        ("— against one flat neck", "P5_rate"), ("— the circle's growth", "P5_circle")):
        limit = probe.LIMITS[name][0] if name == "P1" else probe.LIMITS[name]
        assert cells(title, start)[0] == [pytest.approx(limit if name.startswith("P4") else 100 * limit)]
    assert cells(title, "**P6.**")[0] == [probe.LIMITS["P6"]]
    assert cells(title, "**P6.**")[2] == [pytest.approx(verdicts()["P6"][0], abs=5.1e-4)]


def test_the_sentences_about_the_registered_run():
    head, gates, values = words(REPORT.split("\n## ")[0]), words(section("The test")), verdicts()
    shares = [x["circle"][0] for x in values["P4"].values()]
    assert f"the circle grows by {min(shares):.1f} to {max(shares):.1f}%" in head
    ratios = [rate(name, *place) / rate(name) for name in probe.NECKS for place in ((0, -1), (1, 1))]
    assert f"would grow {min(ratios):.1f} to {max(ratios):.1f} times as fast" in head
    assert "in the times {:.0f}, {:.0f} and {:.0f}".format(*(1 / rate(name) for name in probe.NECKS)) in head
    assert "within 5% for the second flux and 1% for the constant" in head
    assert all(abs(x[0]) < 0.05 and abs(x[1]) < 0.01 for x in values["P1"].values())
    trips, = [x for x in (DOCS / "kept_action.md").read_text().splitlines() if x.startswith("| Exchange time T there")]
    growth = [limit * math.pi * done("second_flux_limits")["last", name]["allowed"]["second"][0][0]
              for limit, name in zip(numbers(trips.split("round trips")[1]), limits.LAST)]
    assert 1.8 < min(growth) < max(growth) < 2.8 and "by a factor e about two or three times during one" in head
    equation, relation = (max(abs(x[i]) for x in values["G1"].values()) for i in (0, 1))
    assert equation < 1.2e-10 and relation < 1e-10 and "within 1.2·10⁻¹⁰/b²" in gates and "within 10⁻¹⁰." in gates
    found = [x[0][1] for x in values["G2"]["found"].values()]
    assert max(abs(x - values["G2"]["exact"]) for x in found) < 1e-12 and f"rate {found[0]:.6f}, within 10⁻¹²" in gates
    assert values["G3"][0] == 0 and f"All {values['G3'][1]} false changes" in gates
    first_law = [abs(done()["rest", name]["one_neck"]["mass_check"] - 1) for name in probe.NECKS]
    assert max(first_law) < 2e-6 and "first law within 2·10⁻⁶ on A, B and C" in words(section("Checks of the model"))


def test_the_tables_and_sentences_about_the_exploratory_runs():
    record, title, hold = done("second_flux_limits"), "Limits", "What could hold the circle?"

    def shown(x, b):
        return [y for z in x if z[1] > -1e-4 for y in (z if z[1] > 1e-4 else z[:1])] if b is None else [
            y / b for y in shown(x, None)]
    fluxes = [str(x[0]) for x in cells(title, "q²/b⁴")]
    for start, name in (("With BAM's rule", "allowed"), ("Excluded, k = 0", "odd"), ("Excluded, k = 1", "first")):
        for flux, cell in zip(fluxes, cells(title, start), strict=True):
            wanted = shown(record["map", "0.1", flux][name]["second"], 0.1)
            assert len(cell) == len(wanted) and all(abs(x - y) < (0.51 if y > 9.95 else 0.0051)
                                                    for x, y in zip(cell, wanted)), (start, flux)
    text, count = words(section(title)), len(limits.RADII) * len(limits.FLUXES)
    assert f"I looked at {count} spaces with b from {min(limits.RADII)} to {max(limits.RADII)}," in words(REPORT)
    runaway = [record["map", "0.1", flux]["allowed"]["second"][0][0] * 0.1 for flux in ("0.2", "0.45")]
    assert "the rate is {:.1f}/b for 0.2 and {:.1f}/b for 0.45".format(*runaway) in text
    for b in limits.RADII:
        kinds = [len(record["map", str(b), flux]["allowed"]["second"]) for flux in ("0.5", "0.53", "0.55", "0.6")]
        assert kinds == ([2, 2, 2, 1] if b == 0.2 else [2, 2, 1, 1])
    last = [record["last", name]["allowed"]["second"] for name in limits.LAST]
    assert "are {:.3f}, {:.3f} and {:.3f}.".format(*(x[0][0] for x in last)) in text and len(last[0]) == 2

    for name, neck in limits.OTHERS.items():
        assert "({}, {:.2f})".format(*neck) in text
        grow = {place[2:5] for place, x in record.items() if place[:2] == ("other", name) and x["grow"]}
        assert grow == {("0", "0", "1"), ("0", "0", "-1"), ("1", "0", "1")}
        assert all(len(x["grow"]) <= 1 for place, x in record.items() if place[:2] == ("other", name))
    higher = {(int(k), int(m)) for name, k, m, *_ in (x for x in record if x[0] == "higher")}
    assert higher == {(k, m) for k in range(9, 14) for m in range(3)} | {(k, m) for k in range(4) for m in range(5, 10)}
    assert "k from 9 to 13 for m up to 2, and at m from 5 to 9 for k up to 3" in text

    longer = [record["large", str(Q), "0.01"] for Q in (0.6, 0.67, 0.7, 0.75, 0.85)]
    assert [[round(y["circle"], 6) for y in x["way"]] for x in longer] == [list(limits.SIZES)] * 5

    def span(i, name, digits):
        values = [x["way"][i][name] for x in longer]
        return round(min(values), digits), round(max(values), digits)
    assert span(1, "folds", 1) == (4.5, 4.6) and span(2, "folds", 1) == (5.8, 5.9)
    assert "twice as long after 4.5 to 4.6, and five times as long after 5.8 to 5.9" in text
    assert span(1, "volume", 2) == (1.1, 1.15) and span(2, "volume", 2) == (1.28, 1.42)
    assert "by 10 to 15% and by 28 to 42%" in text and span(3, "folds", 1) == (7.4, 7.7) and "after 7.4 to 7.7" in text
    assert min(x["last_neck"]["circle"] for x in longer) == pytest.approx(3.41, abs=0.01) and "Up to 3.4 times" in text
    assert 0.88 < min(x["last_neck"]["radius"] for x in longer) and "shrinks by at most 12%" in text
    shorter = [record["large", str(Q), "-0.01"] for Q in (0.6, 0.67, 0.7, 0.75, 0.85)]
    assert "reaches {:.0f}, {:.0f} and {:.0f}% of its".format(*(100 * x["smallest"] for x in shorter[:3])) in text
    assert all(x["smallest"] is None and x["way"][0]["circle"] < 0.51 for x in shorter[3:])

    fluxes = [str(x[0]) for x in cells(hold, "q²/b⁴")]
    for start, name in (("Field wound", "field wound around the circle"), ("Branes", "branes across the circle")):
        for flux, cell in zip(fluxes, cells(hold, start)[-len(fluxes):], strict=True):
            x = record["matter", flux][name]
            assert cell == pytest.approx([x["from"], x["to"]], abs=5.1e-4) and not x["gaps"]
    for flux in map(str, limits.FLUXES):
        x = record["matter", flux]
        assert x["dust"] is None and x["light around the circle"] is None
        strings = x["strings in the volume"]
        assert strings is None or strings["to"] - strings["from"] < 1.1e-3
    rows = [[numbers(y) for y in x.split("|")[1:-1]] for x in section(hold).splitlines() if x.startswith("| 0.")]
    cases = {(b, flux, mass): name for name, (b, flux, mass) in vortex.CASES.items()}
    assert len(rows) == len(cases)
    run = archive("second_flux_vortex")
    for (b,), (flux,), (mass,), full, closed, share, simple in rows:
        name = cases[b, flux, mass]
        assert full == pytest.approx(run["windows"][name], abs=5.1e-4)
        assert closed == pytest.approx([x * run["flat_over_closed"][name] for x in run["windows"][name]], abs=5.1e-4)
        assert share == pytest.approx(run["support"][name], abs=5.1e-4)
        x = record["matter", str(flux)]["field wound around the circle"]
        assert simple == pytest.approx([x["from"], x["to"]], abs=5.1e-4)


def test_the_readme_says_the_same():
    row, = [line for line in README.splitlines() if line.startswith("| Two magnetic fluxes hold a closed space")]
    rates = "`{:.4f}, {:.4f}, {:.4f}`".format(*(rate(name) for name in probe.NECKS))
    windows, shares = ([x for y in archive("second_flux_vortex")[name].values() for x in y]
                       for name in ("windows", "support"))
    assert rates in row and f"All `{verdicts()['G3'][1]}` false changes" in row and "grows by 5.0 to 5.3%" in row
    assert "`P²/b⁴` is {:.2f} to {:.2f} of its value for one flat neck".format(min(windows), max(windows)) in row
    assert "supplies {:.0f} to {:.0f}% of `ρ + p`".format(100 * min(shares), 100 * max(shares)) in row
    text = words(README.split("\n[Can two magnetic fluxes hold a closed space with two necks?]")[1].split("\n\n")[0])
    assert "Six of them grow, and BAM's antipodal rule excludes five" in text and "factor e two or three times" in text
    changes = words((DOCS.parent / "CHANGELOG.md").read_text().split("](docs/second_flux.md)")[1].split("\n\n")[0])
    assert "(4 gates, 6 of 6 predictions)" in changes and "six grow. BAM's antipodal rule excludes five" in changes


def test_the_reproduce_section_names_the_archived_runs():
    text = section("Reproduce")
    for name, i in (("second_flux", 0), ("second_flux_limits", -1), ("second_flux_window", -1),
                    ("second_flux_vortex", -1)):
        assert f"`{sorted((probe.HERE / 'runs').glob(f'*_{name}_probe'))[i].name}`" in text
