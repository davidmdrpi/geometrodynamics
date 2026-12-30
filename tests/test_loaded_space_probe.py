"""The two registered tests of spaces whose fluxes are set for their packet: what their judges accept, and the texts"""

import copy
import functools
import json
import math
import re
from pathlib import Path

import numpy as np
import pytest

from experiments.closure_ledger import loaded_space_limits_probe as limits
from experiments.closure_ledger import loaded_space_long_probe as longer
from experiments.closure_ledger import loaded_space_probe as first
from experiments.closure_ledger import loaded_space_vibrations_probe as second
from experiments.closure_ledger import plot_loaded_space as tables
from geometrodynamics.bulk import closed_shapes
from geometrodynamics.waves.loaded_space import Loaded, follow

DOCS = Path(__file__).resolve().parents[1] / "docs"
PROTOCOL, AGAIN, REPORT = [(DOCS / f"loaded_space{x}.md").read_text() for x in ("_prereg", "_second_prereg", "")]
README, CHANGES = (DOCS.parent / "README.md").read_text(), (DOCS.parent / "CHANGELOG.md").read_text()
NAN, RIGHT = math.nan, "THE_VIBRATIONS_OF_THE_SPACE_DECIDE_WHETHER_IT_KEEPS_ITS_PACKET"
STAYED = dict(why=["held", "held"], end=[100.0, 100.0], apart={"circle": 0.0, "detector": 0.0})
LOST = dict(why=["gone", "gone"], end=[20.0, 20.0])


@functools.lru_cache(None)
def archive(name):
    return json.loads(tables.run_of(name).read_text())


def done(name="loaded_space"):
    record = copy.deepcopy(archive(name)["done"])
    return {tuple(place.split(" | ")): x for place, x in record.items()} if "vibrations" not in name else record


def failures(result):
    return [t["name"].split("_")[0] for t in result["tests"] if not t["pass"]]


def judged(record):
    result = (first if ("rest", "A") in record else second).judge(record)
    return result["verdict_class"], failures(result)


def change(record, place, path, value):
    """Put another number into the record, for example (0, "apart", "circle")"""
    x = record[place]
    for step in path[:-1]:
        x = x[step]
    x[path[-1]] = value


# ---- the first test and its judge ------------------------------------------------------------------------------------

def test_the_first_archived_run_failed(about):
    run = archive("loaded_space")
    again = json.loads(json.dumps(first.judge(done())))
    assert again == about({name: run[name] for name in again})
    assert run["verdict_class"] == "UNRESOLVED_GATE_FAILURE"
    assert [t["name"][:2] for t in run["tests"]] == ["G1", "G2", "G3", "G4", "G5", "G6", "P1", "P2", "P3", "P4", "P5"]
    assert failures(run) == ["G3", "G4", "P1", "P2", "P3", "P4"]


def passing():
    """The first record with other numbers where it failed, so that its judge can be tested"""
    record = done()
    record["run", "E", "matched"] = copy.deepcopy(record["run", "D", "matched"])
    for x in record["run", "F", "matched"]:
        x["full"] = 0.95
    for name in ("old", "A", "F"):
        record["run", name, "over"][0].update(LOST)
    for name in "EF":
        record["run", name, "offset"] = copy.deepcopy(record["run", "D", "offset"])
    for name in "DE":
        del record["shapes", name, "0", "0", "1"]["soft"][2:]
    return record


MATCHED, OFFSET, OVER, EMPTY = (("run", "A", x) for x in ("matched", "offset", "over", "unchanged"))
FIRST = [
    ("G1", ("rest", "A"), ("left",), 1.1e-7), ("G1", ("rest", "E"), ("left",), NAN),
    ("G1", ("rest", "B"), ("errors", 1), -1.1e-7),
    ("G2", ("rest", "C"), ("range", 0), 0.0239 - 0.0021), ("G2", ("rest", "D"), ("range", 1), 0.2114 + 0.0021),
    ("G2", ("rest", "F"), ("rim", 1), 3.335e-3 * 1.011), ("G2", ("rest", "E"), ("rim", 1), NAN),
    ("G3", MATCHED, (0, "apart", "circle"), 0.0021), ("G3", OFFSET, (3, "apart", "detector"), 0.011),
    ("G3", OVER, (0, "end"), [20.0, 21.1]), ("G3", MATCHED, (1, "apart", "detector"), NAN),
    ("G4", MATCHED, (1, "constraint"), [1e-9, 1.1e-5]), ("G4", EMPTY, (0, "constraint"), [NAN, 1e-9]),
    ("G5", ("shapes", "C", "8", "4", "1"), ("unmatched",), 1),
    ("G6", ("sign", "B", "metric"), ("quiet",), False), ("G6", ("sign", "E", "magnetic field"), ("resolved",), False),
    ("P1", MATCHED, (0, "circle"), [0.01, 0.051]), ("P1", MATCHED, (1, "full"), 0.89),
    ("P1", MATCHED, (0, "empty"), 0.11),
    ("P1", MATCHED, (0, "why"), ["gone", "gone"]), ("P1", MATCHED, (0, "why"), ["gone", "not converged"]),
    ("P2", EMPTY, (1, "end"), [1.1, 1.1]), ("P3", OFFSET, (4, "why"), ["gone", "gone"]),
    ("P4", ("shapes", "A", "0", "0", "1"), ("grow",), [[0, 0.01, 0]]),
    ("P4", ("shapes", "B", "0", "0", "1"), ("grow",), []),
    ("P4", ("shapes", "E", "3", "1", "1"), ("grow",), [[3, 0.01, 0.2]]),
    ("P4", ("shapes", "D", "2", "1", "1"), ("soft",), [[-1.0, 0]]),
    ("P4", ("shapes", "F", "0", "0", "1"), ("soft",), []),
    ("P5", ("sign", "D", "metric"), ("opposite",), 4), ("P5", ("sign", "A", "magnetic field"), ("opposite",), 5)]


@pytest.mark.parametrize("name, place, path, value", FIRST)
def test_every_part_of_the_first_test_can_fail_alone(name, place, path, value):
    record = passing()
    assert judged(record) == ("A_SPACE_WITH_FLUXES_SET_FOR_ITS_PACKET_HOLDS_IT_FOR_100_EXCHANGE_TIMES", [])
    change(record, place, path, value)
    assert judged(record) == ("UNRESOLVED_GATE_FAILURE" if name[0] == "G" else "REGISTERED_PREDICTION_FAILED", [name])


@pytest.mark.parametrize("place, i, wrong", [(OVER, 0, "P2"), (EMPTY, 0, "P2"), (OFFSET, 1, "P3")])
def test_a_packet_that_should_be_lost_but_stays(place, i, wrong):
    record = passing()
    record[place][i].update(STAYED)
    assert judged(record) == ("REGISTERED_PREDICTION_FAILED", [wrong])
    record[place][i].update(why=["held", "gone"])                                    # only on one of the two grids
    assert judged(record) == ("UNRESOLVED_GATE_FAILURE", ["G3", wrong])


@pytest.mark.parametrize("lacks", [("rest", "A"), ("run", "B", "under"), ("sign", "E", "metric"),
                                   ("shapes", "F", "8", "4", "-1")])
def test_a_partial_run_gets_no_verdict(lacks):
    record = done()
    del record[lacks]
    result = first.judge(record)
    assert result["verdict_class"] == "PARTIAL_RUN_WITHOUT_A_VERDICT" and not result["tests"]
    assert result["not_as_registered"] == [" ".join(lacks)]


def test_a_forbidden_change_may_grow():
    """The two necks fall towards each other if BAM's rule doesn't hold. The fourth prediction isn't about this"""
    assert all(done()["shapes", name, "1", "0", "1"]["grow"] for name in first.NEW) and not first.by_rule(1, 0, 1)


# ---- the second test and its judge -----------------------------------------------------------------------------------

def test_the_second_archived_run_is_the_registered_one(about):
    run = archive("loaded_space_vibrations")
    again = json.loads(json.dumps(second.judge(done("loaded_space_vibrations"))))
    assert again == about({name: run[name] for name in again})
    assert [t["name"][:2] for t in run["tests"]] == ["G1", "G2", "G3", "G4", "P1", "P2", "P3", "P4"]
    assert (run["verdict_class"], failures(run)) == (RIGHT, [])


SECOND = [
    ("G1", "K1", ("rest", "left"), 1.1e-7), ("G1", "L2", ("rest", "errors", 1), NAN),
    ("G2", "K5", ("rest", "range", 0), 0.0320 + 0.0021), ("G2", "R1", ("rest", "range", 1), 0.0465 - 0.0021),
    ("G2", "L1", ("rest", "rim", 1), 3.701e-4 * 1.011), ("G2", "R2", ("rest", "takes"), 1.487 * 0.94),
    ("G2 P4", "K2", ("rest", "takes"), NAN),
    ("G3", "K3", ("packets", 0, "apart", "circle"), 0.0021), ("G3", "R3", ("packets", 1, "apart", "detector"), 0.011),
    ("G3", "L3", ("packets", 1, "end"), [20.0, 22.3]), ("G3", "K4", ("packets", 0, "apart", "circle"), NAN),
    ("G4", "L2 lighter", ("packets", 0, "constraint"), [1e-9, 1.1e-5]),
    ("G4", "L1", ("packets", 1, "constraint"), [NAN, 1e-9]),
    ("P1", "K1", ("packets", 0, "circle"), [0.01, 0.051]), ("P1", "L2 lighter", ("packets", 1, "empty"), 0.11),
    ("P1", "K4", ("packets", 1, "why"), ["gone", "gone"]),
    ("P3", "R1", ("packets", 0, "full"), 0.91), ("P3", "R3", ("packets", 1, "why"), ["gone", "gone"]),
    ("P4", "K3", ("packets", 1, "full"), 0.99), ("P1 P4", "K5", ("packets", 0, "full"), 0.89)]


@pytest.mark.parametrize("names, place, path, value", SECOND)
def test_every_part_of_the_second_test_can_fail_alone(names, place, path, value):
    record = done("loaded_space_vibrations")
    change(record, place, path, value)
    verdict = "UNRESOLVED_GATE_FAILURE" if names[0] == "G" else "REGISTERED_PREDICTION_FAILED"
    assert judged(record) == (verdict, names.split())


def test_a_packet_that_stays_on_a_space_that_should_lose_it():
    record = done("loaded_space_vibrations")
    record["K5 heavier"]["packets"][1].update(STAYED)
    assert judged(record) == ("REGISTERED_PREDICTION_FAILED", ["P2"])
    record["K5 heavier"]["packets"][1].update(why=["gone", "held"])
    assert judged(record) == ("UNRESOLVED_GATE_FAILURE", ["G3", "P2"])


def test_the_other_mass_of_the_wave_does_not_stay_behind():
    usual = second.vortex_packet.MU, second.loaded_space.MU
    with pytest.raises(ZeroDivisionError), second.wave(1.3):
        assert (second.vortex_packet.MU, second.loaded_space.MU) == (1.3 ** 2, 1.3 ** 2)
        1 / 0
    assert (second.vortex_packet.MU, second.loaded_space.MU) == usual == (9 / 4, 9 / 4)
    assert not set(second.SPACES) & set(first.SPACES)


# ---- the code against the archives -----------------------------------------------------------------------------------

def test_the_code_still_gives_the_archived_motion():
    then, (n, dt) = done()["run", "A", "matched"][0]["series"], first.GRIDS[1]
    m = Loaded(first.space("A"), n).rest(first.REST["A"][2] * first.SPACES["A"][0] ** 3)
    now = follow(m, [m.solve(m.matched(), 0.0)], 3, dt, first.LOST)["rows"][::5, 0, :3].T
    for name, values, room in zip(("circle", "neck", "detector"), now, (3e-6, 3e-6, 3e-5)):
        assert values == pytest.approx(then[name][:len(values)], abs=room), name
    assert m.fluxes == pytest.approx(done()["rest", "A"]["fluxes"], rel=1e-5)
    assert [x.real for x in m.slow] == pytest.approx([x[0] for x in done()["rest", "A"]["slow"]], rel=1e-4)


def test_the_code_still_gives_the_archived_scan():
    for place in (("B", 0, 0, 1), ("A", 1, 0, 1), ("D", 2, 1, 1)):
        then, now = done()[("shapes", *map(str, place))], first.shapes(*place)
        assert now["unmatched"] == then["unmatched"] == 0
        assert [x[0] for x in now["grow"]] == [x[0] for x in then["grow"]]
        assert [x[1] for x in now["grow"]] == pytest.approx([x[1] for x in then["grow"]], rel=1e-5)


def test_another_mass_of_the_wave_still_gives_the_archived_numbers():
    """The second control: on this space the usual wave has a resonance, and the lighter one has none"""
    then = done("loaded_space_vibrations")["L2 lighter"]
    (n, dt), numbers = second.grids("L2 lighter")[1], second.REST["L2 lighter"]
    with second.wave(1.3):
        m = Loaded(second.space("L2 lighter"), n).rest(numbers[2] * 0.14 ** 3)
        now = follow(m, [m.solve(m.matched(), 0.0)], 2, dt, first.LOST)["rows"][::5, 0, :3].T
        speed, part = m.vibrations()
    for name, values, room in zip(("circle", "neck", "detector"), now, (3e-6, 3e-6, 3e-5)):
        assert values == pytest.approx(then["packets"][0]["series"][name][:len(values)], abs=room), name
    assert m.packet.tone[:2] == pytest.approx(then["rest"]["tones"], rel=1e-6)
    assert part.sum() == pytest.approx(then["rest"]["takes"], rel=0.01)
    assert speed[np.argmax(part.sum(1))] == pytest.approx(then["rest"]["strongest"]["frequency"], rel=1e-5)


def test_the_exploratory_run_has_all_cases():
    run, record = archive("loaded_space_limits"), done("loaded_space_limits")
    assert run["verdict_class"] == "EXPLORATORY_RUNS_WITHOUT_A_VERDICT"
    assert set(record) == {tuple(map(str, name)) for name in limits.jobs()}
    assert len(tables.cases()) == 30 + 13 and all(x["stayed"] in (0, 1, 2) for x in tables.cases().values())


def test_the_numbers_of_the_rule_can_be_calculated_again():
    then = done("loaded_space_limits")
    for place in (("first", "E"), ("second", "L2 lighter")):
        now = limits.known(*place)
        for key, room in (("takes", 1e-3), ("tolerance", 1e-4), ("rise", 1e-3)):
            assert now[key] == pytest.approx(then[("known", *place)][key], rel=room), (place, key)


def test_the_two_magnetic_fields_pay_for_the_packet():
    """To first order this is exact, because the total energy doesn't change if a space at rest changes a little"""
    then = done("loaded_space_limits")
    for name in first.SPACES:
        assert sum(then["paid", name][key] for key in ("three-form", "Maxwell field")) == pytest.approx(1, abs=0.01)
    assert limits.paid("old") == pytest.approx(then["paid", "old"], rel=1e-5)


def test_equal_parts_are_the_registered_packet():
    """The space for another split is the registered one if the split is the registered one"""
    for x in (x for name in first.SPACES for x in done("loaded_space_limits")["split", name] if x["part"] == 0.5):
        assert abs(x["circle"]) < 1e-9
    m = limits.Split(first.space("old"), 40).rest(first.REST["old"][2] * 1e-3)
    fluxes = m.fluxes
    assert m.with_the_same_fluxes(0.5).load == pytest.approx(first.REST["old"][2] * 1e-3, rel=1e-8)
    assert m.with_the_same_fluxes(0.25).fluxes == fluxes and m.load < first.REST["old"][2] * 1e-3


def test_the_slow_pair_is_a_change_of_the_potential():
    """An equation of its own gives the value that the scan of the first test finds"""
    for name in "DE":
        value = done("loaded_space_limits")["potential", name]["alone"][1]
        near = sorted(done()["shapes", name, "0", "0", "1"]["soft"], key=lambda z: abs(complex(*z) - value))[:2]
        assert [z[0] for z in near] == pytest.approx([value, value], rel=1e-4), name


# ---- the longer runs -------------------------------------------------------------------------------------------------

def test_the_slow_swings_are_read_correctly():
    t, rates = np.arange(0, 45, 0.05), [0.6, 1.1]
    circle = 0.002 + 0.010 * np.cos(rates[0] * t + 0.3) + 0.004 * np.sin(rates[1] * t)
    assert longer.swings(t, circle, rates) == [[0.01, 0.004]] * 2                          # two full stretches of 20


def test_the_longer_run_starts_like_the_registered_ones():
    """Both have the slow swings of the first 100 exchange times. The registered one is that on the finer grid"""
    record, second_record = done("loaded_space_long"), done("loaded_space_vibrations")
    assert archive("loaded_space_long")["verdict_class"] == "EXPLORATORY_RUNS_WITHOUT_A_VERDICT"
    assert set(record) == set(longer.jobs()) and len(record) == 15
    for (test, name), runs in record.items():
        rest = done()["rest", name] if test == "first" else second_record[name]["rest"]
        pair = done()["run", name, "matched"] if test == "first" else second_record[name]["packets"]
        rates = [z[0] * rest["exchange_time"] for z in rest["slow"]]
        assert all(tables.held(x) for x in pair)
        for x, seen in zip(pair, runs[0]["swings"]):
            circle = np.array(x["series"]["circle"])
            then = longer.swings(np.arange(len(circle)) / 4, circle, rates)
            assert len(then) == 5 and np.array(then) == pytest.approx(np.array(seen[:5]), abs=4e-4), (test, name)


# ---- the numbers in the texts ----------------------------------------------------------------------------------------

def numbers(text):
    return [float(x) for x in re.findall(r"[-+]?\d+\.?\d*", text.replace("−", "-"))]


def words(text):
    return " ".join(text.split())


def section(title, text=REPORT):
    return words(text.split(f"\n## {title}\n")[1].split("\n## ")[0])


def table(text, columns):
    """The rows of all tables with this many columns: a list of cells for each first cell"""
    rows = [[x.strip() for x in line.split("|")[1:-1]] for line in text.splitlines() if line.startswith("|")]
    return {x[0]: [numbers(cell) for cell in x[1:]] for x in rows if len(x) == columns}


def periods(rest):
    return [2 * math.pi / z[0] / rest["exchange_time"] for z in rest["slow"]]


def test_the_tables_of_the_protocols():
    """They were made before the runs. The archives and the constants of the probes have the same numbers"""
    rows, record = table(PROTOCOL, 12), done()
    for name, (b, flux, mass, share) in first.SPACES.items():
        cells, x, (low, high, load, rim) = rows[name.capitalize()], record["rest", name], first.REST[name]
        assert sum(cells[:4], []) == [b, flux, mass, share]
        assert cells[4:7] == [[low, high], [load], [pytest.approx(rim, abs=5.1e-7)]]
        assert x["range"] == pytest.approx([low, high], abs=1.1e-4) and x["rim"][1] == pytest.approx(rim, rel=2e-3)
        assert cells[7] == pytest.approx([100 * y for y in x["fluxes"]], abs=5.1e-3)
        assert cells[8] == pytest.approx([y / rim for y in x["mismatch"]], abs=5.1e-3)
        assert cells[9] == pytest.approx([x["exchange_time"]], abs=5.1e-3)
        assert cells[10] == pytest.approx(periods(x), abs=0.051)
    rows, record = table(AGAIN, 12), done("loaded_space_vibrations")
    names = {"K5 heavier": "K5, heavier wave", "L2 lighter": "L2, lighter wave"}
    for name, place in second.SPACES.items():
        cells, x, (low, high, load, rim, takes) = rows[names.get(name, name)], record[name]["rest"], second.REST[name]
        assert sum(cells[:5], []) == list(place) and cells[5:7] == [[low, high], [load]]
        assert cells[7] == pytest.approx([100 * rim / load], abs=5.1e-3)
        assert cells[8] == pytest.approx([takes], rel=6e-3)
        ratio = min(takes, 1) / (rim / load)
        assert cells[9] == pytest.approx([ratio], abs=0.051 if ratio < 10 else 0.51)
        assert cells[10] == pytest.approx([x["exchange_time"]], abs=5.1e-3)
        assert x["range"] == pytest.approx([low, high], abs=1.1e-4) and x["rim"][1] == pytest.approx(rim, rel=2e-3)


def test_the_tables_of_the_report():
    """They are printed by the script that draws the figure"""
    for lines in (tables.first_table(), tables.second_table(), tables.third_table()):
        assert "\n" + lines + "\n" in REPORT


def test_the_result():
    head, record = words(REPORT.split("\n## ")[0]), done("loaded_space_vibrations")
    ends = [x["end"][-1] for name in second.LOSE for x in record[name]["packets"]]
    stay = [name for name in second.SPACES if name not in second.LOSE]
    assert f"after {min(ends):.0f} to {max(ends):.0f} exchange times" in head and "Nine of the 13 cases" in head
    assert (len(stay), len(second.LOSE)) == (9, 4)
    loads = [second.REST[name][2] for name in stay]
    assert f"the action {min(loads):.3f} to {max(loads):.3f} b³" in head
    usual = [x for name in second.KEEP for x in record[name]["packets"]]
    full, empty = min(x["full"] for x in usual), max(x["empty"] for x in usual)
    assert "at least 94% of the action each time and then gives back all but 0.6%" in head
    assert 0.94 < full < 0.95 and 0.005 < empty < 0.006 and {x["exchanges"] for x in usual} == {50}
    worst = min(x["full"] for name in second.KEEP_IN_RESONANCE for x in record[name]["packets"])
    assert f"at worst {100 * worst:.0f}%" in head
    fluxes = [y for x in (*(done()["rest", name] for name in first.SPACES), *(x["rest"] for x in record.values()))
              for y in x["fluxes"]]
    assert 0.019 < max(map(abs, fluxes)) < 0.02 and "change by 2% at most" in head
    ends = [x["end"][-1] for name in ("old", "A", "D", "F") for x in done()["run", name, "unchanged"]]
    assert max(ends) < 1 and "lost within one exchange time" in head


def test_the_sentences_about_the_first_test():
    text, record, run = section("The first test failed"), done(), archive("loaded_space")
    checks = {t["name"][:2]: t for t in run["tests"]}
    assert "`UNRESOLVED_GATE_FAILURE`, because two of the six gates did not hold" in text and len(checks) == 11
    assert checks["G3"]["value"] == ["A over", "F over", "F +1.5 +1"]                  # and G4 fails in one more run
    loose = [(name, i) for name in first.SPACES for i, x in enumerate(record["run", name, "offset"])
             if max(x["constraint"]) > first.LIMITS["G4"]]
    assert loose == [("F", 0), ("F", 2)] and "failed in four runs that belong to P2 and P3" in text
    apart = [record["run", name, "over"][0]["apart"]["circle"] for name in "AF"]
    assert [f"{x:.3f}" for x in apart] == ["0.010"] * 2 and "differed by 0.010 in the circle, and 0.002 was" in text
    ends = record["run", "F", "offset"][0]["end"]
    assert "ended after {:.1f} and {:.1f} T on the two grids".format(*ends) in text
    assert 2e-5 < max(record["run", "F", "offset"][2]["constraint"]) < 3e-5 and "only good to 3·10⁻⁵ instead" in text
    matched = [x for name in first.SPACES for x in record["run", name, "matched"]]
    assert all(max(x["constraint"]) < 1e-5 and max(x["apart"].values()) < 0.01 for x in matched)
    assert f"only got {tables.down(min(x['full'] for x in record['run', 'F', 'matched']), 3)} of the action" in text
    grown = [100 * record["run", name, "over"][0]["circle"][-1] for name in ("old", "A", "F")]
    assert "until the circle had changed by {:.0f} to {:.0f}%".format(min(grown), max(grown)) in text
    soft = {name: len(record["shapes", name, "0", "0", "1"]["soft"]) for name in first.NEW}
    assert soft == dict(A=2, B=2, C=2, D=4, E=4, F=2) and "on D and E the scan found two more" in text
    assert "Changes of the two potentials alone are not taken out" in closed_shapes.true_changes.__doc__


def test_the_sentences_about_the_space_that_lost_its_packet():
    text, x = section("Why space E lost its packet"), done("loaded_space_limits")["trace", "E"]
    assert f"has the frequency {x['vibration']:.4f}, and ω₁ + ω₂ is {sum(done()['rest', 'E']['tones']):.4f}" in text
    packet, taken = np.add(x["first"], x["second"]), x["vibration_from_0.5_T"]
    assert "this one vibration has taken {:.0f}% of the packet's action, and after five {:.0f}%".format(
        100 * taken[15], 100 * taken[45]) in text                                         # ten samples in each T
    both = [np.mean(packet[i - 5:i + 6]) + taken[i - 5] for i in range(5, 51)]
    room, = re.findall(r"what the vibration gets agree within (\d+)% until then", text)
    assert int(room) - 1 < 100 * max(abs(np.array(both) - 1)) < int(room)
    rest, ends = done()["rest", "E"], [y["end"][-1] for y in done()["run", "E", "matched"]]
    assert f"E tolerates only {100 * rest['rim'][1] / first.REST['E'][2]:.2f}%" in text
    assert f"after {ends[0]:.1f} T the circle has changed by 20%" in text and first.LOST == 0.2


def test_the_sentences_about_the_second_test():
    text, record, run = section("The second test"), done("loaded_space_vibrations"), archive("loaded_space_vibrations")
    checks = {t["name"][:2]: t["value"] for t in run["tests"]}
    tolerance = {name: 100 * record[name]["rest"]["rim"][1] / second.REST[name][2] for name in second.SPACES}
    some = [tolerance[name] for name in second.KEEP_IN_RESONANCE]
    assert f"tolerate {min(some):.1f} to {max(some):.1f}%" in text and "tolerate less than 0.7%" in text
    assert max(tolerance[name] for name in ("L1", "L2", "L3")) < 0.7
    assert len(second.KEEP + second.LOSE) == 10 and "hold for both packets in all ten cases" in text
    clock = [x["clock"] for x in record["R3"]["packets"]]
    assert {f"{x:.1f}" for x in clock} == {"1.8"} and "takes 1.8 times as long" in text
    misses = {name: [(1 - x["full"]) / record[name]["rest"]["takes"] for x in record[name]["packets"]]
              for name in second.KEEP}
    usual = [x for name in second.KEEP[1:] for x in misses[name]]
    assert "what the vibrations can take, {:.1f} to {:.1f} times x".format(min(usual), max(usual)) in text
    assert min(misses["K1"]) > 2 and 0.009 < 1 - max(x["full"] for x in record["K1"]["packets"]) < 0.012
    heavier, lighter = (second.SPACES[name][4] / 1.5 - 1 for name in ("K5 heavier", "L2 lighter"))
    assert (round(100 * heavier), round(100 * lighter)) == (2, -13)
    assert "a wave that is 2% heavier is lost, and on that of L2 one that is 13% lighter stays" in text

    assert max(abs(x) for values in checks["G1"].values() for x in values) < 4e-10 and "within 4·10⁻¹⁰" in text
    misses = list(zip(*checks["G2"].values()))
    assert max(misses[0] + misses[1]) < 5.1e-5 and max(misses[2]) < 2e-4 and max(misses[3]) < 3e-4
    assert "differs by 0.00005 b³ at most, t by 0.02% and x by 0.03%" in text
    stayed = [x["apart"] for pair in record.values() for x in pair["packets"] if tables.held(x)]
    assert max(x["circle"] for x in stayed) < 3e-5 and max(x["detector"] for x in stayed) < 6e-4
    assert "differ by 3·10⁻⁵ in the circle and by 6·10⁻⁴ in the detector's part" in text
    ends = [x["end"] for name in second.LOSE for x in record[name]["packets"]]
    assert max(abs(a / b - 1) for a, b in ends) < 1e-3 and "the two times agree within 0.1%" in text
    assert checks["G4"] < 6e-7 and "within 6·10⁻⁷/b². The limit was 10⁻⁵/b²" in text
    assert (second.LIMITS["G1"], second.LIMITS["G4"]) == (1e-7, 1e-5) and f"`{RIGHT}`" in text


def test_the_sentences_about_how_it_works():
    why, how, record = section("Why it did not work before"), section("How it works"), done("loaded_space_limits")
    old = record["paid", "old"]
    assert f"by a factor of {math.exp(old['swing']):.1f}" in why and "balance 0.057 b³" in why
    assert f"The three-form pays {100 * old['three-form']:.0f}% and the Maxwell field the rest" in why
    assert first.REST["old"][2] == 0.057
    again = done("loaded_space_vibrations")
    tolerances = [100 * done()["rest", name]["rim"][1] / first.REST[name][2] for name in first.SPACES]
    tolerances += [100 * again[name]["rest"]["rim"][1] / second.REST[name][2] for name in second.SPACES]
    assert f"it is only {min(tolerances):.1f} to {max(tolerances):.1f}% in the two tests" in how
    packets = [x for name in first.SPACES for x in done()["run", name, "matched"]]
    packets += [x for name in second.SPACES for x in again[name]["packets"]]
    assert max(x["series"]["detector"][0] for x in packets) < 0.003 and "in the wave, up to 0.3%" in how
    mismatch = [abs(x["mismatch"][i]) / x["rim"][1] for x in (*(done()["rest", name] for name in first.SPACES),
                                                              *(x["rest"] for x in again.values())) for i in (0, 1)]
    assert max(mismatch) < 0.5                                                 # so all of them fit at the start


def test_the_sentences_about_the_limit():
    text, all_cases = section("Where the limit comes from"), list(tables.cases().values())
    both, none = ([x["ratio"] for x in all_cases if not x["registered"] and x["stayed"] == n] for n in (2, 0))
    assert f"It lay between {max(both):.0f} and {min(none):.0f}" in text and tables.BETWEEN[0] == round(max(both))
    rises = sorted(100 * x["rise"] for x in all_cases)
    assert rises[0] < 0 and (len(rises) - 1, len(rises)) == (42, 43)
    assert f"by {rises[1]:.0f} to {rises[-1]:.0f}% in 42 of the 43 cases" in text
    below = [x for x in all_cases if x["lift"] < 1]
    assert f"none of the {len(below)} cases with less than 1 lost a packet within 100 T" in text
    assert {x["stayed"] for x in below} == {2}
    assert min(x["alike"] for x in all_cases) > 0.9                      # it is the same vibration at the rim


def growth(x):
    """For both packets: the largest size of the slower swing after the first 100 exchange times, in units of that
    before"""
    return [max(size[0] for size in sizes[5:]) / max(size[0] for size in sizes[:5]) for sizes in x["swings"]]


def ratio(rest):
    """Of the frequencies of the two slow swings"""
    return rest["slow"][1][0] / rest["slow"][0][0]


def test_the_sentences_about_what_happens_later():
    text, head, record = section("What happens later"), words(REPORT.split("\n## ")[0]), done("loaded_space_long")
    more, stay, both = done("loaded_space_limits"), ["held", "held"], [40, 48]
    lost = {name: runs for name, runs in record.items() if runs[-1]["why"] != stay}
    lost["D"] = [more["later", "D", "1.5", "0.106", "600", grid] for grid in "01"]
    ends = {name: [sorted(round(t) for t in x["end"]) for x in runs] for name, runs in lost.items()}
    assert ends == {("first", "F"): [[178, 201]] * 2, "D": [[388, 436], [388, 504]]}
    assert all([x["points"] for x in runs] == both and "held" not in runs[-1]["why"] for runs in lost.values())
    assert all(runs[0]["end"] == [300.0, 300.0] for name, runs in record.items() if name not in lost)
    assert "**After 300 T 14 of them still had both packets,**" in text and len(record) == 15
    assert "**Space F lost both** after 178 and 201 T. The two grids agree" in text
    assert "So I followed D for 600 T. It lost one packet after 388 T on both grids" in text
    assert "the other one as well, but after 436 and 504 T on the two grids" in text
    assert "one had lost them after 178 and 201. A second one, which I followed for longer, lost them after 388" in head

    sizes, grown = record["first", "D"][0]["swings"], {name: growth(runs[-1]) for name, runs in record.items()}
    times = [b / a for x in sizes for a, b in zip(x[0], x[-1])]
    assert f"swings of the space grew** to {min(times):.0f} to {max(times):.0f} times their size within 300 T" in text
    slower = [size[0] for size in record["second", "K5"][0]["swings"][1]]
    assert max(slower[5:]) / max(slower[:5]) == max(grown["second", "K5"]) and slower[-1] < max(slower) / 1.9
    assert f"to {max(slower[5:]) / max(slower[:5]):.1f} times its largest size in the first 100 T. Then it" in text
    others = [x for name, pair in grown.items() if name[1] not in ("D", "F", "K5") for x in pair]
    assert f"On the other {len(others) // 2} cases it grew by {tables.up(100 * max(others) - 100, 0)}% at most" in text


def test_the_sentences_about_the_two_spaces_that_lose_their_packets_later():
    text, more, again = section("What happens later"), done("loaded_space_limits"), done("loaded_space_vibrations")
    near = {name: ratio(again[name]["rest"]) for name in ("K1", "K2", "K4")}
    assert f"**On D this ratio is {ratio(done()['rest', 'D']):.3f}.**" in text
    assert f"**On F it is only {ratio(done()['rest', 'F']):.2f}.**" in text
    assert f"are close to 2:1 as well, with {min(near.values()):.2f} to {max(near.values()):.2f}" in text
    assert min(abs(x - 2) for x in near.values()) > 3 * abs(ratio(done()["rest", "D"]) - 2)
    early = {name: max(size[0] for sizes in runs[0]["swings"] for size in sizes[:5])
             for (test, name), runs in done("loaded_space_long").items()}
    assert max(early[name] for name in near) < 0.7 * early["D"]
    with_other_packets = []
    for load in (0.085, 0.120):
        slow = [z.real for z in Loaded(first.space("D"), 40).rest(load * first.SPACES["D"][0] ** 3).slow]
        with_other_packets.append(f"{slow[1] / slow[0]:.2f}")
    assert "it is {} or {}. Then".format(*with_other_packets) in text

    controls = {name[1:4]: x for name, x in more.items() if name[0] == "later" and name[4] == "300"}
    assert set(controls) == {("D", "1.5", "0.085"), ("D", "1.5", "0.12"),
                             *(("F", mass, "0.127") for mass in ("1.45", "1.47", "1.49", "1.52"))}
    assert all(x["why"] == ["held", "held"] for x in controls.values())
    for space, sentence in (("D", "the slower swing grew by {}% at most within 300 T"),
                            ("F", "for 300 T, and the slower swing grew by {}% at most")):
        most = max(x for name, run in controls.items() if name[0] == space for x in growth(run))
        assert sentence.format(tables.up(100 * most - 100, 0)) in text
    taken = more["trace", "F"]["vibration_from_0.5_T"]                                     # ten samples in each T
    twice = min(range(195, 290), key=lambda i: taken[i]) + 5                             # the end of the second round
    assert f"up to {100 * max(taken):.0f}% of the action and gives it back, about every {twice / 20:.0f} T" in text


def test_the_exploratory_sentences():
    text, more = section("More exploratory runs"), done("loaded_space_limits")
    split = {name: more["split", name] for name in first.SPACES}
    old, change = [x["action"] for x in split["old"]], {key: [] for key in ("action", "energy")}
    assert f"between {min(old):.3f} and {max(old):.3f} b³" in text and [x["part"] for x in split["A"]][::4] == [0, 1]
    for key, out in change.items():
        out += [100 * abs(x[key] / split[name][2][key] - 1) for name in split for x in split[name]]
    circle = max(100 * abs(x["circle"]) for some in split.values() for x in some)
    assert (f"the action differs by up to {max(change['action']):.0f}%, but the energy of the packet only by "
            f"{tables.up(max(change['energy']), 1)}%, and the circle by {circle:.0f}%") in text
    alone = {name: more["potential", name]["alone"][1] for name in first.NEW}
    assert f"λ = −ω² = −{-alone['D']:.5f} on D and −{-alone['E']:.5f} on E" in text and max(alone.values()) < 0


def test_the_sentences_about_the_limits_and_the_table_after_them():
    text, rest = section("Limits"), done()
    ratios = {kept: [tables.cases()[f"second | {name}"]["ratio"] for name in second.SPACES
                     if (name in second.LOSE) != kept] for kept in (True, False)}
    assert max(ratios[True]) < 37 and min(ratios[False]) > 150 and "no case with S between 37 and 150" in text
    stayed = [rest["rest", name] for name in first.SPACES if name != "E"]
    stayed += [x["rest"] for name, x in done("loaded_space_vibrations").items() if name not in second.LOSE]
    slow = [100 / periods(x)[0] for x in stayed]
    assert f"100 T are {min(slow):.0f} to {max(slow):.0f} periods of the slower swing" in text
    loads = [second.REST[name][2] for name in second.SPACES if name not in second.LOSE]
    row, = [line for line in REPORT.splitlines() if line.startswith("| Largest packet that stays for 100 T |")]
    assert f"0.00005 b³ (exploratory) | **{max(loads):.3f} b³** |" in row
    assert "0.00005" in (DOCS / "vortex_packet.md").read_text()


def test_readme_changelog_and_the_older_reports():
    head = "[When does a closed space keep its wave packet?](docs/loaded_space.md)"
    paragraph, entry = words(README.split(head)[1].split("\n## ")[0]), words(CHANGES.split("(docs/loaded_space.md)")[1]
                                                                            .split("\n- ")[0])
    row, = [line for line in README.splitlines() if line.startswith("| A closed space keeps a wave packet |")]
    record, again = done(), done("loaded_space_vibrations")
    loads = [second.REST[name][2] for name in second.SPACES if name not in second.LOSE]
    assert f"Nine kept packets of {min(loads):.3f} to {max(loads):.3f} b³ for 100 exchange times" in paragraph
    assert f"Nine kept packets of up to {max(loads):.3f} b³ for 100 exchange times" in entry
    assert f"`{min(loads):.3f}` to `{max(loads):.3f} b³`" in row and "0.00005 b³ was the largest packet" in paragraph
    usual = [first.REST[name][2] for name in first.SPACES if name != "E"]
    assert f"kept `{min(usual):.3f}` to `{max(usual):.3f} b³` for 100 exchange times" in row
    assert f"after `{record['run', 'E', 'matched'][0]['end'][-1]:.1f}`" in row and "two of six gates failed" in row
    ends = [x["end"][-1] for name in second.LOSE for x in again[name]["packets"]]
    assert f"after `{min(ends):.1f}` to `{max(ends):.1f}`" in row
    full = [min(x["full"] for name in names for x in again[name]["packets"])
            for names in (second.KEEP, second.KEEP_IN_RESONANCE)]
    assert f"at least `{tables.down(full[0], 3)}`" in row and f"down to `{tables.down(full[1], 3)}`" in row
    late = [x["end"] for x in (done("loaded_space_long")["first", "F"][0],
                               done("loaded_space_limits")["later", "D", "1.5", "0.106", "600", "0"])]
    (a, b), (c, d) = [[f"{t:.0f}" for t in sorted(x)] for x in late]
    assert f"after `{a}` and `{b}`, and another one after `{c}` and more than `{int(d) // 10 * 10}`" in row
    assert "14 still have them after 300 exchange times" in row and f"the first one after {a}." in entry
    assert f"after {a} and {b} exchange times, and another one after {c} and more" in paragraph
    for name in ("kept_action", "vortex_packet", "vortex_shapes"):
        assert "(loaded_space.md)" in (DOCS / f"{name}.md").read_text(), name
    assert f"[hold {first.REST['old'][2]:.3f} b³](loaded_space.md) for" in (DOCS / "vortex_packet.md").read_text()


def test_the_figure_is_drawn_from_the_archives(tmp_path):
    """Words and numbers of the picture. The coordinates depend a little on the version of the library"""
    tables.plot(tmp_path / "again.svg")
    now, then = ((path / name).read_text() for path, name in ((tmp_path, "again.svg"), (DOCS, "loaded_space.svg")))
    assert re.findall(r">([^<>]*\w[^<>]*)</text>", now) == re.findall(r">([^<>]*\w[^<>]*)</text>", then)
    assert "loaded_space.svg" in REPORT and all(name in then for name in second.SPACES)
