"""The registered test of the kept action: what its judge accepts, and the numbers in the protocol and the report."""

import copy
import functools
import json
import math
import re
from pathlib import Path

import numpy as np
import pytest

from experiments.closure_ledger import kept_action_limits_probe as limits
from experiments.closure_ledger import kept_action_probe as probe
from geometrodynamics.bulk.smooth_neck import GRAVITY, static_neck
from geometrodynamics.waves.flux_exchange import MovingNeck
from geometrodynamics.waves.free_volume import FreeVolume

DOCS = Path(__file__).resolve().parents[1] / "docs"
PROTOCOL, REPORT = (DOCS / "kept_action_prereg.md").read_text(), (DOCS / "kept_action.md").read_text()
A, B, C = map(probe.label, probe.NECKS)
D, E = map(probe.label, probe.BREATHING)
KEPT = "THE_NECK_KEEPS_THE_ACTION_IN_A_BALANCED_VOLUME_THAT_IS_FREE_TO_GROW_IN_THIS_MODEL"
README_ROW, = [line for line in (DOCS.parent / "README.md").read_text().splitlines()
               if line.startswith("| The neck keeps the action of a wave without an outside agent |")]
RAISED = str.maketrans("⁰¹²³⁴⁵⁶⁷⁸⁹⁻", "0123456789-")


@functools.lru_cache(None)
def design(neck):
    return probe.design(*neck)


def numbers(text):
    return [float(x) for x in re.findall(r"-?\d+\.?\d*", text.replace("−", "-"))]


def powers(text):
    """Numbers such as 10⁻⁶ and −1.6·10⁻⁶"""
    found = re.findall(r"(?:(-?[\d.]+)·)?10([⁻⁰¹²³⁴⁵⁶⁷⁸⁹]+)", text.replace("−", "-"))
    return [float(x or 1) * 10.0 ** int(n.translate(RAISED)) for x, n in found]


@functools.lru_cache(None)
def archives(name):
    """All archived runs of a probe, in the order of time"""
    return [json.loads(p.read_text()) for p in sorted((probe.HERE / "runs").glob(f"*_{name}_probe/probe.json"))]


def archive(name="kept_action"):
    """The registered run, which is the first one, or the latest exploratory one"""
    return archives(name)[0 if name == "kept_action" else -1]


def done(run=None):
    return {tuple(name.split(" | ")): copy.deepcopy(x) for name, x in (run or archive())["done"].items()}


def failed(record):
    result = probe.judge(record)
    return result["verdict_class"], [t["name"].split("_")[0] for t in result["tests"] if not t["pass"]]


# ---- the judge -------------------------------------------------------------------------------------------------------

def test_the_registered_run_passes_and_so_does_the_one_with_the_stricter_code(about):
    assert [run["timestamp_utc"][:13] for run in archives("kept_action")] == ["2026-12-25T08", "2026-12-25T21"]
    for run in archives("kept_action"):
        again = json.loads(json.dumps(probe.judge(done(run))))
        assert again == about({name: run[name] for name in again})
        assert run["verdict_class"] == KEPT and not run["failed_predictions"] and all(t["pass"] for t in run["tests"])
        assert [t["name"][:2] for t in run["tests"]] == [f"G{i}" for i in range(1, 5)] + [f"P{i}" for i in range(1, 9)]


def test_both_runs_have_the_same_numbers():
    then, now = map(done, archives("kept_action"))
    assert list(then) == list(now)
    for name, x in now.items():
        if name[0] in probe.ENDS:
            assert set(x) - set(then[name]) == {"arrived", "detector_at_the_start", "detector_above_half"}
            assert x["arrived"] and not x["opened"]
            x = {entry: x[entry] for entry in then[name]}
        assert x == then[name], name


def test_the_code_still_gives_the_archived_numbers():
    then, neck = done(), probe.NECKS[2]
    for name, value in then["design", C].items():
        if not isinstance(value, dict):
            assert probe.design(*neck)[name] == pytest.approx(value, rel=1e-5), name
    for place, options in ((("large", C, "90"), {}), (("speed", C, "1.0"), {"slowness": 1.0})):
        action = probe.LARGE if place[0] == "large" else probe.TINY
        now = probe.passage(*neck, action, probe.PHASES["90"] if place[0] == "large" else 0.0, **options)
        for name in ("least_kept", "mean_kept", "least_detector", "duration", "speed_at_the_start"):
            assert now[name] == pytest.approx(then[place][name], rel=1e-4), name
        assert now["radius"] == pytest.approx(then[place]["radius"], abs=1e-3)              # at the steps of the solver


@pytest.mark.parametrize("lacks", [("small", A, "90"), ("speed", C, "0.5"), ("breathing", E, "0"), ("finer", "modes")])
def test_a_partial_run_gets_no_verdict(lacks):
    record = done()
    del record[lacks]
    result = probe.judge(record)
    assert result["verdict_class"] == "PARTIAL_RUN_WITHOUT_A_VERDICT" and not result["tests"]
    assert result["not_as_registered"] == [" ".join(lacks)]


SMALL, LARGE, NAN = ("small", A, "0"), ("large", B, "90"), math.nan


@pytest.mark.parametrize("place, size", [
    (("small", A, "90"), 1.99), (("turn", C), 1.3), (("next", B), 2.0), (("speed", A, "1.0"), NAN),
    (("finer", "mesh"), 1.0), (("mass", B, "heavier"), None), (LARGE, None)])
def test_a_passage_that_stops_early_leaves_it_unresolved(place, size):
    record = done()
    if size is None:
        record[place] = {"opened": False, "arrived": False, "radius": [1.0, 1.0]}
    else:
        record[place]["at_the_end"][1] = size
    result = probe.judge(record)
    assert result["verdict_class"] == "UNRESOLVED_PASSAGE_STOPPED_EARLY" and not result["tests"]
    assert result["stopped_early"] == [" ".join(place)]


GATE = [
    ("G1", ("same", B), None, 1.1e-6), ("G1", ("same", A), None, NAN), ("G2", ("finer", "mesh"), "mean_kept", 0.9143),
    ("G2", ("finer", "accuracy"), "mean_kept", NAN), ("G2", ("finer", "modes"), "mean_kept", None),
    ("G3", SMALL, "einstein", dict(circle=0, sphere=0, momentum=0.0201, energy=0)),
    ("G3", LARGE, "einstein", dict(circle=NAN, sphere=0, momentum=0, energy=0)),
    ("G4", ("turn", C), "constraint", 1.1e-4), ("G4", ("speed", A, "2.0"), "constraint", 1.0),
    ("G4", ("large", A, "0"), "constraint", NAN), ("G4", ("turn", A), "constraint", NAN),              # last and first
    ("G4", ("next", B), "constraint", math.inf), ("G4", SMALL, "constraint", None)]
PREDICTION = [
    ("P1", ("breathing", D, "0"), "most_in_the_breathing", 0.49), ("P1", ("breathing", E, "90"), "first_back", 1.51),
    ("P1", ("breathing", D, "90"), "half_back", None), ("P1", ("breathing", E, "0"), "half_back", 12.1),
    ("P2", SMALL, "least_kept", 0.9799), ("P2", ("small", C, "90"), "least_detector", 0.8999),
    ("P2", ("held", B), "once", 0.9499), ("P2", ("held", C), "twice", 0.0501), ("P2", SMALL, "least_kept", NAN),
    ("P3", LARGE, "least_kept", 0.8499), ("P4", ("mass", C, "heavier"), "least_kept", 0.9499),
    ("P5", ("speed", B, "1.0"), "mean_kept", 0.7122), ("P5", ("speed", C, "0.5"), "mean_kept", 0.3134),
    ("P5", ("speed", A, "2.0"), "mean_kept", NAN), ("P6", ("turn", A), "least_kept", 0.8999),
    ("P6", ("turn", B), "at_the_end", [0, 1, 0, 0, 0.8999, 0]), ("P7", ("next", A), "time_above_half", 14.9),
    ("P7", ("next", B), "at_the_end", [0, 3.5, 0.1001, 0, 0, 0.95]),
    ("P7", ("next", C), "at_the_end", [0, 3.5, 0, 0, 0, 0.8999]),
    ("P8", LARGE, "radius", [0.9499, 1.0]), ("P8", SMALL, "radius", [1.0, 1.0501]), ("P8", SMALL, "radius", [NAN, 1.0])]


@pytest.mark.parametrize("name, place, entry, value", GATE + PREDICTION)
def test_every_gate_and_every_prediction_can_fail(name, place, entry, value):
    record = done()
    if entry is None:
        record[place] = value
    else:
        record[place][entry] = value
    verdict = "UNRESOLVED_GATE_FAILURE" if name[0] == "G" else "REGISTERED_PREDICTION_FAILED"
    assert failed(record) == (verdict, [name])


@pytest.mark.parametrize("place, names", [
    (("small", C, "0"), ["P2", "P8"]), (("large", B, "0"), ["P3", "P8"]), (("large", A, "0"), ["G2", "P3", "P8"]),
    (("mass", A, "lighter"), ["P4"]), (("speed", B, "2.0"), ["P5"]), (("turn", C), ["P6"]), (("next", A), ["P7"]),
    (("breathing", D, "0"), ["P1"]), (("held", A), ["P2"]), (("finer", "mesh"), ["G2"])])
def test_a_neck_that_opens_fails_the_predictions_about_this_run(place, names):
    record = done()
    record[place] = {} if place[0] == "held" else {
        "opened": True, **({} if place[0] == "breathing" else {"radius": record[place]["radius"]})}
    assert failed(record) == ("UNRESOLVED_GATE_FAILURE" if "G2" in names else "REGISTERED_PREDICTION_FAILED", names)


def test_the_longest_time_has_no_break():
    times = np.linspace(0, 20, 401)
    assert probe.longest(times, (times < 1) | (times > 18.2)) == pytest.approx(1.75)              # and not 20
    assert probe.longest(times, times > 5) == pytest.approx(14.95) and probe.longest(times, times >= 0) == 20
    assert probe.longest(times, times < 0) == 0 == probe.longest(times, times == 3)


def test_a_passage_neither_bridges_a_break_nor_skips_what_is_no_number(monkeypatch):
    shares, total = FreeVolume.shares, FreeVolume.total

    def two_bursts(self, state, modes=None):
        x = shares(self, state, modes)
        x.kept = x.detector = float(state[-2] < 1.1 or state[-2] > 1.9) * probe.LARGE
        return x
    monkeypatch.setattr(FreeVolume, "shares", two_bursts)
    monkeypatch.setattr(FreeVolume, "total", lambda self, y: NAN if 1.4 < y[-2] < 1.6 else total(self, y))
    x = probe.passage(*probe.NECKS[2], probe.LARGE)
    assert 0.05 < x["time_above_half"] / x["duration"] < 0.3 and x["detector_above_half"] == x["time_above_half"]
    assert x["arrived"] and math.isnan(x["constraint"]) and math.isfinite(x["energy"][1])


def test_without_arrival_there_are_no_shares(monkeypatch):
    follow, neck = FreeVolume.follow, probe.NECKS[2]
    monkeypatch.setattr(FreeVolume, "follow", lambda self, y, until, *more: follow(self, y, min(until, 5.0), *more))
    for x in (probe.passage(*neck, probe.LARGE), probe.passage(*neck, probe.MIDDLE, turn=probe.TURN),
              limits.brief(*neck, probe.LARGE, alone=True), limits.one_size(*neck, 0.1, 0.0, 0.9),
              limits.other(*neck, 0.1, part=0.1), limits.other(*neck, 0.1, inwards=True)):
        assert (x["opened"], x["arrived"]) == (False, False) and not {"least_kept", "mean_kept", "at_the_end"} & set(x)


# ---- the protocol ----------------------------------------------------------------------------------------------------

def test_the_protocol_names_the_necks_of_the_probe():
    text = " ".join(PROTOCOL.split())
    rows = [[numbers(x) for x in line.split("|")[2:-1]] for line in PROTOCOL.splitlines()
            if re.match(r"\| [ABC] \|", line)]
    assert len(rows) == 3
    for ((b,), (flux,), (mass,), (size,), (trips,), slowness, shares), neck in zip(rows, probe.NECKS):
        x = design(neck)
        assert (b, flux) == neck
        assert (mass, size) == (round(x["mass"], 4), round(x["crossing"], 3))
        assert trips == round(x["exchange_time"] / x["round_trip"], 1)
        expected = [x["slowness_for_b3"] / math.sqrt(J) for J in (probe.SMALL, probe.MIDDLE, probe.LARGE)]
        assert slowness == pytest.approx(expected, abs=5.1e-3)
        assert shares == pytest.approx([1 - math.exp(-n) for n in expected], abs=5.1e-4)
    assert "it already contains {:.0f}, {:.0f} and {:.0f}% of the detector".format(
        *(100 * design(neck)["detector_in_the_packet"] for neck in probe.NECKS)) in text
    assert "at a = {:.2f}, {:.2f} and {:.2f}. If".format(*(design(n)["next_crossing"] for n in probe.NECKS)) in text
    waves = [w / (2 * i + 1.5) - 1 for n in probe.NECKS for x in design(n)["waves_times_size"].values()
             for i, w in enumerate(x)]
    assert 0 < min(waves) and max(waves) == pytest.approx(0.02, abs=1e-3) and "at every size, within 2%." in text
    (b, flux), (wide, other) = probe.BREATHING
    assert f"D with b = {b} and q²/b⁴ = {flux}, and E with b = {wide} and q²/b⁴ = {other}." in text
    necks = [MovingNeck(*neck, waves=24, swings=8, forms=20) for neck in probe.BREATHING]
    assert max(abs(math.sqrt(s.swing[0]) / (2 * s.frequency) - 1) for s in necks) < 3e-4 and "within 0.03%" in text


def test_the_protocol_has_the_limits_of_the_probe():
    text, limit = " ".join(PROTOCOL.split()), probe.LIMITS
    gates = {x[:2]: x for x in text.split("## Gates")[1].split("## Predictions")[0].split("- **")[1:]}
    rows = [line.split("|")[1:3] for line in PROTOCOL.split("## Predictions")[1].splitlines() if line[:1] == "|"]
    told = {(name.strip() or "control"): numbers(x.replace("1 − e", "")) for name, x in rows[2:]}
    assert powers(gates["G1"]) == [limit["G1"]] and f"by less than {limit['G2']}:" in gates["G2"]
    assert f"within {100 * limit['G3']:.0f}%." in gates["G3"] and powers(gates["G4"]) == [limit["G4"]]
    assert told["P1"] == [probe.SMALL, 14, 20, 20, limit["P1_first"], 50, limit["P1_half"]]
    assert "at least half of the energy wJ" in text and limit["P1_breathing"] == 0.5
    assert told["P2"] == [probe.SMALL, limit["P2"], limit["P2_detector"]]
    assert told["control"] == [probe.TINY, *limit["P2_held"], 2]
    assert told["P3"] == [limit["P3"]] and "| P3 | J = b³:" in text and probe.LARGE == 1
    assert told["P4"] == [10, probe.MIDDLE, limit["P4"]]
    assert sorted(probe.OTHER_MASSES.values()) == pytest.approx([0.9 * probe.LIGHTER, 1.1 * probe.LIGHTER])
    shares = [round(1 - math.exp(-n), 3) for n in probe.SLOWNESS]
    assert told["P5"] == [probe.TINY, *probe.SLOWNESS, *shares, limit["P5"]]
    assert told["P6"] == [probe.MIDDLE, 4, probe.TURN, probe.TURN, limit["P6"], probe.ABOVE, 1, limit["P6_back"]]
    assert told["P7"] == [probe.MIDDLE, probe.FAR, limit["P7_time"], limit["P7_left"], limit["P7_next"]]
    assert told["P8"] == [2, 3, 100 * limit["P8"]] and len(told) == 9
    assert f"from a = {probe.WINDOW[0]} to the end of the run at a = {probe.WINDOW[1]:.0f}, unless" in text
    assert f"is {probe.LIGHTER} times the one that the last test would have tuned" in text


def test_how_well_the_volume_has_to_be_balanced():
    part = " ".join(PROTOCOL.split("**That an empty volume is balanced.**")[1].split("\n- **")[0].split())
    bounds, faster = [], []
    for neck in probe.NECKS:
        x, s = design(neck), FreeVolume(*neck, detuned=probe.LIGHTER)
        most = (x["speed_for_slowness_1"] / 4) ** 2                               # square of the speed for slowness 4
        packet = GRAVITY * s.frequency * probe.SMALL * neck[0] ** 3 / (4 * x["crossing"] ** 2)
        missing = 6 / GRAVITY * s.neck["outer"] ** 4 / 4                          # density times volume of a small ball
        bounds += [-packet, most - packet]
        faster.append(math.sqrt(GRAVITY * missing / (4 * x["crossing"] ** 2) / most))
    assert powers(part) == pytest.approx(bounds, rel=0.05)
    assert "that are about {:.0f}, {:.0f} and {:.0f} times too high for Γ = 4".format(*faster) in part


# ---- the report ------------------------------------------------------------------------------------------------------

def text(title=None):
    """A section of the report, or its beginning, without line breaks"""
    part = REPORT.split("\n## ")[0] if title is None else REPORT.split(f"\n## {title}\n")[1].split("\n## ")[0]
    return " ".join(part.split())


def cells(start, columns=3):
    """The numbers in a row of the report. The last ``columns`` belong to the necks."""
    line, = [x for x in REPORT.splitlines() if x.startswith(f"| {start}")]
    return [numbers(cell) for cell in line.split("|")[2:-1]][-columns:]


def runs(kind, *names):
    """The archived runs of this kind, for each of the necks A, B and C"""
    return [[archive()["done"][" | ".join((kind, neck, *x))] for x in ([(n,) for n in names] or [()])]
            for neck in (A, B, C)]


def got(kind, name, *names):
    return [[x[name] for x in row] for row in runs(kind, *names)]


def at_the_end(kind, column):
    return [[x["at_the_end"][column]] for x, in runs(kind)]


def close(start, values, slack=5.1e-4):
    for found, value in zip(cells(start, len(values)), values):
        assert found == pytest.approx(value, abs=slack), start


def test_the_table_of_the_registered_run():
    phases, limit = tuple(probe.PHASES), probe.LIMITS
    close("b and q²/b⁴, chosen", probe.NECKS, 1e-12)
    close("Size a at which", got("design", "crossing"))
    close("Exchange time T", [[x["exchange_time"] / x["round_trip"]] for x, in runs("design")], 0.051)
    close("**P2.**", got("small", "least_kept", *phases))
    close("— least share of the detector", got("small", "least_detector", *phases))
    close("— volume held: detector after T ", got("held", "once"))
    close("— volume held: detector after 2T", got("held", "twice"))
    close("**P3.**", got("large", "least_kept", *phases))
    close("**P4.**", got("mass", "least_kept", *probe.OTHER_MASSES))
    for start, n in zip(("**P5.**", "— Γ = 1,", "— Γ = 0.5,"), probe.SLOWNESS):
        close(start, got("speed", "mean_kept", str(n)))
        assert cells(start, 4)[0] == [limit["P5"]]
        line, = [x for x in REPORT.splitlines() if x.startswith(f"| {start}")]
        assert f"expected {1 - math.exp(-n):.3f} |" in line
    close("**P6.**", got("turn", "least_kept"))
    close("— first wave, when a is 1", at_the_end("turn", 4))
    close("**P7.**", got("next", "time_above_half"), 0.051)
    close("— kept at a = 3.5", at_the_end("next", 2))
    close("— second wave at a = 3.5", at_the_end("next", 5))
    radii = [[r for kind in ("small", "large") for x in got(kind, "radius", *phases)[i] for r in x] for i in range(3)]
    close("**P8.**", [[100 * min(x) - 100, 100 * max(x) - 100] for x in radii], 0.051)
    for start, name in (
            ("**P2.**", "P2"), ("— least share of the detector", "P2_detector"), ("**P3.**", "P3"), ("**P4.**", "P4"),
            ("**P6.**", "P6"), ("— first wave, when", "P6_back"), ("**P7.**", "P7_time"),
            ("— kept at a = 3.5", "P7_left"), ("— second wave at a = 3.5", "P7_next")):
        assert cells(start, 4)[0] == [limit[name]], start
    held = [cells(f"— volume held: detector after {x}", 4)[0] for x in ("T ", "2T")]
    assert held == [[x] for x in limit["P2_held"]] and cells("**P8.**", 4)[0] == [100 * limit["P8"]]


def test_the_table_of_the_second_swing():
    both = [[archive()["done"][f"breathing | {neck} | {phase}"] for phase in probe.PHASES] for neck in (D, E)]
    line, = [line for line in REPORT.split("**P1, the second swing.**")[1].splitlines() if line[:9] == "| b and q"]
    assert [tuple(numbers(cell)) for cell in line.split("|")[3:5]] == list(probe.BREATHING)
    for start, name in (("Largest energy of", "most_in_the_breathing"), ("Waves first below", "empty_after"),
                        ("Back above 20%", "first_back"), ("Back above 50%", "half_back")):
        for found, neck in zip(cells(start, 2), both):
            assert found == pytest.approx([run[name] for run in neck], abs=5.1e-3), start
    limit = probe.LIMITS
    assert [cells(start, 3)[0] for start in ("Largest energy of", "Back above 20%", "Back above 50%")] == [
        [limit["P1_breathing"]], [limit["P1_first"]], [limit["P1_half"]]]
    assert max(run["first_back"] for neck in both for run in neck) < 1
    assert "has a fifth of the action back in less than one exchange time." in text()


def test_the_headline_names_the_start_and_what_is_measured():
    head, phases = text(), tuple(probe.PHASES)
    entries = "least_kept", "least_detector"
    small, large = ([got(kind, x, *phases) for x in entries] for kind in ("small", "large"))
    small_wave, large_wave = ([alone(size, x) for x in entries] for size in (probe.SMALL, probe.LARGE))
    for start, shares in (("**Registered:**", small), ("*Exploratory:*", small_wave)):
        assert cells(start, 2) == [list(low([min(x) for x in rows])) for rows in shares]

    def least(shares):
        parts = [math.floor(100 * min(x)) for x in shares]
        return f"{min(parts)} to {max(parts)}%"
    assert (f"at least {least(large[0])} is kept from the registered start, and {least(large_wave[0])} from the wave "
            "alone.") in head
    first = [100 * x for kind in ("small", "large") for row in later_run(kind, "detector_at_the_start", *phases)
             for x in row]
    assert f"the detector alone already has {min(first):.0f} to {max(first):.0f}% of the action" in head
    assert math.floor(1000 * min(map(min, small[0]))) == 994
    for start, wave in (("0.1 b³: at least 99.4%", small_wave), (f"At least {least(large[0])}", large_wave)):
        assert (f"| {start} kept from the common swing. From the wave alone {least(wave[0])}, and {least(wave[1])} in "
                "the detector alone (exploratory) |") in REPORT


def test_the_sentences_about_the_registered_run():
    head, how = text(), text("How it works")
    masses = min(map(min, got("mass", "least_kept", *probe.OTHER_MASSES)))
    wave = [x["least_kept"] for m in probe.OTHER_MASSES.values()
            for x in explored("other_masses", probe.MIDDLE, m)]
    assert (f"still leaves at least {math.floor(100 * masses)}% of 0.3 b³ on the neck from the registered start, and "
            f"at least {math.floor(100 * min(wave))}% from the wave alone (exploratory)") in head
    start = [100 * x for x, in later_run("small", "detector_at_the_start", "0")]
    more = 100 * max(x for row in later_run("mass", "detector_at_the_start", *probe.OTHER_MASSES) for x in row)
    assert "starts with {:.0f}, {:.0f} and {:.0f}% of the action for the phase 0, and".format(*start) in how
    assert f"with up to {more:.0f}% for the larger mass of P4" in how
    off = max(abs(x[0] - 1 + math.exp(-n)) for n in probe.SLOWNESS for x in got("speed", "mean_kept", str(n)))
    assert 0.026 < off < 0.027 and "Landau and Zener within 0.027" in head
    back = [100 * x[0] for x in at_the_end("turn", 4)]
    assert f"the wave gets {min(back):.0f} to {max(back):.0f}% back" in head
    held = [x[0] for x in got("next", "time_above_half")]
    assert f"for {min(held):.0f} to {max(held):.0f} exchange times, and so does the detector alone." in head
    detector = [x for x, in later_run("next", "detector_above_half")]
    assert (min(held) // 1, round(max(held))) == (min(detector) // 1, round(max(detector)))
    assert "more than half of the action for {:.1f}, {:.1f} and {:.1f} T, without".format(*detector) in text("The test")
    assert f"for {min(held):.0f} to {max(held):.0f} T (0.3 b³), until the next wave comes" in REPORT
    later = [x[0] for x in got("design", "next_crossing")]
    assert np.mean(later) == pytest.approx(2.8, abs=0.05) and "about 2.8 times as large as at the start" in head
    every = [x for name, x in archive()["done"].items() if name.split(" | ")[0] in ("small", "large")]
    speeds = [100 * x["speed_at_the_start"] for x in every]
    assert f"this is {min(speeds):.1f} to {max(speeds):.1f}% of the speed of light" in how
    lost = [100 * (1 - x["energy"][1] / x["energy"][0]) for x in every]
    assert f"lose {min(lost):.0f} to {max(lost):.0f}% of their energy" in how
    first = [x["detector"]["1.0"] for x, in runs("design")]
    assert f"above the detector's {min(first):.2f} to {max(first):.2f}." in how
    assert "agree at a = {:.2f}, {:.2f} and {:.2f}.".format(*(x[0] for x in got("design", "crossing"))) in how


def test_the_sentences_about_the_gates():
    tests, told = {t["name"][:2]: t["value"] for t in archive()["tests"]}, text("The test")
    assert 6e-8 < max(tests["G1"]) < 7e-8 and "within 7·10⁻⁸" in told
    change = tests["G2"]
    assert change["accuracy"] < 1e-7 and f"a finer mesh by {change['mesh']:.5f}, and twice the modes by" in told
    assert f"twice the modes by {change['modes']:.4f}" in told
    assert 0.008 < max(x for row in tests["G3"] for x in row) < 0.009 and "hold within 0.9%" in told
    assert 3e-5 < tests["G4"] < 4e-5
    assert "within 4·10⁻⁵ wJ" in told and "within 4·10⁻⁵ wJ" in text("How it works")


def low(values):
    """Three digits, rounded down, for "at least" """
    return np.floor(1000 * np.asarray(values) + 1e-9) / 1000


def later_run(kind, name, *names):
    """Numbers that only the run with the stricter code has"""
    record = archives("kept_action")[-1]["done"]
    return [[record[" | ".join((kind, neck, *x))][name] for x in ([(n,) for n in names] or [()])] for neck in (A, B, C)]


def alone(size, name):
    """Exploratory numbers of the runs that start with the wave alone, for each neck and phase"""
    return [list(row) for row in zip(*([x[name] for x in explored("alone", size, phase)] for phase in probe.PHASES))]


def explored(question, *parts):
    """The exploratory numbers for A, B and C"""
    run = {**archive("kept_action_limits"), **archive("kept_action_start")}[question]
    return [run[" ".join(str(x) for x in (*neck, *parts))] for neck in probe.NECKS]


def test_the_table_of_packet_sizes():
    phases = tuple(probe.PHASES)
    known = {probe.SMALL: got("small", "least_kept", *phases), probe.LARGE: got("large", "least_kept", *phases)}
    sizes, *rows = [line.split("|")[1:-1] for line in text_lines("**Size of the packet.**") if "---" not in line]
    assert numbers("|".join(sizes[1:])) == sorted({*known, *limits.SIZES})
    for i, row in enumerate(rows):
        for size, cell in zip(numbers("|".join(sizes[1:])), row[1:]):
            value = [explored("sizes", size, x)[i].get("least_kept") for x in phases] if size in limits.SIZES else (
                known[size][i])
            if cell.strip() == "opens":
                assert value == [None, None]
            else:
                assert numbers(cell) == pytest.approx(value, abs=5.1e-4), (row[0], size)
    assert len(rows) == 3


def text_lines(start):
    """The table that follows this heading"""
    lines = REPORT.split(start)[1].splitlines()
    first = next(i for i, x in enumerate(lines) if x[:1] == "|")
    return lines[first:next(i for i in range(first, len(lines)) if lines[i][:1] != "|")]


def test_the_table_of_the_balance():
    _, *rows = [line.split("|")[2:-1] for line in text_lines("**The balance.**") if "---" not in line]
    for i, row in enumerate(rows):
        value = [explored("unbalanced", x)[i]["mean_kept"] for x in limits.PARTS]
        assert [numbers(x)[0] for x in row] == pytest.approx(got("small", "mean_kept", "0")[i] + value, abs=5.1e-4)
    assert len(rows) == 3 and limits.PARTS == (0.001, 0.01, 0.1, 1.0)
    lost = [1 - explored("unbalanced", x)[i]["mean_kept"] for x, i in ((0.01, 0), (0.1, 2))]
    assert lost == pytest.approx([1 / 4, 1 / 3], abs=0.02)
    assert "On neck A 1% already costs a quarter of the action, and on neck C 10% costs a third." in text("Limits")
    assert powers(text("Limits"))[:2] == powers(PROTOCOL.split("**That an empty volume is balanced.**")[1])[:2]


def test_the_other_exploratory_numbers():
    told, phases = text("Limits"), tuple(probe.PHASES)

    def list_of(values, digits=3):
        return "{}, {} and {}".format(*(f"{x:.{digits}f}" for x in values))

    def least(question, *parts):
        return [x["least_kept"] for x in explored(question, *parts)]

    assert f"the least share kept of b³ is {list_of(least('strengths', 0.7))}." in told
    assert f"With twice the strength, 2.8, it is {list_of(least('strengths', 2.8))}." in told
    assert f"keeps at least {list_of(low(least('shrinking')))} of 0.3 b³" in told
    later = explored("later")
    assert f"for {list_of([x['time_above_half'] for x in later], 1)} T, and then" in told
    assert f"second wave gets {list_of([x['at_the_end'][5] for x in later])}." in told
    assert f"first wave gets {list_of([x['at_the_end'][4] for x in explored('falling_back')])} back" in told
    assert f"at least {list_of(low(least('stretched')))} of b³ is kept" in told
    swings = archive("kept_action_limits")["swings"]
    longest = max(x.get("longest_time_of_the_waves_below_a_fifth", 0) for x in swings.values())
    assert f"below a fifth was {longest:.1f} T" in told and f"it took at most {longest:.1f}." in text()
    opened = {tuple(numbers(name)[:2]) for name, x in swings.items() if x["opened"]}
    assert opened == {(b, J) for b in (0.15, 0.18) for J in (0.3, 1.0)} and len(swings) == 24
    slow = [[x["slowness_for_b3"] for name, x in archive("kept_action_limits")["necks"].items()
             if numbers(name)[0] == b] for b in limits.RADII]
    assert f"goes from {min(slow[0]):.1f} to {max(slow[-1]):.1f} when b goes from 0.04 to 0.2" in told
    assert np.all(np.diff(slow, axis=0) > 0) and np.shape(slow) == (5, 3)


def test_every_exploratory_run_arrived_or_opened():
    """Except for the necks with a second swing, which have no size to arrive at"""
    for name, count, opened in (("kept_action_limits", 105, {"sizes"}), ("kept_action_start", 33, set())):
        found = [(question, x) for question, rows in archive(name).items() if isinstance(rows, dict)
                 for x in rows.values() if "arrived" in x]
        assert len(found) == count and all(x["arrived"] != x["opened"] for _, x in found)
        assert {question for question, x in found if x["opened"]} == opened
        assert all(math.isfinite(x["constraint"]) and x["constraint"] < 1e-4 for _, x in found if "constraint" in x)


def test_the_tables_of_the_wave_alone_and_of_other_masses():
    told, sizes = text("Limits"), (probe.SMALL, probe.MIDDLE, probe.LARGE)
    for label, name in (("Kept", "least_kept"), ("Detector alone", "least_detector")):
        for size in sizes:
            close(f"{label} | {size:.2g} |", alone(size, name))
    for i, phase in enumerate(probe.PHASES):
        part = [100 * x["kept_at_the_start"] for x in explored("alone", probe.SMALL, phase)]
        assert "{:.0f}, {:.0f} and {:.0f}%".format(*part) in told.split("from the beginning: ")[1].split(". A small")[0]
        lost = [100 - 100 * row[i] for row in alone(probe.SMALL, "least_kept")]
        assert lost == pytest.approx(part, abs=0.8)
    later = explored("alone", probe.MIDDLE, "0")
    assert "half for {:.1f}, {:.1f} and {:.1f} T".format(*(x["time_above_half"] for x in later)) in told
    assert "second wave gets {:.3f}, {:.3f} and {:.3f}.".format(*(x["at_the_end"][5] for x in later)) in told

    heads, *rows = [line.split("|")[1:-1] for line in text_lines("**Another mass.**") if "---" not in line]
    masses = [*probe.OTHER_MASSES.values(), *limits.MASSES]
    assert numbers("|".join(heads[1:])) == pytest.approx(masses) and limits.MASSES == (0.6, 0.7, 0.95)
    swing = np.array(list(zip(*got("mass", "least_kept", *probe.OTHER_MASSES)))
                     + [[x["least_kept"] for x in explored("masses", m)] for m in limits.MASSES]).T
    wave = np.array([[x["least_kept"] for x in explored("other_masses", *key)] for key in (
        *((probe.MIDDLE, m) for m in probe.OTHER_MASSES.values()), *((probe.LARGE, m) for m in limits.MASSES))]).T
    assert [row[0].strip() for row in rows] == [
        f"{neck}, {start}" for start in ("common swing", "wave alone") for neck in "ABC"]
    assert np.array([numbers("|".join(row[1:])) for row in rows]) == pytest.approx(np.vstack([swing, wave]), abs=5.1e-4)
    start = [100 * x["detector_at_the_start"] for x in explored("masses", 0.95)]
    assert f"At 0.95 the detector alone starts with {min(start):.0f} to {max(start):.0f}% of the action." in told
    tuned = [[row[0] for row in alone(probe.LARGE, "least_kept")], [min(x) for x in got("large", "least_kept", "0")]]
    least = [math.floor(100 * min(x)) for x in (*wave.T[2:4], tuned[0], wave.T[4])]
    assert "at least {:.0f}% of b³ from the common swing.".format(
        math.floor(100 * min(swing.T[2:].min(), *tuned[1]))) in REPORT
    assert "From the wave alone it is {}, {}, {} and {}% (exploratory) |".format(*least) in REPORT


def once(size, mass, phases=tuple(probe.PHASES)):
    """Balanced at one size only: the least share that A, B and C keep, for each phase"""
    return np.array([[x["least_kept"] for x in explored("one_size", size, mass, phase)] for phase in phases]).T


def test_a_balance_at_one_size():
    _, *rows = [line.split("|")[2:-1] for line in text_lines("**Balanced at one size only.**") if "---" not in line]
    head, told = text(), text("Limits")
    assert len(rows) == 6 and limits.BALANCED_ONCE == (0.8, 0.9, 0.95) and limits.LATE == (3.5, 6.0)
    for i, row in enumerate(rows):
        for cell, mass in zip(row, limits.BALANCED_ONCE):
            size = (probe.SMALL, probe.LARGE)[i // 3]
            assert numbers(cell) == pytest.approx(once(size, mass)[i % 3], abs=5.1e-4), (i, mass)
    small, large = (np.floor(100 * once(size, 0.9).min(axis=1)) for size in (probe.SMALL, probe.LARGE))
    share = f"at least {min(small):.0f} to {max(small):.0f}%"
    assert f"keeps {share} of 0.1 b³, and {min(large):.0f} to {max(large):.0f}% of b³." in told
    assert f"still keeps {share} of a small packet from the wave alone, with a mass 10% below the tuned one." in head
    late = [100 * x["kept_later"]["6.0"] for phase in probe.PHASES for x in explored("one_size", 0.1, 0.9, phase)]
    assert f"With this mass the neck still has {min(late):.0f} to {max(late):.0f}% of the 0.1 b³ at a = 6." in told
    surplus = np.array([[x["least_kept"] for x in explored("surplus", phase)] for phase in probe.PHASES]).min(axis=0)
    assert "has 3·10⁻⁵ more energy than it should" in told and limits.SURPLUS == 3e-5
    assert "keeps at least {:.3f}, {:.3f} and {:.3f} of the 0.1 b³, with the same mass.".format(*low(surplus)) in told
    constants = [x["constant"] for x in explored("one_size", 0.1, 0.9, "0")]
    assert constants == pytest.approx([0.75 * (1 + 3 * flux) * b ** 2 for b, flux in probe.NECKS])
    assert "Λ = ¾ (1 + 3q²/b⁴) b²" in told
    times = [1 / math.sqrt(4 * x / 6) for x in constants]
    assert "in the time {:.0f}, {:.0f} or {:.0f}, less than a third of one exchange time.".format(*times) in told
    assert all(x < design(neck)["exchange_time"] / 3 for x, neck in zip(times, probe.NECKS))
    assert "(exploratory)" in README_ROW and "`{:.3f}, {:.3f}, {:.3f}` of a wave with `0.1 b³`".format(
        *low(once(probe.SMALL, 0.9).min(axis=1))) in README_ROW


def test_the_estimate_for_the_clocks():
    """In empty space around a neck N^2 = 1 - r^4 / R^2, and the gap goes from R = r to r sqrt(size)."""
    r = [static_neck(*neck)["outer"] for neck in probe.NECKS]
    slower = [100 * (1 - math.sqrt((1 - x * x) / (1 - x * x / 2))) for x in r]
    assert f"by {min(slower):.0f} to {max(slower):.0f}% at a = 2" in text("Checks of the model")


def test_waves_of_odd_degree_stay_heavy():
    """With BAM's map they have an odd momentum around the circle, and the circle keeps its size."""
    least = [1 / static_neck(*neck)["circle"] for neck in probe.NECKS]
    assert "stay above {:.1f}, {:.1f} and {:.1f} on the three necks, at every size.".format(*least) in text("Next test")


def test_the_claim_in_the_readme():
    phases = tuple(probe.PHASES)
    small, large = ([min(x) for x in got(kind, "least_kept", *phases)] for kind in ("small", "large"))
    detector = [min(x) for x in got("small", "least_detector", *phases)]
    wave = [[min(x) for x in alone(probe.SMALL, name)] for name in ("least_kept", "least_detector")]
    other = [x["least_kept"] for m in probe.OTHER_MASSES.values() for x in explored("other_masses", probe.MIDDLE, m)]
    back, onwards = ([x[0] for x in at_the_end(kind, i)] for kind, i in (("turn", 4), ("next", 5)))
    masses = [x for row in got("mass", "least_kept", *probe.OTHER_MASSES) for x in row]
    firsts = [x["first_back"] for name, x in archive()["done"].items() if name.startswith("breathing")]
    for words in (
            "at least `{:.3f}, {:.3f}, {:.3f}` of the action for `J = 0.1 b³`".format(*low(small)),
            "The detector alone has at least `{:.3f}, {:.3f}, {:.3f}` of `0.1 b³`.".format(*low(detector)),
            "at least `{:.3f}, {:.3f}, {:.3f}` and `{:.3f}, {:.3f}, {:.3f}` (exploratory)".format(*low(wave).ravel()),
            f"of `0.3 b³` from this start, and at least `{math.floor(100 * min(other)) / 100}` from the wave alone",
            "at least `{:.3f}, {:.3f}, {:.3f}` for `b³`".format(*low(large)), "Landau and Zener within `0.027`",
            f"leaves at least `{math.floor(100 * min(masses)) / 100}`",
            f"after {min(firsts):.1f} to {max(firsts):.1f} exchange times", "for 21 to 29 exchange times",
            f"the next wave gets `{min(onwards):.3f}` to `{max(onwards):.3f}`",
            f"the first wave gets `{min(back):.3f}` to `{max(back):.3f}`"):
        assert words in README_ROW, words
