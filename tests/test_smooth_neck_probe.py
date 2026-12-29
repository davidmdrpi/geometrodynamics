"""The registered test of the smooth neck: what its judge accepts, and the numbers in the protocol and the report."""

import copy
import functools
import json
import math
import re
from pathlib import Path

import numpy as np
import pytest

from experiments.closure_ledger import smooth_neck_limits_probe as limits
from experiments.closure_ledger.neck_support_probe import LARGE as LAST_LARGE, NECKS as LAST, SMALL as LAST_SMALL
from experiments.closure_ledger import smooth_neck_probe as probe
from geometrodynamics.waves.flux_exchange import MovingNeck

DOCS = Path(__file__).resolve().parents[1] / "docs"
PROTOCOL, REPORT = (DOCS / "smooth_neck_prereg.md").read_text(), (DOCS / "smooth_neck.md").read_text()
A, B, C = map(probe.label, probe.NECKS)
WORKS = "THE_EXCHANGE_WORKS_ON_A_NECK_OF_GEOMETRY_ALONE_IN_THIS_MODEL"


@functools.lru_cache(None)
def archive(name="smooth_neck"):
    return json.loads(sorted((probe.HERE / "runs").glob(f"*_{name}_probe/probe.json"))[-1].read_text())


def done():
    return {tuple(name.split(" | ")): copy.deepcopy(x) for name, x in archive()["done"].items()}


def failed(record):
    result = probe.judge(record)
    return result["verdict_class"], [t["name"].split("_")[0] for t in result["tests"] if not t["pass"]]


# ---- the judge -------------------------------------------------------------------------------------------------------

def test_the_archived_run_is_the_registered_one_and_passes(about):
    run = archive()
    again = json.loads(json.dumps(probe.judge(done())))
    assert again == about({name: run[name] for name in again})
    assert run["verdict_class"] == WORKS and not run["failed_predictions"]
    assert [t["name"][:2] for t in run["tests"]] == ["G1", "G2", "G3", "G4", "G5", "P1", "P2", "P3", "P4", "P5", "P6"]
    assert all(t["pass"] for t in run["tests"])


def test_the_code_still_gives_the_archived_numbers():
    then = done()
    now = probe.design(*probe.NECKS[2])
    for name, value in then["design", C].items():
        if not name.endswith("_error"):
            assert np.array(now[name]) == pytest.approx(np.array(value), rel=1e-5), name
    for kind in ("small 90", "large 0"):
        size, phase, options = probe.RUNS[kind]
        run = probe.transfer(*probe.NECKS[2], size, phase, options)
        assert run["at_the_time"] == pytest.approx(then["run", C, kind]["at_the_time"], abs=1e-6)
        assert run["radius"] == pytest.approx(then["run", C, kind]["radius"], abs=1e-4)          # at the solver's steps


def test_the_radius_also_holds_between_the_steps_of_the_solver():
    """The probe reads it at the steps, and other versions of SciPy take others. This is the run that hides most."""
    s = MovingNeck(*probe.NECKS[2])
    size, phase, _ = probe.RUNS["large 90"]
    run = s.run(s.packet(size, phase), 2 * s.time)
    radius = np.exp(s.tip @ run.sol(np.linspace(0, run.t[-1], 20001))[:len(s.swing)])
    low, high = done()["run", C, "large 90"]["radius"]
    assert abs(low - radius.min()) < 1e-4 and abs(high - radius.max()) < 1e-4
    assert abs(radius - 1).max() < probe.LIMITS["P5"] and "goes less than 10⁻⁴ b further" in text("The test")


@pytest.mark.parametrize("lacks", [
    ("shapes", "0.58", "second", "7", "3"), ("shapes", "0.28", "first", "0", "0"), ("run", B, "middle 90"),
    ("finer", "modes"), ("design", A)])
def test_a_partial_run_gets_no_verdict(lacks):
    record = done()
    del record[lacks]
    result = probe.judge(record)
    assert result["verdict_class"] == "PARTIAL_RUN_WITHOUT_A_VERDICT" and not result["tests"]
    assert result["not_as_registered"] == [" ".join(lacks)]


def test_a_run_with_more_than_was_registered_gets_no_verdict():
    record = done()
    record["shapes", "0.5", "first", "0", "0"] = {"shapes": [], "coordinates": [], "unmatched": 0}
    assert probe.judge(record)["not_as_registered"] == ["shapes 0.5 first 0 0"]


GATE = [
    ("G1", ("design", B), "lapse_error", 2e-8), ("G1", ("design", C), "radius_error", math.nan),
    ("G2", ("finer", "step"), "at_the_time", [0.9095, 0, 0]), ("G2", ("finer", "modes"), "at_the_time", [math.nan] * 3),
    ("G2", ("finer", "mesh"), "opened_after", 0.9),
    ("G3", ("run", C, "large 90"), "einstein", dict(circle=0.0101, sphere=0, momentum=0, energy=0)),
    ("G3", ("run", A, "large 0"), "einstein", dict(circle=0, sphere=0, momentum=0, energy=math.nan)),
    ("G4", ("run", A, "small 90"), "energy_change", -1.1e-6), ("G4", ("run", B, "large 0"), "energy_change", math.nan),
    ("G5", ("shapes", "0.28", "second", "0", "0"), "shapes", []),
    ("G5", ("shapes", "0.33333", "first", "0", "0"), "shapes", [[0.01, 0], [0.02, 0]]),
    ("G5", ("shapes", "0.72", "second", "4", "1"), "unmatched", 1)]
PREDICTION = [
    ("P1", ("run", A, "small 0"), "at_the_time", [0.9499, 0.05, 0]),
    ("P1", ("run", C, "small 90"), "at_the_time", [math.nan] * 3),
    ("P2", ("run", B, "middle 90"), "at_the_time", [0.8999, 0.1, 0]),
    ("P2", ("run", C, "large 0"), "at_the_time", [0.7999, 0.2, 0]),
    ("P3", ("run", A, "small 0"), "at_twice_the_time", [0.0501, 0.95, 0]),
    ("P3", ("run", B, "small 90"), "at_twice_the_time", [0.0, 0.8999, 0]),
    ("P4", ("run", A, "wrong mass 0"), "at_the_time", [0.0221, 0.98, 0]),
    ("P4", ("run", C, "wrong mass 90"), "at_the_time", [0.8001, 0.2, 0]),
    ("P5", ("run", A, "large 90"), "radius", [0.9499, 1.0]), ("P5", ("run", C, "middle 0"), "radius", [1.0, 1.0501]),
    ("P5", ("run", C, "small 0"), "radius", [math.nan, 1.0]),
    ("P6", ("shapes", "0.44", "second", "9", "4"), "shapes", [[0.0011, 0.3]])]


@pytest.mark.parametrize("name, place, entry, value", GATE + PREDICTION)
def test_every_gate_and_every_prediction_can_fail(name, place, entry, value):
    record = done()
    record[place][entry] = value
    verdict = "UNRESOLVED_GATE_FAILURE" if name[0] == "G" else "REGISTERED_PREDICTION_FAILED"
    assert failed(record) == (verdict, [name])


@pytest.mark.parametrize("kind, names", [
    ("small 0", ["P1", "P3", "P5"]), ("middle 0", ["P2", "P5"]), ("large 0", ["P2", "P5"]), ("wrong mass 0", ["P4"])])
def test_a_neck_that_opens_fails_the_predictions_about_this_run(kind, names):
    record = done()
    for place in [("run", A, kind)] + [("finer", name) for name in probe.FINER if kind == "large 0"]:
        record[place]["opened_after"] = 0.7
        for entry in ("at_the_time", "at_twice_the_time", "by_quarter", "einstein"):
            record[place].pop(entry, None)
    assert failed(record) == ("REGISTERED_PREDICTION_FAILED", names)


# ---- protocol and report ---------------------------------------------------------------------------------------------

def numbers(text):
    return [float(x) for x in re.findall(r"-?\d+\.?\d*", text.replace("−", "-"))]


def section(title, report=None):
    return (report or REPORT).split(f"\n## {title}\n")[1].split("\n## ")[0]


def cells(title, start):
    """The numbers in a row of the report, for every column after the first"""
    line, = [x for x in section(title).splitlines() if x.startswith(f"| {start}")]
    return [numbers(cell) for cell in line.split("|")[2:-1]]


def text(title):
    return " ".join(section(title).split())


def both(neck, kind, which=0, when="at_the_time"):
    return [archive()["done"][f"run | {neck} | {kind} {phase}"][when][which] for phase in probe.PHASES]


def test_the_protocol_names_the_necks_of_the_probe():
    rows = [[numbers(x) for x in line.split("|")[2:-1]] for line in PROTOCOL.splitlines()
            if re.match(r"\| [ABC] \|", line)]
    assert len(rows) == 3
    for ((b,), (flux,), (mouth,), (circle,), (mass,), (trips,), shares), neck in zip(rows, probe.NECKS):
        x = archive()["done"][f"design | {probe.label(neck)}"]
        assert (b, flux) == neck
        assert [mouth, circle] == pytest.approx([x["mouth"], x["circle"]], abs=5.1e-4)
        assert (mass, trips) == (round(x["mass"], 4), round(x["round_trips"], 1))
        runs = [archive()["done"][f"run | {probe.label(neck)} | small {phase}"] for phase in probe.PHASES]
        assert shares == pytest.approx([x["calculated"][0] for x in runs], abs=5.1e-4)


def test_the_archived_run_gives_the_table_of_the_report():
    for i, (neck, name) in enumerate(zip(probe.NECKS, (A, B, C))):
        x = archive()["done"][f"design | {name}"]
        runs = {kind: archive()["done"][f"run | {name} | {kind}"] for kind in probe.RUNS}
        calculated = [runs[f"wrong mass {phase}"]["calculated"][0] for phase in probe.PHASES]
        radii = [y for kind, x_ in runs.items() if not kind.startswith("wrong") for y in x_["radius"]]
        for start, values, slack in (
                ("b and q²/b⁴", neck, 1e-12), ("Radius of the mouth", [x["mouth"], x["circle"]], 5.1e-4),
                ("Time T", [x["round_trips"]], 0.051), ("**P1.**", both(name, "small"), 5.1e-4),
                ("**P2.**", both(name, "middle"), 5.1e-4), ("— J = b³", both(name, "large"), 5.1e-4),
                ("**P3.**", both(name, "small", 0, "at_twice_the_time"), 5.1e-4),
                ("— waves", both(name, "small", 1, "at_twice_the_time"), 5.1e-4),
                ("**P4.**", both(name, "wrong mass"), 5.1e-4), ("— calculated", calculated, 5.1e-4),
                ("**P5.**", [100 * min(radii) - 100, 100 * max(radii) - 100], 0.051)):
            assert cells("The test", start)[-3:][i] == pytest.approx(values, abs=slack), (name, start)
    for start, name in (("**P1.**", "P1"), ("**P2.**", "P2_middle"), ("— J = b³", "P2_large"),
                        ("**P3.**", "P3_detector"), ("— waves", "P3_waves"), ("**P4.**", "P4_share"),
                        ("— calculated", "P4_calculated")):
        assert cells("The test", start)[0] == [probe.LIMITS[name]]
    assert cells("The test", "**P5.**")[0] == [100 * probe.LIMITS["P5"]]
    assert f"in {len(probe.DEGREES) * len(probe.TURNS)} cases on two grids | none | none | none | none |" in REPORT


def test_the_sentences_about_the_registered_run():
    tests = {t["name"].split("_")[0]: t["value"] for t in archive()["tests"]}
    result, test, head = " ".join(REPORT.split("\n## ")[0].split()), text("The test"), "**{:.1f} to {:.1f}%"
    small, (_, large) = tests["P1"], tests["P2"]
    assert (f"takes {100 * min(small):.1f} to {100 * max(small):.1f}% of a small packet's action, and "
            f"{100 * min(large):.1f} to {100 * max(large):.1f}% of a packet a hundred times larger") in result
    assert (f"| {100 * min(small):.1f} to {100 * max(small):.1f}% |" in text("What this means") and
            f"| {100 * min(large):.1f} to {100 * max(large):.1f}% of b³ |" in text("What this means"))
    designs = [archive()["done"][f"design | {name}"] for name in (A, B, C)]
    trips = [x["round_trips"] for x in designs]
    assert f"takes {min(trips):.0f} to {max(trips):.0f} round trips instead of 108 to 198" in result
    assert f"| 108 to 198 | {min(trips):.1f} to {max(trips):.1f} |" in text("What this means")
    wide = [x["circle"] / b for x, (b, _) in zip(designs, probe.NECKS)]
    assert f"radius is {min(wide):.1f} to {max(wide):.1f} b" in result
    energy = max(map(abs, tests["G4"]))
    assert 3e-9 < energy < 4e-9 and "within 4·10⁻⁹ of what" in result and "within 4·10⁻⁹ wJ" in test
    assert 1e-11 < max(x for row in tests["G1"] for x in row) < 2e-11 and "agree within 2·10⁻¹¹" in test
    assert max(tests["G2"]["step"], tests["G2"]["mesh"]) < 1e-8 and "by less than 10⁻⁸" in test
    assert f"change it by {tests['G2']['modes']:.4f}" in test
    assert max(x for row in tests["G3"] for x in row) == pytest.approx(0.003, abs=1e-4) and "hold within 0.3%" in test
    assert f"appear {tests['G5']['growing coordinates']} times" in test
    assert tests["P6"] == {str(flux): [100, 0] for _, flux in probe.NECKS}
    longest = max(x["time"] / b for x, (b, _) in zip(designs, probe.NECKS))
    assert f"by a factor of at most {math.exp(probe.SLOWEST * longest):.1f} during" in text("The shape of the neck")


def test_the_sentences_about_the_neck_and_the_exchange():
    designs = [archive()["done"][f"design | {name}"] for name in (A, B, C)]
    how = text("How the exchange works")

    def span(values, digits=1):
        return f"{min(values):.{digits}f} to {max(values):.{digits}f}"
    assert f"is lower, {span([x['least_flux'] for x in designs], 2)} b⁴ for the three necks" in text("The neck")
    odd = [round(math.hypot(1 / x["circle"], 2.5)) for x in designs]
    assert "about {}, {} and {} on the three necks".format(*odd) in text("The neck")
    off = [abs(w / (2 * i + 1.5) - 1) for x in designs for i, w in enumerate(x["waves"])]
    assert f"within {100 * max(off):.1f}%" in how
    assert f"which is {span([x['mass'] for x in designs])}. Near" in how
    assert f"at only {span([x['lapse_at_the_neck'] for x in designs], 2)} of their speed" in how
    assert f"lowers its frequency to {span([x['detector_frequency'] for x in designs])}" in how
    necks = [MovingNeck(*neck) for neck in probe.NECKS]
    assert f"has the frequency {span([s.tone[0] for s in necks])}, so" in how
    assert all(s.dressed[0] < s.tone[0] < s.mass for s in necks)
    beats = [2 * (s.normal[0][1] - s.normal[0][0]) / (s.normal[0][1] + s.normal[0][0]) for s in necks]
    assert f"differ by {100 * min(beats):.0f} to {100 * max(beats):.0f}% in frequency" in text("Checks of the model")


def test_the_numbers_of_the_last_test_are_the_corrected_ones():
    run, told = archive("neck_support_spring"), text("What this means")
    small, large = ([x["share"] for name, x in run["registered"].items() if part in name] for part in (" P1 ", " P5"))
    tuned = {size: [max(x["share"] for name, x in run["raised"].items() if name.startswith(f"{b} {u} {size} "))
                    for b, u in LAST] for size in (LAST_SMALL, LAST_LARGE)}
    part = f"{100 * min(small):.0f} to {100 * max(small):.0f}%"
    result = " ".join(REPORT.split("\n## ")[0].split())
    assert f"the detector takes {part} of a small packet and not 98 to 99%" in result
    assert f"| Small packet | {part}, tuned anew more than 99% (" in told and min(tuned[LAST_SMALL]) > 0.99
    now, best = (f"{100 * min(x):.0f} to {100 * max(x):.0f}%" for x in (large, tuned[LAST_LARGE]))
    assert f"| Large packet | {now} of {LAST_LARGE / 2:.2f} b³, tuned anew {best} (corrected) |" in told


def test_the_table_of_packet_sizes():
    run = archive("smooth_neck_limits")["sizes"]
    assert cells("Limits", "J / b³") == [[size] for size in limits.SIZES]
    for neck, letter in zip(probe.NECKS, "ABC"):
        line, = [x for x in section("Limits").splitlines() if x.startswith(f"| {letter} |")]
        for size, cell in zip(limits.SIZES, line.split("|")[2:-1]):
            rows = [run[f"{neck[0]} {neck[1]} {size} {phase}"] for phase in probe.PHASES]
            if cell.strip() == "opens":
                assert all(x["share"] is None and x["opened_after"] < 1 for x in rows)
            else:
                assert numbers(cell) == pytest.approx([x["share"] for x in rows], abs=5.1e-4)
    first = [x["share"] for name, x in run.items() if name.split()[2] in ("0.01", "0.3", "1.0")]
    again = [x for name in (A, B, C) for kind in ("small", "middle", "large") for x in both(name, kind)]
    assert sorted(first) == pytest.approx(sorted(again), abs=1e-9)


def test_the_other_exploratory_numbers():
    run, limit = archive("smooth_neck_limits"), text("Limits")

    def some(question, *parts):
        """The rows whose name has these parts, in their order"""
        return [x for name, x in run[question].items() if all(p is None or p == q for p, q in zip(parts, name.split()))]

    def span(values, scale=1, digits=3):
        return f"{scale * min(values):.{digits}f} to {scale * max(values):.{digits}f}"
    for letter, (b, flux) in zip("ABC", probe.NECKS):
        assert min(x["radius"][0] for x in some("sizes", str(b), str(flux))) > 0.5
    assert f"{span(some('held_radius', None, None, '1.0'), 100, 1)}% of a packet of b³ arrives" in limit
    shares = [x["share"] for x in some("raised", None, None, "1.0", "0.02")]
    assert f"mass is 2% larger gets {span(shares, 100, 1)}% of it" in limit and len(shares) == 6
    best = max(min(x["share"] for x in some("raised", "0.14", "0.72", "3.0", str(part))) for part in limits.RAISED)
    assert f"leaves neck C at {best:.3f} for one phase" in limit and len(limits.RAISED) == 5
    barrier = [run["necks"][f"{b} {flux}"]["wider_static_necks"] for b, flux in probe.NECKS]
    assert f"packet of {barrier[0][0][1]:.2f} b³ on A and of {barrier[1][0][1]:.1f} b³ on B" in limit
    assert barrier[2] == [] and all(x[1][1] < 0 for x in barrier[:2])                  # beyond it there is less energy
    assert {name.split(" ", 2)[2]: x["opens"] for name, x in run["pushes"].items()} == {
        "out 0.95": False, "out 1.05": False, "in 0.95": False, "in 1.05": True}
    assert len(run["pushes"]) == 8 and not any(x["opened_after"] for x in some("sizes", "0.14"))
    small, large = ({name.split()[0]: x for name, x in run["repeated"].items() if name.endswith(size)}
                    for size in (" 0.01", " 1.0"))
    assert f"After 7T the detector has {span([x[6] for x in small.values()])} of the action" in limit
    assert f"after 8T at most {max(x[7] for x in small.values()):.4f}." in limit
    assert f"B still reaches {large['0.09'][6]:.3f} after 7T, but neck A only {large['0.065'][6]:.3f}" in limit
    strong = some("strengths", None, None, "0.01")
    assert f"a small packet gives {span([x['share'] for x in strong])}, as calculated" in limit
    assert max(abs(x["share"] - x["calculated"]) for x in strong) < 1e-3
    assert "On A the exchange takes {:.1f} round trips for a = 0.7, and {:.1f} for a = 2.8".format(
        *(some("strengths", "0.065", None, None, a)[0]["round_trips"] for a in ("0.7", "2.8"))) in limit
    assert "never takes more than {:.3f}, {:.3f} and {:.3f}".format(*run["wrong_wave"].values()) in limit
    second = [x["share"] for x in some("second_wave", None, None, "0.01")]
    assert f"tuned to the second wave, it takes {span(second)} of it" in limit
    necks = run["necks"].values()
    trips = [x["round_trips"] for x in necks]
    assert f"takes {min(trips):.1f} to {max(trips):.0f} round trips" in limit and len(trips) == 25
    assert f"the detector gets {span([x['calculated'] for x in necks])} of the action" in limit
    assert "For b = {} to {} and q²/b⁴ = {} to {} I".format(*(f(x) for x in (limits.RADII, limits.FLUXES)
                                                              for f in (min, max))) in limit


def test_the_exploratory_scan_of_shapes():
    run, told = archive("smooth_neck_limits")["shapes"], text("The shape of the neck")
    assert all(x["growing"] == x["unmatched"] == 0 for x in run.values())
    assert {f"{flux} {k}" for _, flux in probe.NECKS for k in range(13)} <= set(run)
    assert {f"{flux} {k}" for flux in limits.OTHER_FLUXES for k in range(10)} <= set(run) and len(run) == 79
    assert "up to k = 12 and m = 6 finds nothing either" in told and "other fluxes from 0.36 to 0.8 b⁴" in told
    assert f"for k = 0 to {max(probe.DEGREES)} and m = 0 to {max(probe.TURNS)}." in told
    least = [archive()["done"][f"design | {name}"]["least_flux"] for name in (A, B, C)]
    assert f"lowers the least flux from 0.333 to {min(least):.2f} on neck C" in told and min(least) == least[2]
