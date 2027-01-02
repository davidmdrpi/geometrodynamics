"""The archives of the runs with bumps and waves, and every number in docs/loaded_shapes.md and the README about them"""

import json
import re
from pathlib import Path

import numpy as np
import pytest

from experiments.closure_ledger import loaded_shapes_grid_probe as grid
from experiments.closure_ledger import loaded_shapes_probe as probe
from experiments.closure_ledger import loaded_shapes_turn_probe as turn
from experiments.closure_ledger import plot_loaded_shapes as tables

ROOT = Path(__file__).resolve().parents[1]
REPORT, README, CHANGES = ((ROOT / name).read_text() for name in ("docs/loaded_shapes.md", "README.md", "CHANGELOG.md"))
LONG = tables.archive("_turn")["done"]


def words(text):
    return " ".join(text.split())


def section(title):
    return words(REPORT.split(f"\n## {title}\n")[1].split("\n## ")[0])


def values(name):
    return next(x["value"] for x in tables.archive()["tests"] if x["name"].startswith(name))


def test_the_archived_run_is_the_registered_one(about):
    record = tables.archive()
    again = json.loads(json.dumps(probe.judge(record["done"])))
    assert again == about({key: record[key] for key in again})
    assert again["verdict_class"] == "REGISTERED_PREDICTION_FAILED"
    assert [x["name"][:2] for x in again["tests"] if not x["pass"]] == ["P1"] and len(again["tests"]) == 8


def test_only_one_change_made_the_prediction_fail():
    rest = tables.archive()["done"]["rest"]
    wrong = [(name, kind, x) for name in rest for kind, modes in rest[name]["slow"].items() for x in modes
             if abs(x[1]) > probe.LIMITS["growing"] or x[2] <= 0]
    (name, kind, x), = wrong
    assert (name, kind) == ("K1", "k0 2J0 m2 even") and abs(x[0]) < .1 and round(x[1]) == 42


def test_the_tables_of_the_report():
    for table in (tables.first_table, tables.second_table, tables.third_table):
        assert table() in REPORT, table.__name__


def test_the_result():
    text = words(REPORT.split("\n## ")[0])
    factor, partner = (max(tables.most(name, part) for name in probe.SPACES) for part in ("true", "partner"))
    assert f"The largest factor was {factor:.3f}, and {probe.LIMITS['P3_true']} was allowed" in text
    assert f"was {partner:.3f} at most, and {probe.LIMITS['P3_partner']} was allowed" in text
    need, have = min(2 * tables.slowest(x) for x in probe.SPACES), max(map(tables.offer, probe.SPACES))
    assert f"need at least {need:.2f} together. The packet offers {have:.2f} at most" in text
    assert f"The safe upper limit is {max(map(tables.limit, probe.SPACES)):.3f}" in text
    assert sum(tables.empty(name) >= 4 for name in probe.SPACES) == 9 and "On nine of the 15 spaces nothing" in text
    assert [10 - tables.empty(name) for name in probe.SPACES].count(10) == 5 and tables.empty("K5") == 1


def test_the_sentences_about_the_registered_test():
    text, rest = section("The registered test"), tables.archive()["done"]["rest"]
    slow, gaps = zip(*[(a, 2 * a - b) for a, b in values("P2").values()])
    assert f"Passed: {min(slow):.3f} to {max(slow):.3f}, and {min(gaps):.2f} to {max(gaps):.2f} above" in text
    falls = [y for x in values("P4").values() for y in x]
    assert f"Passed: {min(falls):.3f} to {max(falls):.3f} times b" in text
    left = max(abs(y) for x in values("G1").values() for y in x)
    assert f"10⁻⁷ | {left * 1e10:.0f}·10⁻¹⁰ |" in text and f"| 0.05 | {max(values('G3').values()):.3f} |" in text
    assert f"| 0.1 | {max(abs(x['found'] - x['expected']) / x['first_order'] for x in values('G2')):.3f} |" in text
    two = np.max([x[:2] for x in values("G4").values()], 0)
    assert "| 0.03, 0.02 | {:.3f}, {:.3f} |".format(*(np.ceil(two * 1000 - 1e-6) / 1000)) in text
    exact, near, far, other = values("G2")
    assert f"rate {exact['found']:.7f}, and the simple theory gives {exact['expected']:.7f}" in text
    assert f"are {near['found']:.4f} and {near['expected']:.4f}." in text
    assert f"At 3q almost nothing was left, {far['found']:.4f}" in text
    assert f"gives {other['found']:.6f} and {other['expected']:.6f}" in text
    tones = [2 * x for name in rest for x in rest[name]["tones"]]
    assert f"15 spaces this is {min(tones):.2f} to {max(tones):.2f}" in section("How a packet could make bumps grow")


def test_the_false_changes_at_rest():
    text, done = section("The prediction that failed"), tables.archive("_grid")["done"]
    kind, still = "k0 2J0 m2 even", lambda x: [w[1] for w in x["growing"] if abs(w[0]) < 1]
    (first,), (more,), none, _ = (still(x[kind]) for x in done["K1"])
    assert f"with the rate {first:.0f}" in text and f"the rate is {more:.0f}" in text and not none
    (hidden,), = [still(done["K2"][0][kind])]
    assert f"with the rate {hidden:.0f}" in text and tuple(done) == grid.SPACES == ("K1", "K2", "A", "R3")
    fast = tables.fast()
    falls = [100 * (1 - x[6] / x[3]) for x in fast]
    assert min(x[2] for x in fast) > 15 and len(fast) == 13
    low, high = (f(x[2] for x in fast) for f in (min, max))
    assert f"13 faster changes, with frequencies from {low:.0f} to {high:.0f}" in text
    assert f"their rates fall by {np.floor(min(falls)):.0f} to {np.ceil(max(falls)):.0f}%" in text


def test_a_change_counts_only_if_all_three_grids_have_it():
    def grids(*rates):
        return [{"growing": [[30.0, x]] if x else []} for x in rates]
    assert grid.shared(grids(.2, .21, .15, .01)) == [[30.0, .2, .21, .15, .01]]
    assert not grid.shared(grids(.2, .21, 0, .2)) and not grid.shared(grids(.2, .05, .2, .2))
    assert grid.shared(grids(.2, .2, .2, 0))[0][-1] == 0


def test_the_slow_rise():
    for name in ("B", "C", "K4"):
        x = {key: np.array(value) for key, value in LONG[name].items() if key in turn.PARTS}
        late = len(x["partner"]) - 50
        assert x["partner"].max() > .1 and x["clean partner"].max() < .021 and x["clean full"].max() < 1.02
        assert x["clean partner"][late:].max() < 1.15 * x["clean partner"][:late].max()
        assert x["overlap"][x["partner"].argmax()] > .998
    # apart from k = 1 no kind had a partner part above 0.01 that rose by more than half within the registered run
    for kinds in tables.archive()["done"]["long"].values():
        for kind, x in kinds.items():
            first, last = (max(part) for part in (x["partner"][:5] or [0], x["partner"][-5:] or [0]))
            assert kind == "k1 2J1 m0 odd" or last < .01 or last < 1.5 * first


def test_the_slow_growth_on_k5():
    text, seen, source = section("The slow growth on K5"), LONG["K5 again"]["watched"], tables.archive("_turn")["push"]
    partner, t = np.array(seen["partner"]), np.arange(1, 201)
    rate = np.polyfit(t, partner, 1)[0]
    assert np.corrcoef(t, partner)[0, 1] > .98 and f"by {100 * rate:.2f} in 100 T" in text
    for name in ("K5", "K5 again"):
        at = [pairs[0] for pairs in LONG[name]["pairs"]]
        assert all(abs(a - b) < 1e-6 and abs(a - seen["at_rest"]) < 1e-5 for a, b, _ in at)
        sizes = [x[2] for x in at]
        assert sizes == sorted(sizes) and sizes[-1] > 3 * sizes[0]
    assert np.allclose(LONG["K5"]["clean partner"][100:200], LONG["K5 again"]["clean partner"][100:], rtol=.2)
    assert f"is {seen['at_rest']:.4f} at rest and {seen['moving']:.4f} on the moving" in text
    slow, total, double, push = (source[key][0][0] for key in ("slow", "sum", "double", "push"))
    slow = min((x[0] for x in source["slow"]), key=lambda x: abs(push - total - double - x))
    assert abs(total + double + slow - push) < 1e-4
    assert f"twice this value, {2 * seen['moving']:.4f}." in text
    assert f"The round motion of the space contains the frequency {push:.4f}" in text
    assert f"ω₁ + ω₂ ({total:.4f}), 2ω₂ ({double:.4f}) and one slow swing of the whole space ({slow:.4f})" in text
    angle = np.unwrap(seen["angle"])
    assert f"about {abs(angle[-20:].mean() - angle[10:30].mean()):.1f} radians" in text
    off = [abs(x - 2 * seen["moving"]) for x in (push, seen["lines"][0][0])]
    assert f"differ by {min(off):.4f} to {max(off):.4f}" in text
    per_time = rate / LONG["K5 again"]["exchange_time"]
    ends = sorted(2 * per_time / x for x in off)
    assert .08 < ends[0] and ends[1] < .2 and "between about 0.1 and 0.2" in text and np.log(2) / rate > 2000
    assert round(100 * (max(LONG["K5"]["clean full"]) - 1), -1) == 10


def test_the_readme_the_changelog_and_the_older_reports():
    paragraph = words(README.split("(docs/loaded_shapes.md)")[1].split("\n\n")[0])
    row, = [line for line in README.splitlines() if line.startswith("| The loaded closed space keeps its shape |")]
    factor, partner = (max(tables.most(name, part) for name in probe.SPACES) for part in ("true", "partner"))
    need, have = min(2 * tables.slowest(x) for x in probe.SPACES), max(map(tables.offer, probe.SPACES))
    assert f"the largest factor was {factor:.3f}" in paragraph and f"frequency of {need:.2f} together" in paragraph
    assert f"offers {have:.2f} at most" in paragraph and "the registered prediction failed" in paragraph
    assert f"`{factor:.3f}` (limit `1.2`)" in row and f"`{partner:.3f}` at most (limit `0.2`)" in row
    assert f"is `{max(map(tables.limit, probe.SPACES)):.3f}`" in row and f"`{need:.2f}` or more" in row
    assert f"offers `{have:.2f}` at most" in row and '"PREDICTION FAILED"' in row and "with the rate `42`" in row
    entry = words(CHANGES.split("(docs/loaded_shapes.md)")[1].split("\n- ")[0])
    assert "registered verdict is a failed prediction" in entry
    for name in ("loaded_space", "vortex_shapes"):
        assert "(loaded_shapes.md)" in (ROOT / "docs" / f"{name}.md").read_text()


def test_the_figure_is_drawn_from_the_archives(tmp_path):
    """Words and numbers of the picture. The coordinates depend a little on the version of the library"""
    tables.plot(tmp_path / "again.svg")
    now, then = (path.read_text() for path in (tmp_path / "again.svg", ROOT / "docs" / "loaded_shapes.svg"))
    assert re.findall(r">([^<>]*\w[^<>]*)</text>", now) == re.findall(r">([^<>]*\w[^<>]*)</text>", then)


def test_the_frequencies_of_a_known_motion():
    dt, t = .4, .4 * np.arange(6000)
    y = np.stack([np.sin(3.02 * t) + 2, .1 * np.cos(3.05 * t)])
    found = turn.lines([y], dt, 3.03, pad=64)
    assert [x[0] for x in found[:2]] == pytest.approx([3.02, 3.05], abs=2e-4)
    assert found[0][1] / found[1][1] == pytest.approx(10, rel=.01)


def test_a_vibration_with_a_known_push():
    """exp(-iωt) with a shifted frequency, and a partner that grows with it"""
    time, n, states = 17.8, np.arange(1, 201), [np.sin(.4 * 6.2876 * np.arange(6000))[None]]
    own, partner = np.exp(-1j * 3.1436 * time * n), 1e-4 * n * np.exp(1j * 3.1436 * time * n)
    seen = turn.watched(3.1404, time, own, partner, states, .4)
    assert seen["moving"] == pytest.approx(3.1436, abs=2e-6) and seen["lines"][0][0] == pytest.approx(6.2876, abs=5e-4)
    assert np.ptp(seen["angle"]) < 1e-2 and seen["partner"][-1] == pytest.approx(.02)
