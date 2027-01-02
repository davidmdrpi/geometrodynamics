"""The registered test of bumps and waves with a packet inside: its judge and its plan"""

import copy
import json
import math

import pytest

from experiments.closure_ledger import loaded_shapes_probe as probe


@pytest.fixture
def done():
    """A record in which everything went as expected"""
    def growth(kind, key):
        n = probe.length(kind, key) // probe.WINDOW
        return {"true": [1.02] * n, "partner": [0.02] * n, "defect": [0.001] * n, "modes": [[2.0, 1]], "rounds": 8}
    kinds = {key: {probe.label(kind): growth(kind, key) for kind in probe.KINDS} for key in ("long", "short")}
    slow = {probe.label(kind): [[2.4, 1e-6, 0.1]] if kind in probe.KINDS[:6] else [] for kind in probe.KINDS + probe.FASTER}
    slow[probe.label(probe.KINDS[0])].insert(0, [1.997, -1e-7, 0.1])
    at = {name: {"radius": probe.radius(name), "tones": [1.43, 1.59], "exchange_time": 19.6, "errors": [1e-12, 1e-10],
                 "left": 1e-12, "slow": slow, "falls_when_empty": [1.15 * probe.radius(name)] * 2} for name in probe.SPACES}
    shaken = [{"bump": 2.0, "first_order": 0.01, "offset": job[3], "found": 0.01 * math.sqrt(max(0, 1 - job[3] ** 2 / 4)),
               "expected": 0.01 * math.sqrt(max(0, 1 - job[3] ** 2 / 4))} for job in probe.SHAKES]
    return json.loads(json.dumps({"rest": at, "shaken": shaken, "long": {name: kinds["long"] for name in probe.SPACES},
                                  "short": {name: kinds["short"] for name in probe.TWICE}}))


def verdict(done):
    out = probe.judge(done)
    return out["verdict_class"], [c["name"][:2] for c in out["tests"] if not c["pass"]]


def test_the_judge_accepts_what_was_predicted(done):
    assert verdict(done) == ("THE_LOADED_SPACES_KEEP_THEIR_SHAPE", [])


K1, FALSE = probe.label(probe.KINDS[0]), ("UNRESOLVED_GATE_FAILURE", "REGISTERED_PREDICTION_FAILED")


@pytest.mark.parametrize("place, value, name", [
    (("rest", "K3", "left"), 2e-7, "G1"), (("rest", "K3", "errors", 1), -2e-7, "G1"),
    (("shaken", 0, "found"), 0.0115, "G2"), (("shaken", 2, "found"), 0.002, "G2"),
    (("long", "K3", K1, "defect", 19), 0.06, "G3"), (("short", "A", K1, "true", 4), 1.06, "G4"),
    (("short", "A", K1, "partner", 4), 0.05, "G4"),
    (("rest", "K3", "slow", K1, 1, 1), 2e-3, "P1"), (("rest", "K3", "slow", K1, 1, 2), -0.1, "P1"),
    (("rest", "K3", "slow", K1, 0, 0), 1.98, "P2"), (("rest", "K3", "slow", K1, 0, 0), 2.01, "P2"),
    (("rest", "K3", "tones", 1), 1.8, "P2"),
    (("long", "K3", K1, "true", 19), 1.21, "P3"), (("long", "K3", K1, "partner", 19), 0.21, "P3"),
    (("rest", "K3", "falls_when_empty", 1), 0.0, "P4"), (("rest", "K3", "falls_when_empty", 0), 0.2, "P4")])
def test_the_judge_rejects_everything_else(done, place, value, name):
    done = copy.deepcopy(done)
    at = done
    for step in place[:-1]:
        at = at[step]
    at[place[-1]] = value
    assert verdict(done) == (FALSE[name[0] == "P"], [name])


@pytest.mark.parametrize("change", [
    lambda d: d["rest"].pop("K3"), lambda d: d["long"].pop("K3"), lambda d: d["short"].pop("A"),
    lambda d: d["shaken"].pop(), lambda d: d["long"]["K3"].pop(K1), lambda d: d["long"]["K3"][K1]["true"].pop(),
    lambda d: d["rest"]["K3"]["slow"].update({K1: []}), lambda d: d["rest"]["K3"]["slow"].popitem(),
    lambda d: d["long"]["K3"][K1]["partner"].__setitem__(3, math.nan)])
def test_an_incomplete_record_has_no_verdict(done, change):
    done = copy.deepcopy(done)
    change(done)
    assert verdict(done) == ("PARTIAL_RUN_WITHOUT_A_VERDICT", [])


def test_the_plan_is_that_of_the_protocol():
    """All 15 cases of the earlier tests that survived, and the rule of BAM for changes without waves around the circle"""
    assert len(probe.SPACES) == 15 and set(probe.SEEN) < set(probe.SPACES) and set(probe.TWICE) < set(probe.SPACES)
    for k, two_J, m, mirror in probe.KINDS + probe.FASTER:
        assert two_J in (k, k - 2, k - 4) and two_J >= 0
        assert m > 0 or mirror == (-1) ** k
    assert probe.FALL not in probe.KINDS
    assert [probe.length(kind) for kind in probe.KINDS] == [100] * 6 + [25] * 4
    assert probe.way_of("K1", probe.WAY)["points"] == 60 and probe.way_of("R2", probe.WAY)["points"] == 52
