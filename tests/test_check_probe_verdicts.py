"""The weekly probe comparison must notice a changed conclusion in any layout."""

import copy
import importlib.util
import json
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
RUNS = ROOT / "experiments" / "closure_ledger" / "runs"
spec = importlib.util.spec_from_file_location(
    "check_probe_verdicts", ROOT / "scripts" / "check_probe_verdicts.py")
checker = importlib.util.module_from_spec(spec)
spec.loader.exec_module(checker)
signature = checker.signature


def archived(name):
    return json.loads((sorted(RUNS.glob(f"*_{name}"))[-1] / "probe.json").read_text())


def leaves(node, wanted, path=()):
    """Paths of every leaf for which ``wanted(key, value)`` holds."""
    items = node.items() if isinstance(node, dict) else enumerate(node)
    for key, value in items:
        if isinstance(value, (dict, list)):
            yield from leaves(value, wanted, path + (key,))
        elif wanted(key, value):
            yield path + (key,)


def replaced(data, path, value):
    out = copy.deepcopy(data)
    node = out
    for key in path[:-1]:
        node = node[key]
    node[path[-1]] = value
    return out


# T-numbered with nested summary, mapping of checks with a top-level verdict, a list of
# checks, nested verdicts with a gate mapping, and a registered-gate layout.
LAYOUTS = ["admissible_correlation_tables_probe", "classical_born_probe",
           "lattice_validation_probe", "history_action_probe", "finite_mouth_topology_probe"]


@pytest.mark.parametrize("name", LAYOUTS)
def test_every_single_flag_flip_is_seen(name):
    data = archived(name)
    base = signature([data])
    assert base["basis"] == "verdict"
    paths = list(leaves(data, lambda k, v: isinstance(v, bool)))
    assert paths
    for path in paths:
        node = data
        for key in path:
            node = node[key]
        assert signature([replaced(data, path, not node)]) != base, path


@pytest.mark.parametrize("name", LAYOUTS)
def test_every_changed_verdict_is_seen(name):
    data = archived(name)
    base = signature([data])
    paths = list(leaves(data, lambda k, v: isinstance(v, str)))
    paths = [p for p in paths if any("verdict" in str(key) for key in p)]
    assert paths
    for path in paths:
        assert signature([replaced(data, path, "SOMETHING_ELSE")]) != base, path


def test_the_reviewed_admissible_tables_mutation_is_seen():
    data = archived("admissible_correlation_tables_probe")
    assert signature([replaced(data, ("T1", "pass"), False)])["false"] == {
        **signature([data])["false"], "T1.pass": 1}


def test_mapping_checks_and_numpy_text_booleans_count():
    base = signature([{"checks": {"a": True, "b": "True"}}])
    assert (base["basis"], base["flags"], base["false"]) == ("flags", 2, {})
    assert signature([{"checks": {"a": True, "b": "False"}}])["false"] == {"checks.b": 1}


def test_measured_numbers_and_timestamps_do_not_count():
    a = {"timestamp_utc": "x", "miss": 0.1, "verdict": "PASS at 1.234e-05, 9/9 passed"}
    b = {"timestamp_utc": "y", "miss": 0.2, "verdict": "PASS at 1.301e-05, 9/9 passed"}
    c = {"timestamp_utc": "y", "miss": 0.2, "verdict": "PASS at 1.301e-05, 8/9 passed"}
    assert signature([a]) == signature([b]) != signature([c])


def test_change_at_the_end_of_a_long_verdict_is_seen():
    text = "The construction holds under every assumption listed above and " * 4
    assert signature([{"verdict": text + "passes"}]) != signature([{"verdict": text + "fails"}])


def test_report_verdict_is_used_when_the_json_has_none():
    good, bad = ("# P\n\n## Verdict\n\n**%s result.** text\n\n## Next\n\nmore %s\n" % (v, v)
                 for v in ("Positive", "Negative"))
    assert signature([{"x": 1.0}], [good])["basis"] == "verdict"
    assert signature([{"x": 1.0}], [good]) != signature([{"x": 1.0}], [bad])


def test_large_candidate_scans_are_grouped_without_losing_flips():
    rows = [{"name": f"c{i}", "ok": False} for i in range(checker.MAX_FALSE_PATHS + 5)]
    base = signature([{"rows": rows}])
    assert base["false"] == {"rows[].ok": len(rows)}
    assert signature([replaced({"rows": rows}, ("rows", 3, "ok"), True)]) != base


def test_output_without_conclusion_is_declared_exit_only():
    assert signature([{"rows": [1.0, 2.0]}])["basis"] == "exit_only"
    assert signature([])["basis"] == "exit_only"


def test_unreadable_output_changes_the_signature(tmp_path):
    (tmp_path / "probe.json").write_text('{"verdict": "PASS"}')
    good = signature(*checker.read_outputs([tmp_path / "probe.json"]))
    (tmp_path / "probe.json").write_text('{"verdict": ')
    assert signature(*checker.read_outputs([tmp_path / "probe.json"])) != good


@pytest.mark.parametrize("folder", ["20260101_fixed", "20990101T000000Z_new_probe"])
def test_output_is_found_wherever_the_probe_writes_it(tmp_path, folder):
    """Some probes overwrite a fixed archive directory instead of making a new one."""
    ledger = tmp_path / "experiments" / "closure_ledger"
    (ledger / "runs" / "20260101_fixed").mkdir(parents=True)
    (ledger / "runs" / "20260101_fixed" / "result.json").write_text('{"label": "OLD"}')
    (ledger / "runs" / "20260101_fixed" / "other.json").write_text('{"label": "UNTOUCHED"}')
    (ledger / "toy.py").write_text(
        "from pathlib import Path\n"
        f"out = Path(__file__).parent / 'runs' / '{folder}'\n"
        "out.mkdir(exist_ok=True)\n"
        "(out / 'result.json').write_text('{\"label\": \"REJECTED\"}')\n")
    record = checker.run_probe("toy", tmp_path, 60)
    assert record["exit"] == 0
    assert record["verdicts"] == ["label: REJECTED"]


def test_verdict_printed_as_json_is_read(tmp_path):
    ledger = tmp_path / "experiments" / "closure_ledger"
    (ledger / "runs").mkdir(parents=True)
    (ledger / "toy.py").write_text("print('{\"verdict\": \"PASS\"}')\n")
    assert checker.run_probe("toy", tmp_path, 60)["verdicts"] == ["verdict: PASS"]


def test_each_probe_starts_from_the_committed_archives(tmp_path, monkeypatch):
    """physical_gate_set_probe reads the latest archive of another probe."""
    source, checkout = tmp_path / "source", tmp_path / "checkout"
    for root in (source, checkout):
        runs = root / "experiments" / "closure_ledger" / "runs"
        (runs / "20260101_a").mkdir(parents=True)
        (runs / "20260101_a" / "probe.json").write_text('{"verdict": "COMMITTED"}')
    ledger = checkout / "experiments" / "closure_ledger"
    (ledger / "writer.py").write_text(
        "from pathlib import Path\n"
        "runs = Path(__file__).parent / 'runs'\n"
        "(runs / '20260101_a' / 'probe.json').unlink()\n"
        "(runs / '20990101_a').mkdir()\n"
        "(runs / '20990101_a' / 'probe.json').write_text('{\"verdict\": \"RERUN\"}')\n")
    (ledger / "reader.py").write_text(
        "from pathlib import Path\n"
        "print(sorted((Path(__file__).parent / 'runs').glob('*_a/probe.json'))[-1].read_text())\n")
    monkeypatch.setattr(checker, "ROOT", source)
    assert checker.run_probe("writer", checkout, 60)["verdicts"] == ["verdict: RERUN"]
    assert checker.run_probe("reader", checkout, 60)["verdicts"] == ["verdict: COMMITTED"]


def test_gate_set_probe_treats_the_twisted_splitting_as_a_bound():
    """The splitting is rounding noise around zero and differs between machines."""
    from experiments.closure_ledger import physical_gate_set_probe as gates
    network = gates.mx.build_two_throat(0.3)
    w, vectors = gates.ring_modes_twist(network, -1.0)
    low, high = gates.interior_pair(network, w, vectors)
    resolution = gates.splitting_resolution(network, w[low])
    assert abs(w[high] - w[low]) < resolution < 1e-12
    row = [r for r in archived("nonorientable_er_link_z2_probe")["T4"]["rows"]
           if abs(r["r_s"] - 0.3) < 1e-9][0]
    assert abs(row["dw_twisted"]) < resolution
    # The untwisted beat is far above it, so the bound still separates the two.
    w, vectors = gates.ring_modes_twist(network, 1.0)
    low, high = gates.interior_pair(network, w, vectors)
    assert w[high] - w[low] > 1e9 * resolution


def test_gate_set_budget_uses_its_stated_leakage_formula():
    """(T dw)^2 with the resolution, not (T / leakage time)^2, which is pi^2 smaller."""
    from experiments.closure_ledger import physical_gate_set_probe as gates
    switch, budget = gates.test_T3_twist_switch(), gates.test_T6_circuit_budget()["budget"]
    angle = budget["ghz3_circuit_time"] * switch["splitting_resolution"]
    assert budget["twist_frozen_leakage_error"] == pytest.approx(angle ** 2)
    assert 5e-18 < budget["twist_frozen_leakage_error"] < 6e-18
