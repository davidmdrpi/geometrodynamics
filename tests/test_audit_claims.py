"""Pin the December 2026 audit results so retired claims cannot return unnoticed."""

import ast
import json
import math
from pathlib import Path

import numpy as np
import pytest

from geometrodynamics.qcd.residual_audit import measure_the_wall_offset_dependence
from geometrodynamics.tangherlini import lepton_spectrum as ls
from geometrodynamics.tangherlini.radial import V_tangherlini

ROOT = Path(__file__).resolve().parents[1]
LEDGER = ROOT / "experiments" / "closure_ledger"


def _lepton_errors(**overrides):
    args = dict(depths=ls.LEPTON_BASELINE_DEPTHS,
                phase_per_pass=ls.LEPTON_BASELINE_PHASE,
                transport_strength=ls.LEPTON_BASELINE_TRANSPORT,
                hard_pinhole_gamma=ls.LEPTON_BASELINE_PINHOLE,
                resistance_scale=ls.LEPTON_BASELINE_RESISTANCE,
                resistance_model="exponential", depth_cost_mode="tunnel_only",
                winding_mode="max", action_base=ls.S3_ACTION_BASE,
                k_uplift_beta=ls.TAU_BETA_50PI, n_points=24)
    args.update(overrides)
    p = ls.calibrate_electron_predict_heavier(**args).predicted_mev
    return p[3] / 105.6583755 - 1, p[5] / 1776.86 - 1


def test_lepton_ladder_is_a_fit_and_its_geometric_inputs_miss():
    assert max(map(abs, _lepton_errors())) < 2e-3
    mu, tau = _lepton_errors(transport_strength=8 * math.pi,
                             resistance_scale=7 * math.pi / 100,
                             hard_pinhole_gamma=22.3312)
    assert mu == pytest.approx(0.160, abs=0.002)
    assert tau == pytest.approx(0.164, abs=0.002)


def test_lepton_transport_elasticity_is_large():
    h = 1e-4
    up, down = (_lepton_errors(transport_strength=ls.LEPTON_BASELINE_TRANSPORT * (1 + s))[0]
                for s in (h, -h))
    elasticity = (math.log1p(up) - math.log1p(down)) / (2 * h)
    assert elasticity == pytest.approx(57.3, abs=0.5)


def test_quark_residual_match_is_specific_to_the_wall_offset():
    rows = {r["wall_offset"]: r for r in measure_the_wall_offset_dependence()["rows"]}
    transport = [rows[k]["transport"] for k in sorted(rows)]
    assert transport == sorted(transport) and transport[-1] / transport[0] > 5
    errors = {k: r["ladder_max_rel_err"] for k, r in rows.items()}
    assert min(errors, key=errors.get) == 5e-4
    assert errors[1e-4] > 0.2 and errors[2e-3] > 0.3


def test_barrier_peaks_lie_outside_the_outer_wall():
    r = np.linspace(1.001, 3.0, 20001)
    for ell in range(1, 6):
        assert r[np.argmax(V_tangherlini(r, ell))] > 1.26


def _unconditional_checks(path):
    """Functions that return a literal ``'pass': True`` and never assert."""
    found = 0
    for node in ast.walk(ast.parse(path.read_text(encoding="utf-8"))):
        if not isinstance(node, ast.FunctionDef):
            continue
        body = list(ast.walk(node))
        if any(isinstance(n, (ast.Assert, ast.Raise)) for n in body):
            continue
        for n in body:
            if isinstance(n, ast.Dict) and any(
                    isinstance(k, ast.Constant) and k.value == "pass"
                    and isinstance(v, ast.Constant) and v.value is True
                    for k, v in zip(n.keys, n.values)):
                found += 1
                break
    return found


def test_the_number_of_checks_that_cannot_fail_does_not_grow():
    """These are statements, not tests.  Lower the ceiling when some are replaced."""
    total = sum(_unconditional_checks(p) for p in LEDGER.glob("*.py"))
    assert total <= 631


def test_probe_baseline_names_real_probes_and_records_verdicts():
    data = json.loads((LEDGER / "probe_verdict_baseline.json").read_text())
    probes = data["probes"]
    for name in [*probes, *data["not_covered"], *data["exit_only"]]:
        assert (LEDGER / f"{name}.py").is_file(), name
    assert any(v == "verdict_class: K_5_FROM_BULK_DIMENSION"
               for v in probes["k5_origin_probe"]["verdicts"])
    for record in probes.values():
        assert set(record) == {"exit", "basis", "verdicts", "flags", "false"}
    # Probes that only have an exit code to compare are declared, not hidden.
    assert data["exit_only"] == sorted(
        n for n, r in probes.items() if r["basis"] == "exit_only")
