#!/usr/bin/env python
"""Run the closure-ledger probes and compare their verdicts with a baseline.

Most probes are not named in any test, so a change to a shared module can reverse a
published verdict without failing CI.  That happened after PR #271.  This script
runs probes in a temporary copy of the checkout and compares, for each one, the exit
code, the verdict class and the names of failing checks.

    python scripts/check_probe_verdicts.py                      # every baseline probe
    python scripts/check_probe_verdicts.py --shard 1/6 --jobs 4 # one part
    python scripts/check_probe_verdicts.py --only k5_origin_probe
    python scripts/check_probe_verdicts.py --only k5_origin_probe --update

`--update` rewrites the baseline for the probes it ran.  Review that diff the way you
would review a changed result.  A probe that reaches the time limit is reported and
fails the run; it is never counted as unchanged.
"""

from __future__ import annotations

import argparse
import json
import os
import shutil
import subprocess
import sys
import tempfile
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
LEDGER = Path("experiments") / "closure_ledger"
BASELINE = ROOT / LEDGER / "probe_verdict_baseline.json"


def signature(payloads: list[dict]) -> dict:
    """The parts of a probe's JSON output that carry its conclusion."""
    verdicts, failing, count = [], [], 0
    for data in payloads:
        if isinstance(data.get("verdict_class"), str):
            verdicts.append(data["verdict_class"])
        for check in data.get("tests") or data.get("checks") or []:
            if not isinstance(check, dict):
                continue
            result = check.get("pass", check.get("passed"))
            if result in ("True", "False"):   # numpy booleans written as text
                result = result == "True"
            if isinstance(result, bool):
                count += 1
                if not result:
                    failing.append(str(check.get("name") or check.get("id")))
    return {"verdict_class": sorted(set(verdicts)), "checks": count,
            "failing": sorted(failing)}


def read_payloads(directories: list[Path]) -> list[dict]:
    payloads = []
    for directory in directories:
        for path in sorted(directory.glob("*.json")):
            try:
                data = json.loads(path.read_text())
            except ValueError:
                continue
            if isinstance(data, dict):
                payloads.append(data)
    return payloads


def run_probe(name: str, checkout: Path, timeout: float) -> dict:
    env = dict(os.environ, OPENBLAS_NUM_THREADS="1", MPLBACKEND="Agg",
               PYTHONDONTWRITEBYTECODE="1", PYTHONPATH=str(checkout))
    runs = checkout / LEDGER / "runs"
    before = {p.name for p in runs.iterdir()}
    start = time.time()
    try:
        done = subprocess.run([sys.executable, "-m", f"experiments.closure_ledger.{name}"],
                              cwd=checkout, env=env, timeout=timeout,
                              stdin=subprocess.DEVNULL, capture_output=True, text=True)
        code, tail = done.returncode, done.stderr[-600:]
    except subprocess.TimeoutExpired:
        code, tail = "timeout", ""
    stem = name.removesuffix("_probe")
    new = [p for p in runs.iterdir() if p.name not in before
           and p.name.split("_", 1)[-1].removesuffix("_probe") == stem]
    return {"exit": code, **signature(read_payloads(new)),
            "_seconds": round(time.time() - start, 1), "_stderr": tail}


def public(record: dict) -> dict:
    return {k: v for k, v in record.items() if not k.startswith("_")}


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--only", nargs="+", default=None)
    parser.add_argument("--shard", default="1/1", help="K/N, for example 2/6")
    parser.add_argument("--jobs", type=int, default=2)
    parser.add_argument("--timeout", type=float, default=900.0)
    parser.add_argument("--update", action="store_true")
    args = parser.parse_args()

    baseline = json.loads(BASELINE.read_text())
    probes = baseline["probes"]
    names = args.only or sorted(probes)
    part, parts = (int(v) for v in args.shard.split("/"))
    if not 1 <= part <= parts:
        parser.error("--shard must be K/N with 1 <= K <= N")
    names = names[part - 1::parts]
    missing = [n for n in names if not (ROOT / LEDGER / f"{n}.py").is_file()]
    if missing:
        parser.error(f"no such probe: {', '.join(missing)}")

    with tempfile.TemporaryDirectory() as tmp:
        checkout = Path(tmp) / "checkout"
        shutil.copytree(ROOT, checkout,
                        ignore=shutil.ignore_patterns(".git", "__pycache__", ".pytest_cache"))
        with ThreadPoolExecutor(max_workers=args.jobs) as pool:
            results = dict(zip(names, pool.map(
                lambda n: run_probe(n, checkout, args.timeout), names)))

    changed = 0
    for name, record in results.items():
        expected = probes.get(name)
        if public(record) == expected:
            continue
        changed += 1
        print(f"CHANGED {name} ({record['_seconds']} s)\n  baseline: {expected}\n"
              f"  now:      {public(record)}")
        if record["_stderr"] and record["exit"] != 0:
            print("  stderr: " + record["_stderr"].strip().replace("\n", "\n          "))
    print(f"{len(results) - changed} of {len(results)} probes match the baseline")
    if args.update:
        timeouts = [n for n, r in results.items() if r["exit"] == "timeout"]
        probes.update({n: public(r) for n, r in results.items() if n not in timeouts})
        baseline["probes"] = dict(sorted(probes.items()))
        BASELINE.write_text(json.dumps(baseline, indent=1, ensure_ascii=False) + "\n")
        print(f"baseline updated; {len(timeouts)} timed-out probes left as they were")
        return 1 if timeouts else 0
    return 1 if changed else 0


if __name__ == "__main__":
    raise SystemExit(main())
