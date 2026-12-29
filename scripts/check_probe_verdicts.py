#!/usr/bin/env python
"""Run the closure-ledger probes and compare their verdicts with a baseline.

Most probes are not named in any test, so a change to a shared module can reverse a
published verdict without failing CI.  That happened after PR #271.  This script
runs probes in a temporary copy of the checkout and compares, for each one, the exit
code, the verdict text and every true/false flag in its output.  Measured numbers are
not compared.  Probes whose output has neither verdict nor flag are listed separately:
for those only the exit code is checked.

    python scripts/check_probe_verdicts.py                      # every baseline probe
    python scripts/check_probe_verdicts.py --shard 1/8 --jobs 4 # one part
    python scripts/check_probe_verdicts.py --only k5_origin_probe
    python scripts/check_probe_verdicts.py --only k5_origin_probe --update

`--update` rewrites the baseline for the probes it ran.  Review that diff the way you
would review a changed result.  A probe that reaches the time limit is reported and
fails the run; it is never counted as unchanged.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import re
import shutil
import subprocess
import sys
import tempfile
import time
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from queue import Queue

ROOT = Path(__file__).resolve().parents[1]
LEDGER = Path("experiments") / "closure_ledger"
BASELINE = ROOT / LEDGER / "probe_verdict_baseline.json"


VERDICT_KEY = re.compile(r"verdict|classification|conclusion|assessment|outcome"
                         r"|(^|_)(status|result)$", re.IGNORECASE)
MAX_FALSE_PATHS = 40
MEASURED = re.compile(r"[-+\u2212]?\d+(?:\.\d+(?:[eE][-+\u2212]?\d+)?|[eE][-+\u2212]?\d+)")
BOOLEAN = {"True": True, "False": False}       # numpy booleans written as text


def normalise(text: str) -> str:
    """Verdict text without measured numbers; long text is shortened with a hash.

    Decimals are masked because they differ between platforms.  Integers stay, so
    "9/9 passed" and "8/9 passed" are different verdicts.
    """
    text = " ".join(MEASURED.sub("#", text).split())
    if len(text) <= 100:
        return text
    return f"{text[:80]}... [{hashlib.sha256(text.encode()).hexdigest()[:10]}]"


def signature(payloads: list, reports: list[str] = ()) -> dict:
    """The parts of a probe's output that carry its conclusion.

    Walks the whole JSON payload, whatever its layout.  Every string at or
    below a verdict-like key and every boolean counts.  ``false`` maps the path of each flag that
    is false to how often it is; ``flags`` is the number of booleans, so a flip in either
    direction changes the signature.  Rows of a list are identified by name if they
    have one.  If the JSON holds no verdict text, the verdict section of the Markdown
    report is used.  ``basis`` is ``exit_only`` when the output has neither.
    """
    verdicts: set[str] = set()
    false: Counter = Counter()
    flags = 0

    def walk(node, path: str, key: str) -> None:
        nonlocal flags
        if isinstance(node, str) and node in BOOLEAN:
            node = BOOLEAN[node]
        if isinstance(node, bool):
            flags += 1
            if not node:
                false[path] += 1
        elif isinstance(node, dict):
            for child, value in node.items():
                inherited = key if VERDICT_KEY.search(key) else str(child)
                walk(value, f"{path}.{child}" if path else str(child), inherited)
        elif isinstance(node, list):
            for value in node:
                name = value.get("name") if isinstance(value, dict) else None
                walk(value, f"{path}[{name if isinstance(name, str) else ''}]", key)
        elif isinstance(node, str) and (VERDICT_KEY.search(key) or path == "label"):
            verdicts.add(f"{path}: {normalise(node)}")

    for data in payloads:
        walk(data, "", "")
    if not verdicts:
        for report in reports:
            for section in re.findall(r"^#+[^\n]*verdict[^\n]*\n(.*?)(?=^#|\Z)", report,
                                      re.IGNORECASE | re.MULTILINE | re.DOTALL):
                verdicts.add(f"report: {normalise(section)}")
    if len(false) > MAX_FALSE_PATHS:             # candidate scans: count per column
        grouped: Counter = Counter()
        for path, count in false.items():
            grouped[re.sub(r"\[.*\]", "[]", path)] += count
        false = grouped
    basis = "verdict" if verdicts else "flags" if flags else "exit_only"
    return {"basis": basis, "verdicts": sorted(verdicts), "flags": flags,
            "false": dict(sorted(false.items()))}


def read_outputs(files: list[Path], stdout: str = "") -> tuple[list, list[str]]:
    """JSON payloads and text reports.  Standard output is used if no JSON was written."""
    payloads, reports = [], []
    for path in sorted(files):
        if path.suffix == ".json":
            try:
                payloads.append(json.loads(path.read_text()))
            except ValueError:
                payloads.append({"status": "INVALID_JSON"})
        elif path.suffix == ".md":
            reports.append(path.read_text())
    if not payloads and "{" in stdout:
        try:
            payloads.append(json.loads(stdout[stdout.index("{"):]))
        except ValueError:
            pass
    return payloads, reports or [stdout]


def snapshot(directory: Path) -> dict[Path, tuple[int, int]]:
    return {p: (p.stat().st_mtime_ns, p.stat().st_size)
            for p in directory.rglob("*") if p.is_file()}


def run_probe(name: str, checkout: Path, timeout: float) -> dict:
    """Run one probe in ``checkout``, which no other probe may use meanwhile.

    Its output is every file it created or rewrote under ``runs``.  Some probes make a
    new time-stamped directory and others overwrite a fixed one.
    """
    env = dict(os.environ, OPENBLAS_NUM_THREADS="1", MPLBACKEND="Agg",
               PYTHONDONTWRITEBYTECODE="1", PYTHONPATH=str(checkout))
    runs = checkout / LEDGER / "runs"
    before = snapshot(runs)
    start = time.time()
    out = ""
    try:
        done = subprocess.run([sys.executable, "-m", f"experiments.closure_ledger.{name}"],
                              cwd=checkout, env=env, timeout=timeout,
                              stdin=subprocess.DEVNULL, capture_output=True, text=True)
        code, tail, out = done.returncode, done.stderr[-600:], done.stdout
    except subprocess.TimeoutExpired:
        code, tail = "timeout", ""
    after = snapshot(runs)
    written = [p for p in after if before.get(p) != after[p]]
    record = {"exit": code, **signature(*read_outputs(written, out)),
              "_seconds": round(time.time() - start, 1), "_stderr": tail}
    restore(checkout, written + [p for p in before if p not in after])
    return record


def restore(checkout: Path, files: list[Path]) -> None:
    """Undo a probe's writes.  Some probes read the latest archive of another one, so
    leftovers would make a result depend on the order of the run."""
    for path in files:
        original = ROOT / path.relative_to(checkout)
        if original.is_file():
            path.parent.mkdir(parents=True, exist_ok=True)
            shutil.copy2(original, path)
        else:
            path.unlink(missing_ok=True)


def public(record: dict) -> dict:
    return {k: v for k, v in record.items() if not k.startswith("_")}


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--only", nargs="+", default=None)
    parser.add_argument("--shard", default="1/1", help="K/N, for example 2/8")
    parser.add_argument("--jobs", type=int, default=2)
    parser.add_argument("--timeout", type=float, default=3600.0, help="seconds for one probe")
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
        free: Queue = Queue()                    # one checkout per worker
        for worker in range(args.jobs):
            checkout = Path(tmp) / f"checkout{worker}"
            shutil.copytree(ROOT, checkout, ignore=shutil.ignore_patterns(
                ".git", "__pycache__", ".pytest_cache"))
            free.put(checkout)

        def job(name: str) -> dict:
            checkout = free.get()
            try:
                record = run_probe(name, checkout, args.timeout)
            finally:
                free.put(checkout)
            print(f"{name}: exit {record['exit']}, {record['basis']}, "
                  f"{record['_seconds']} s", file=sys.stderr, flush=True)
            return record

        with ThreadPoolExecutor(max_workers=args.jobs) as pool:
            results = dict(zip(names, pool.map(job, names)))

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
    exit_only = sorted(n for n, r in results.items() if r["basis"] == "exit_only")
    print(f"{len(results) - len(exit_only)} compared by verdict or flags; "
          f"{len(exit_only)} by exit code only: {', '.join(exit_only) or 'none'}")
    if args.update:
        timeouts = [n for n, r in results.items() if r["exit"] == "timeout"]
        probes.update({n: public(r) for n, r in results.items() if n not in timeouts})
        baseline["probes"] = dict(sorted(probes.items()))
        baseline["exit_only"] = sorted(n for n, r in probes.items()
                                       if r["basis"] == "exit_only")
        BASELINE.write_text(json.dumps(baseline, indent=1, ensure_ascii=False) + "\n")
        print(f"baseline updated; {len(timeouts)} timed-out probes left as they were")
        return 1 if timeouts else 0
    return 1 if changed else 0


if __name__ == "__main__":
    raise SystemExit(main())
