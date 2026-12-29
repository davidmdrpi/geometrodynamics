"""Recheck the corrected fits separately and together with #447 and #448."""
import json
from pathlib import Path
from tempfile import TemporaryDirectory

from experiments.vortex_energy import handoff

HERE = Path(__file__).parent
late = handoff.replay.late


def groups(p, phase):
    prior = handoff.previous(p, phase)
    fresh = []
    for path, target in ((HERE.parent/"vortex_energy", prior), (HERE, fresh)):
        records = json.loads((path/"handoff.json").read_text())
        for row in records:
            if row["phase"] != phase:
                continue
            if row["first_failure"] is not None or not handoff.replay.opening.accurate(row["maxima"]):
                raise ValueError("incoming failure")
            for fit in row["fits"]:
                late.closed_core(fit["data"])
                target.append(fit)
    if len(fresh) != 4:
        raise ValueError("incomplete smooth transfers")
    return fresh, prior+fresh


def verify():
    p, _ = handoff.setup()
    with TemporaryDirectory() as tmp:
        binary = late.build(tmp)
        for phase in (0, 1):
            for combined, rows in enumerate(groups(p, phase)):
                for power in (5, 6):
                    result = late.verify(binary, rows, phase, power, smooth=bool(phase and combined))
                    yield dict(combined=bool(combined), **result)


if __name__ == "__main__":
    print(json.dumps(list(verify()), indent=2, allow_nan=False))
