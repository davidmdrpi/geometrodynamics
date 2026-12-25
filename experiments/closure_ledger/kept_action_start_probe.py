#!/usr/bin/env python
"""What does the neck keep if the wave starts alone? Exploratory, not registered, and added after the review.

In the registered runs the packet is a common swing that already contains a part of the detector. Here it is the first
wave alone, and the detector is empty. Results: docs/kept_action.md. Necks and runs are those of kept_action_probe.py.

- ``alone``: packets of 0.1, 0.3 and 1 b^3. With 0.3 b^3 and the phase 0 the volume grows up to the size 3.5.
- ``other_masses``: other masses of the vector, over the one that the last test would have tuned.

    OPENBLAS_NUM_THREADS=1 python -m experiments.closure_ledger.kept_action_start_probe
"""

from __future__ import annotations

from experiments.closure_ledger.kept_action_limits_probe import MASSES, brief
from experiments.closure_ledger.kept_action_probe import (
    FAR, LARGE, MIDDLE, NECKS, OTHER_MASSES, PHASES, SMALL, WINDOW)
from experiments.closure_ledger.light_beams_limits_probe import explore, save


def run_probe() -> dict:
    jobs = {}
    for n in NECKS:
        for J in (SMALL, MIDDLE, LARGE):
            for phase, angle in PHASES.items():
                last = FAR if (J, phase) == (MIDDLE, "0") else WINDOW[1]
                jobs[("alone", *n, J, phase)] = (brief, (*n, J, angle), {"alone": True, "last": last})
        for J, masses in ((MIDDLE, OTHER_MASSES.values()), (LARGE, MASSES)):
            for m in masses:
                jobs[("other_masses", *n, J, m)] = (brief, (*n, J), {"alone": True, "lighter": m})
    return explore(jobs)


if __name__ == "__main__":
    raise SystemExit(save(run_probe(), "kept_action_start"))
