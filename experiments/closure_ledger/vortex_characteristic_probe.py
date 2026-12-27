"""Conditional coefficient checks for the electric characteristic estimate."""

import json
from dataclasses import asdict
from pathlib import Path

import numpy as np

from experiments.closure_ledger import vortex_focus_probe as focus
from geometrodynamics.bulk.vortex_characteristic import Hypotheses, diagnostic, estimate

ROOT = Path(__file__).parent
WIDTHS = (6, 10)


class Capture:
    """Save local reconstruction inputs from the nineteenth halving onward."""

    def __init__(self):
        self.rows = []

    def __call__(self, m, y, v, dt, event):
        if self.rows or event == 21:
            width = max(WIDTHS)
            self.rows.append(np.r_[dt, m.spacing, m.tip[0]@y[1], m.tip[0]@y[2],
                                   y[[0, 1, 2, 6, 7], :width].ravel(),
                                   v[[1, 2, 7], :width].ravel()])


def analyse(p, row, points, hyp):
    start = row["events"][6]  # b/16, same normalization as #436 and #437
    expected = row["steps"]-int(row["trace"][row["events"][21]["index"]][0])+1
    if (points.shape != (expected, 4+8*max(WIDTHS)) or not np.isfinite(points).all()
            or np.any(points[:, :2] <= 0) or np.any(np.diff(points[:, 3]) >= 0)
            or not np.allclose(points[[0, -1], 3], -np.log(2)*np.array([19, 22]), atol=1e-9, rtol=0)):
        raise ValueError("missing, unordered or nonfinite observation")
    T = np.exp(points[:, 2]-start["w"]+3*(points[:, 3]-np.log(start["radius"])))/(-start["rt"])
    samples = points[:, 4:].reshape(len(points), 8, max(WIDTHS))
    checks = []
    for width in WIDTHS:
        terms, coeff, drive, ratio = diagnostic(p, T, points[:, 1], samples, width)
        energy = sum(terms)
        passed = (T[0] <= hyp.T0 and energy <= hyp.energy and max(coeff) <= hyp.coefficients
                  and max(drive) <= hyp.drive and hyp.drive_growth >= 0)
        checks.append(dict(width=width, initial_terms=terms.tolist(), initial_energy=energy,
                           max_coeff=max(coeff), max_drive=max(drive), inside=bool(passed)))
    return dict(n=row["n"], variant=row["variant"], samples=expected, T0=T[0],
                min_cell_over_disk=min(ratio), max_cell_over_disk=max(ratio),
                first_cell_over_disk=ratio[0], diagnostics=checks)


def assemble(p, records):
    hyp = Hypotheses()
    results = []
    for phase in (0, 1):
        group = [(r, x) for r, x in records if int(r["n"] > 100) == phase]
        check = focus.judge([r for r, _ in group])
        if check["verified"] != focus.RADII or check["extra"] != (phase == 0):
            raise ValueError("failed parent comparison")
        results.extend(analyse(p, r, x, hyp) for r, x in group)
    return dict(hypotheses=asdict(hyp), bound=estimate(hyp), reconstructions=results,
                continuum_verified=False)


def save(p, records, out):
    data = assemble(p, records)
    out.mkdir(parents=True, exist_ok=True)
    (out/"probe.json").write_text(json.dumps(data, indent=2, allow_nan=False)+"\n")


def main(out):
    p, modes = focus.opening.setup()
    records = []
    for n in (80, 96, 112, 128):
        model, seed = focus.reconstruct(p, modes, n)
        for key in (["coarse"] if n in (80, 112) else ["fine", "buffer", "zoom"]):
            capture = Capture()
            row = focus.follow(model, seed, key+("_extra" if n < 100 else ""), observer=capture)
            if row["reason"] != "complete":
                raise ArithmeticError("incomplete continuation")
            row["reduced"] = focus.reduction(row, p)
            records.append((row, np.asarray(capture.rows)))
    save(p, records, out)


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=Path("runs/vortex_characteristic_probe"))
    main(parser.parse_args().out)
