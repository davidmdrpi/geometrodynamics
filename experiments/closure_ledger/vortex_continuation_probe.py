"""Construct and certify local analytic data centred on the two #442 replays."""

import json
from pathlib import Path

import numpy as np

from experiments.closure_ledger import vortex_regularity_probe as reg
from geometrodynamics.bulk.vortex_continuation import certificate, delay_intervals, margins, potentials

ROOT = reg.ROOT
SOURCE = ROOT/"runs/20261227_vortex_regularity_probe"


def centre(n, T, state):
    """Freeze 14 significant digits as exact decimals, with N, R replacing logs at zero."""
    q, v = state[:, :, :5].copy()
    q[7, 1:] /= T
    v[7] /= T
    q[:3, 0] = np.exp(q[:3, 0])
    q[2, 0] = .1/2**19

    def rows(a):
        return [[format(x, ".13e") for x in row] for row in a]

    return dict(grid=n, T=format(T, ".13e"), positions=rows(q), velocities=rows(v))


def replay(p, n):
    data = json.loads((SOURCE/f"slices_{n}.json").read_text())
    incoming, _ = reg.inputs(p, data, reg.parent(n))
    disk = reg.Disk(p, reg.fit(*incoming, 8)[0], incoming[1])
    states, _ = disk.integrate(reg.RADII[1:], .05)
    scale = -1/states[6, 1, 2, 0]
    state = states[21].copy()
    T = disk.clock(state)*scale
    state[1] *= scale
    state *= (.001*scale**2/(9*T))**np.arange(9)
    return centre(n, T, state)


def assess(data):
    case = (96, 128).index(data["grid"])
    proof = margins(case)
    check = certificate(data, case)
    return dict(data=data, margins={k: float(v) for k, v in proof.items()},
                integrals=list(map(float, potentials(case, True))),
                limits={k: float(v) for k, v in delay_intervals(data, case).items()},
                entry={k: float(v) for k, v in check.items()},
                positive=all(x > 0 for x in proof.values()), certified=check["slack"] > 0)


def main(out):
    p, _ = reg.focus.opening.setup()
    rows = [assess(replay(p, n)) for n in (96, 128)]
    out.mkdir(parents=True, exist_ok=True)
    result = dict(local=rows, original_launch_certified=False)
    (out/"probe.json").write_text(json.dumps(result, indent=1, allow_nan=False)+"\n")


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=ROOT/"runs/vortex_continuation_probe")
    main(parser.parse_args().out)
