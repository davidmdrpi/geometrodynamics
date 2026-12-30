"""Original #435 exchange packets, independent of the quiet-collar runs."""
import json
from pathlib import Path

import numpy as np
from scipy.integrate import simpson

from experiments.closure_ledger import second_flux_vortex_probe as static
from experiments.closure_ledger.vortex_push_probe import background
from experiments.closure_ledger.vortex_return_probe import ReturnTrial, accurate
from geometrodynamics.waves.vortex_packet import K, Modes

CASES = ((.70, .520, "first"), (.80, .3353, "more flux"))


def prepare(case):
    flux, part, name = case
    p = background(part, name)
    p['q2'] = flux*p['b']**4
    modes = Modes(p, 56)
    p['mass_vector'] = modes.mass
    return p, modes


def compare(trial, size, sign):
    data, states = trial.evolve(size, 0, sign)
    row = trial.analyze(data, states)
    trace = np.asarray(row.pop("trace"))
    if row["stopped"]:
        raise ValueError("short exchange")
    model = trial.model
    amplitudes = np.array([abs(model.amplitudes(y, v)) for y, v in states])
    pk = np.max(amplitudes, axis=0)

    def at(t):
        i, = np.flatnonzero(trace[:, 0] == t)
        return dict(tip=trace[i, 4]-trace[0, 4], circle=trace[i, 2]-trace[0, 2],
                    wave_fraction=trace[i, 12], packet_ratio=trace[i, 14],
                    amplitudes=amplitudes[i].tolist())

    window = trace[trace[:, 0] >= 1.75]
    end = trace[trace[:, 0] <= 2]
    return dict(size=size, sign=sign, n=model.n, dt=row["dt"], passed=bool(accurate(row)),
                errors=row['errors'], split_error=row['split_error'], initial=amplitudes[0].tolist(),
                T=at(1), twice=at(2), peak_amplitudes_225=pk.tolist(),
                mean_tip=2*simpson(window[:, 4]-trace[0, 4], x=window[:, 0]),
                peak_circle=max(abs(end[:, 2]-trace[0, 2])))


def exchanges(case):
    p, modes = prepare(case)
    rows = []
    for n, dt in ((48, .038), (60, .026)):
        trial = ReturnTrial(p, modes, n, dt)
        for size in (.0001, .001):
            for sign in (1, -1):
                rows.append(compare(trial, size, sign))
    return dict(flux=case[0], part=case[1], time=modes.time, mass=modes.mass,
                frequencies=modes.tone[:2].tolist(), rows=rows)


if __name__ == "__main__":
    for case in CASES:
        target = Path(__file__).with_name(f'exchange_{int(case[0]*100)}.json')
        target.write_text(json.dumps(exchanges(case), indent=2, allow_nan=False)+'\n')
