"""Measure finite-window scalar decay and independently vary interior ray spacing."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import json

import numpy as np

from .fixed_tube_probe import OUT as PARENT
from .fixed_tube_tail import OUT
from .kruskal_shell import Patch, interior
from .kruskal_shell_probe import interpolate
from .subgap_neck import exact_clock

WINDOWS = ((.50, .65), (.65, .80), (.80, 1.), (.70, 1.), (.90, 1.))


def load_trace(kind, gap, cells):
    path = OUT / f'{kind}_{gap}_{cells}.csv.gz'
    return np.loadtxt(path if path.exists() else path.with_suffix(''), delimiter=',')


def sphere(gap, cells):
    return load_trace('sphere', gap, cells)


def fit(trace, start, end, kappa):
    take = (trace[:, 0] >= start) & (trace[:, 0] <= end)
    v, signal = trace[take, :2].T
    if len(v) < 3:
        raise ValueError('insufficient samples in fit window')
    signed = signal[np.isfinite(signal) & (signal != 0.)]
    crossings = int(np.count_nonzero(np.diff(np.signbit(signed))))
    if crossings or len(signed) != len(signal):
        return dict(start=start, end=end, alpha=None, beta=None, r2=None,
                    samples=len(signal), zero_crossings=crossings, log_rmse=None,
                    intercept=None, status='invalid_signed_window')
    logamp = np.log(abs(signal))
    slope, intercept = np.polyfit(v, logamp, 1)
    residual = logamp - (intercept + slope * v)
    variance_sum = np.sum((logamp - logamp.mean())**2)
    return dict(start=start, end=end, alpha=-slope, beta=-slope/kappa,
                zero_crossings=int(np.count_nonzero(np.diff(np.signbit(signal)))),
                samples=len(v),
                r2=1-np.sum(residual**2)/variance_sum if variance_sum > 0 else None,
                log_rmse=np.sqrt(np.mean(residual**2)), intercept=intercept)


def replay(spec):
    gap, cells, stride = spec
    ray = load_trace('ray', gap, cells)
    segment = ray[::stride]
    if segment[-1, 0] < ray[-1, 0]:
        segment = np.vstack([segment, ray[-1]])
    model = Patch(.005, gap)
    history = interior(model, segment)
    turn = model.ref['turn_tau']
    clocks = [1.4, .99*turn] if gap == .05 else [.5*turn, .75*turn, 1.4, .99*turn]
    vacuum = exact_clock(model.ref, clocks)
    events = []
    for tau, (_, vacuum_speed) in zip(clocks, vacuum):
        event = interpolate(history[:, 0], history, tau)
        _, acc_speed, flux_mass, label, _, speed, _, mass, inward_mass, *_ = event
        events.append(dict(tau=tau, label=label, ray_mass=np.interp(label, ray[:, 0], ray[:, 4]),
                           U=speed, Uvac=vacuum_speed, delta_U=speed-vacuum_speed,
                           mass=mass, mass_inward=inward_mass, mass_flux=flux_mass, U_acc=acc_speed))
    return dict(gap=gap, cells=cells, ray_spacing=segment[1, 0]-segment[0, 0], events=events)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--workers', type=int, default=4)
    args = parser.parse_args()
    fits, cases = [], []
    for gap, name, grids in ((.05, 'warm', (768, 1536)), (.01, 'cold', (768, 1536, 3072))):
        kappa = Patch(.005, gap).ref['kappa'][0]
        # Keep the parent 1536-cell checkpoint fixed across exterior grids.
        parent = json.loads((PARENT / f'{name}.json').read_text())
        cap = parent[2]['events'][-1]['v_at_fixed_tube']
        for cells in grids:
            trace = sphere(gap, cells)
            windows = [(a*cap, b*cap) for a, b in WINDOWS] + [(cap, trace[-1, 0])]
            fits.append(dict(gap=gap, cells=cells, kappa=kappa, cap=cap,
                             fits=[fit(trace, a, b, kappa) for a, b in windows]))
            cases.extend((gap, cells, stride) for stride in ((2,) if gap == .05 else (1, 2, 4)))
    with ProcessPoolExecutor(args.workers) as pool:
        replays = list(pool.map(replay, cases))
    (OUT / 'analysis.json').write_text(json.dumps(dict(fits=fits, replays=replays),
                                                  indent=2, allow_nan=False)+'\n')


if __name__ == '__main__':
    main()
