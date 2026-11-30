"""Extend the #380 standing shell and match transmitted flux on its ingoing cones."""
import argparse
import json
from pathlib import Path

import numpy as np

from .fixed_tube import FixedTube, tube_reading
from .fixed_tube_tail import sphere_sample
from .fixed_tube_tail_analysis import fit
from .kruskal_shell import Patch, interior
from .kruskal_shell_probe import interpolate
from .subgap_neck import exact_clock

OUT = Path(__file__).resolve().parents[1] / 'runs/20261130_cold_transmission'
WINDOWS = ((880, 1000), (1000, 1120), (1120, 1240), (1240, 1360))


def exterior(cells, vacuum, end, inner_fraction, out):
    load = 0. if vacuum else .005
    tube = FixedTube(.01, load, cells, inner_fraction=inner_fraction)
    sphere = []

    def observe(time, state, geometry):
        sphere.append(sphere_sample(tube, time, state, geometry))

    segment, checks, travel = tube.evolve(end, .32, observer=observe)
    clock = np.array([tube_reading(p, r, tube.R, travel) for p, r in segment[:, :2]],
                     dtype=float)
    path = out / f'feed_{cells}_{load}.npz'
    np.savez_compressed(path, segment=segment, clock=clock, sphere=np.array(sphere))
    (out / f'exterior_{cells}_{load}.json').write_text(json.dumps(checks, indent=2)+'\n')


def null_observables(theta, radius, k, dv_dp):
    """Convert the null field partial and mass transport to the sphere clock."""
    if np.any(dv_dp <= 0) or not np.all(np.isfinite(dv_dp)):
        raise ArithmeticError('invalid clock Jacobian')
    if np.any(radius <= 0) or np.any(k <= 0):
        raise ArithmeticError('invalid characteristic radius or expansion ratio')
    return theta / (radius**1.5 * dv_dp), theta**2 / (3*k*dv_dp)


def analyze(cells, vacuum, stride, out):
    load = 0. if vacuum else .005
    with np.load(out / f'feed_{cells}_{load}.npz') as feed:
        segment, clock, sphere = feed['segment'][::stride], feed['clock'][::stride], feed['sphere']
    model = Patch(load, .01)
    history = interior(model, segment)
    finite = np.isfinite(clock)
    v = clock[finite]
    p = segment[finite, 0]
    if not np.all(np.diff(v) > 0):
        raise ArithmeticError('nonmonotone tube clock')
    dv = np.gradient(v, p, edge_order=2)
    # history = [tau, U_acc, mass_integral, p, r, U, lapse, mass,
    #            radial_mass, acceleration, net_mass_rate, symmetry, theta, zeta, k, residual]
    ray_derivative, ray_flux = null_observables(segment[finite, 6], segment[finite, 1],
                                               segment[finite, 5], dv)
    center_derivative, center_flux = null_observables(history[finite, 12], history[finite, 4],
                                                     history[finite, 14], dv)
    traces = dict(sphere=sphere[:, :2], ray=np.column_stack((v, ray_derivative)),
                  center=np.column_stack((v, center_derivative)))
    rates = {}
    for location, trace in traces.items():
        rows = []
        for start, end in WINDOWS:
            row = dict(start=start, end=end)
            if start < trace[0,0] or end > trace[-1,0]:
                row['status'] = 'uncovered'
            else:
                amplitude = trace[(trace[:,0]>=start) & (trace[:,0]<=end),1]
                if (len(amplitude)<3 or not np.isfinite(amplitude).all()
                        or np.any(amplitude==0) or np.any(np.diff(np.signbit(amplitude)))):
                    row['status'] = 'invalid_signed_window'
                else:
                    row.update(fit(trace, start, end, model.ref['kappa'][0]), status='ok')
            rows.append(row)
        rates[location] = rows
    events = []
    turn = model.ref['turn_tau']
    for fraction in (.99, .995, .999):
        tau = fraction*turn
        if tau > history[-1,0]:
            events.append(dict(fraction=fraction, reached=False))
            continue
        h = interpolate(history[:,0], history, tau)
        if not p[0] <= h[3] <= p[-1]:
            raise ArithmeticError('event has no sphere-time match')
        vacuum_speed = exact_clock(model.ref, [tau])[0][1]
        events.append(dict(fraction=fraction, reached=True, tau=tau, p=h[3],
                           v_R=np.interp(h[3],p,v), r=h[4], U=h[5], Uvac=vacuum_speed,
                           delta_U=h[5]-vacuum_speed, U_acc=h[1], mass=h[7],
                           radial_mass=h[8], integrated_mass=h[2],
                           center_mass_flux=np.interp(h[3],p,center_flux)))
    suffix=f'{cells}_{load}_{stride}'
    np.savez_compressed(out/f'cone_{suffix}.npz', v_R=v, p=p, dv_dp=dv, ray=ray_derivative,
                        center=center_derivative, ray_flux=ray_flux, center_flux=center_flux,
                        tau=history[finite,0], U=history[finite,5], mass=history[finite,7])
    summary=dict(cells=cells, load=load, stride=stride, terminal_tau=history[-1,0],
                 terminal_v_R=v[-1], kappa=model.ref['kappa'], events=events, rates=rates)
    (out/f'summary_{suffix}.json').write_text(json.dumps(summary, indent=2, allow_nan=False)+'\n')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('cells', type=int)
    parser.add_argument('--vacuum', action='store_true')
    parser.add_argument('--replay-only', action='store_true')
    parser.add_argument('--stride', type=int, choices=(1,2), default=1)
    parser.add_argument('--domain', choices=('original', 'prefix', 'extended'), default='original')
    args = parser.parse_args()
    out = OUT if args.domain == 'original' else OUT / args.domain
    end = 1280. if args.domain == 'prefix' else 1440.
    inner_fraction = .0001 if args.domain == 'extended' else .002
    out.mkdir(parents=True, exist_ok=True)
    if not args.replay_only:
        exterior(args.cells, args.vacuum, end, inner_fraction, out)
    analyze(args.cells, args.vacuum, args.stride, out)
