"""Sample the scalar at fixed areal radius on the #379 exterior."""
import argparse
import gzip
from pathlib import Path

import numpy as np

from .fixed_tube import FixedTube

OUT = Path(__file__).resolve().parents[1] / 'runs/20261129_fixed_tube_tail'


def sphere_sample(tube, time, state, geometry):
    """Scalar coordinate-time derivative and mass gain at the fixed sphere."""
    _, lapse, normal_derivative, _, _ = geometry
    radial_derivative, _, mass = state
    derivative = lapse * (normal_derivative + tube.w * radial_derivative)
    return time, np.interp(tube.R, tube.r, derivative), np.interp(tube.R, tube.r, mass)


def evolve(gap, cells):
    tube = FixedTube(gap, .005, cells)
    timeseries = []

    def measure(time, state, geometry):
        timeseries.append(sphere_sample(tube, time, state, geometry))

    end, spacing = (165., .05) if gap == .05 else (880., .16)
    segment, diagnostics, _ = tube.evolve(end, spacing, observer=measure)
    OUT.mkdir(parents=True, exist_ok=True)
    outputs = (
        ('sphere', timeseries, 'v_R,dpsi_dv_R,delta_mu_R'),
        ('ray', segment, 'label,r,log_minus_nu,zeta,delta_mu,k,theta'),
    )
    for name, values, header in outputs:
        with (OUT / f'{name}_{gap}_{cells}.csv.gz').open('wb') as raw:
            with gzip.GzipFile(fileobj=raw, mode='wb', mtime=0, filename='') as compressed:
                np.savetxt(compressed, values, delimiter=',', fmt='%.17g', header=header)
    print(gap, cells, diagnostics, flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('gap', type=float, choices=[.05, .01])
    parser.add_argument('cells', type=int)
    args = parser.parse_args()
    evolve(args.gap, args.cells)
