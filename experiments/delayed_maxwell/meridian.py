"""The complete signed meridian with periodic, source-free radiation."""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.integrate import cumulative_trapezoid
from scipy.interpolate import CubicSpline
from scipy.sparse import coo_matrix

from . import ports
from .ports import bg, ex, RATE
from .kernel import evolve

CENTERS = (.50, .85)
TIMES = (4, 6, 8)
NAMES = ("plus", "minus", "raised", "static")


def static_travel(intervals=8192):
    """Post hoc carrier group travel times. These are not causal bounds."""
    p, coord = ex.space()
    x = np.linspace(0, np.pi/(2*coord.speed), intervals+1)
    fields = p["fields"](coord.ell(x*coord.speed))
    ratio = ex.Q*(fields["N"]/fields["R"])/ex.reference()[2]
    t = cumulative_trapezoid(1/np.sqrt(1-ratio**2), x, initial=0.)
    period = 4*t[-1]
    face = np.interp(.30, x, t)
    return dict(period=float(period), exterior=float(period-2*face),
                from_centers=(period-face-np.interp(CENTERS, x, t)).tolist())


def periodic(cells, outer, length):
    """Join four reflected quarters. The north pole is the middle node."""
    a, ma, ka = ex.mesh(cells//2, .15)
    b, mb, kb = ex.mesh(outer, (length-.30)/2)
    half = np.r_[a[:-1]+.15, b+(length+.30)/2]
    half[[0, len(a)-1, -1]] = 0., .30, length
    count = len(half)-1
    n = 4*count
    mass = np.zeros(n)
    cut = len(a)-1
    chunks = []
    for pole in (0, 2*count):
        for sign in (-1, 1):
            for start, m, k in ((0, ma, ka), (cut, mb, kb)):
                nodes = (pole+sign*(start+np.arange(len(m)))) % n
                mass[nodes] += m
                c = k.tocoo()
                chunks.append((nodes[c.row], nodes[c.col], c.data))
    i, j, vals = map(np.concatenate, zip(*chunks))
    stiff = coo_matrix((vals, (i, j)), shape=(n, n)).tocsr()
    x = np.r_[half[:-1]-2*length, -half[:0:-1], half[:-1], 2*length-half[:0:-1]]
    index = abs((np.arange(n)+count) % (2*count)-count)
    left, right = 2*count-cut, 2*count+cut
    frac = np.zeros(n)
    frac[left+1:right] = 1.
    frac[[left, right]] = ma[-1]/(ma[-1]+mb[0])
    ends = np.tile(ka[-1, -9:].toarray()[0, ::-1], (2, 1))
    return (x, mass, stiff), half, index, (left, right, frac, ends)


def initial(grid, log_f):
    """The same pair of Cauchy data for every driver."""
    x, mass, k = grid
    p, coord = ex.space()
    w = np.sqrt(RATE)*ex.reference()[2]/ex.Q
    # Integrate only where k is real and the incident data have support.
    points = np.linspace(.30, 1.05, 4097)
    g = p["fields"](coord.ell(points*coord.speed))
    wave = CubicSpline(points, np.sqrt(w*w-RATE*(g["N"]/g["R"])**2))
    phase = wave.antiderivative()
    data = np.zeros((2, len(x), 4))
    for i, c in enumerate(CENTERS):
        use = abs(x-c) < .20
        z = x[use]
        a = np.pi*(z-c)/.4
        shape = np.cos(a)**4
        grad = -10*np.pi*np.cos(a)**3*np.sin(a)
        carrier = np.exp(-1j*(phase(z)-phase(c)))
        t = np.array([shape*carrier, (grad*wave(z)/w-1j*w*shape)*carrier])
        data[:, use, 2*i] = t.real
        data[:, use, 2*i+1] = t.imag
        u, v = data[:, :, 2*i:2*i+2]
        energy = .5*np.sum(u*(k@u)+mass[:, None]*(v*v+RATE*np.exp(2*log_f[:, None])*u*u))
        data[:, :, 2*i:2*i+2] /= np.sqrt(energy)
    return data


def metrics(rec):
    _, left, right, work, energy, back, incoming, work_in, inside = rec.transpose(1, 0, 2)
    overall = np.abs(energy-1-work)
    collar = np.abs(inside+left+right-back-incoming-work_in)
    if max(abs(energy[0]-1)) > 1e-10 or np.max(abs(inside[0])) > 1e-10:
        raise ValueError("initial energy")
    return dict(global_error=overall.max(axis=0).tolist(), collar_error=collar.max(axis=0).tolist(),
                samples=rec[np.array(TIMES)*1000, 1:, :].transpose(2, 0, 1).tolist())


def run(root, name, grid):
    n, cells, steps = grid
    length = np.pi/(2*ex.space()[1].speed)
    line, quarter, index, cuts = periodic(cells, 192 if cells == 80 else 288, length)
    optical = ports.optical(root, name, n, quarter)
    start = initial(line, optical[0, 0, index])
    record = evolve(line, optical, index, steps, closed=(*cuts, start))
    row = dict(name=name, n=n, length=length, **metrics(record))
    (root/f"ring_{name}_{n}.json").write_text(json.dumps(row, allow_nan=False))
    print(name, n, row["global_error"], row["collar_error"], flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("root", type=Path)
    parser.add_argument("--workers", type=int, default=2)
    args = parser.parse_args()
    bg.checks(args.root)
    ports.launch(args.root, args.workers, run, NAMES)
