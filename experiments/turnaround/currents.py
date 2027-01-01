"""Exploratory decomposition of the local stress, including support fields."""
import argparse
import json
from pathlib import Path

import numpy as np

from geometrodynamics.waves.vortex_packet import Packet, K
from .flux import CUTS, WINDOWS, gauss, interpolate
from .history import GRIDS, opening
from .mesh import Grid

NAMES = ("sigma", "maxwell", "vortex", "scalar", "dual")


def currents(y, v, dx, vx, F, m2):
    """Return integrated-over-orbit outward powers per unit angular volume, in Einstein units."""
    s, w, r = y[:3]
    st, wt, rt = v[:3]
    sx, wx, rx = dx[:3]
    area = np.exp(w+3*r)
    weights = np.array([np.full_like(s, F), np.exp(-2*w), np.ones_like(s),
                        np.full_like(s, K), K*np.exp(-6*r)/m2])
    matter = -area*weights*v[3:]*dx[3:]
    # Independent momentum constraint combination.
    metric = area*(vx[1]+3*vx[2]-sx*(wt+3*rt)-st*(wx+3*rx)+wx*wt+3*rx*rt)
    return matter, metric


def sigma_density(y, v, gradient, background_gradient, coupling):
    """Sigma model at unit winding on S3, including the angular gradient energy."""
    s, w, r, chi = y
    st, wt, rt, ct = v
    factor = coupling*np.exp(w+3*r)
    rate = wt+3*rt
    angular = 3*np.exp(2*(s-r))*np.sin(chi)**2
    work = factor/2*(rate*(gradient**2-ct**2)+(rate+2*(st-rt))*angular)
    # e - j on u=constant.
    energy = factor/2*((ct+gradient)**2+angular)
    static_part = -factor*ct*background_gradient
    return energy, work, static_part


def sigma_budget(grid, m, seed, order):
    x, wx = gauss(0., CUTS[-1], order)
    g, f, _ = grid.matrices(m, x)
    _, odd, dodd = grid.matrices(m, x, True)
    q = seed["states"][:, :, :4]
    fields = q@f.T
    fields[:, :, 3] = q[:, :, 3]@odd.T
    table = np.concatenate([fields.reshape(len(q), 8, order),
                            (q[:, 0, 3]@dodd.T)[:, None]], axis=1).transpose(1, 0, 2)
    rows = []
    for a, b in WINDOWS:
        u, wu = gauss(a, b, order)
        z = interpolate(seed["times"], table, np.r_[a, b, u][:, None]+x)
        z[:3] += np.log([g["N"], g["W"], g["R"]])[:, None, :]
        z[3] += g["chi"]
        static = g["N"]*g["dchi"]
        energy, work, _ = sigma_density(z[:4], z[4:8], z[8]+static, static, m.F)
        initial, final = energy[:2]@wx
        rows.append(dict(initial=initial, final=final, work=wu@work[2:]@wx))
    return rows


def summarize(grid, m, seed, order):
    x = np.array(CUTS)
    g, f, df = grid.matrices(m, x)
    _, odd, dodd = grid.matrices(m, x, True)
    N, W = g["N"], g["W"]
    wx = N*g["dW"]/W
    src = seed["states"]
    q, qx = src@f.T, src@df.T
    q[:, :, 3:5] = src[:, :, 3:5]@odd.T
    qx[:, :, 3:5] = src[:, :, 3:5]@dodd.T
    table = np.concatenate((q, qx), axis=1).reshape(len(src), 32, len(x)).transpose(1, 0, 2)
    rows = []
    budgets = sigma_budget(grid, m, seed, order)
    for a, b in WINDOWS:
        u, weight = gauss(a, b, order)
        y, v, dx, vx = interpolate(seed["times"], table, u[:, None]+x).reshape(4, 8, order, len(x))
        y[:3] += np.log([N, W, g["R"]])[:, None, :]
        dx[:3] += np.array([g["dN"], wx, N*g["dR"]/g["R"]])[:, None, :]
        y[3] += g["chi"]
        dx[3] += N*g["dchi"]
        dx[4] = N*W*g["B"]+W**2*(dx[4]+2*wx*y[4])
        dx[5] = N*g["dg"]+W*(dx[5]+wx*y[5])
        v[4] *= W**2
        v[5] *= W
        matter, metric = currents(y, v, dx, vx, m.F, m.m2)
        powers = weight@matter
        _, _, cross = sigma_density(y[:4], v[:4], dx[3], N*g["dchi"], m.F)
        rows.append(dict(sigma=budgets[len(rows)], static_part=(weight@cross).tolist(),
                         canonical=powers.tolist(), proper=(weight@(matter*np.exp(-y[0]))).tolist(),
                         metric=(weight@metric).tolist(),
                         defect=(weight@abs(metric-matter.sum(axis=0))).tolist()))
    return dict(order=order, windows=rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("root", type=Path)
    args = parser.parse_args()
    p, _ = opening.setup()
    grid = Grid(p)
    records = []
    for n in GRIDS:
        m = Packet(p, n)
        with np.load(args.root/f"run{n}.npz") as seed:
            records.append(dict(n=n, measures=[summarize(grid, m, seed, k) for k in (20, 40)]))
    (args.root/"currents.json").write_text(json.dumps(records, indent=2, allow_nan=False)+"\n")
