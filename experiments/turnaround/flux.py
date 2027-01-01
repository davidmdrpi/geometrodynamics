"""Native two-field energy passing a fixed orbit, with an outgoing-null budget."""
import argparse
import json
from pathlib import Path

import numpy as np

from geometrodynamics.waves.vortex_packet import Packet, MU, pull
from .history import opening, GRIDS
from .mesh import Grid

CUTS = [.05, .10, .15, .20]
WINDOWS = [(-.25, 0.), (0., .25)]


def gauss(a, b, n):
    x, w = np.polynomial.legendre.leggauss(n)
    return (b+a+(b-a)*x)/2, (b-a)*w/2


def density(y, v, px, bx, h, m2):
    """Return Hamiltonian, out, in, metric power, scalar current, flux current, proper power."""
    s, w, r, phi, pi = y
    st, wt, rt, pt, bt = v
    a, b = np.exp(w+3*r), np.exp(w-3*r)/m2
    U = a*np.exp(2*s)*MU*phi**2
    V = m2*b*np.exp(2*s)*(pi-h*phi)**2
    e = (a*(pt**2+px**2)+b*(bt**2+bx**2)+U+V)/2
    out = (a*(pt-px)**2+b*(bt-bx)**2)/4
    inc = (a*(pt+px)**2+b*(bt+bx)**2)/4
    work = ((wt+3*rt)*(U+a*(px**2-pt**2))+(wt-3*rt)*(V+b*(bx**2-bt**2))
            +2*st*(U+V))/2
    j, k = -a*pt*px, -b*bt*bx
    return np.array([e, out, inc, work, j, k, (j+k)*np.exp(-s)])


def interpolate(times, table, t):
    """Cubic in time around each query. Last index is the location."""
    i = np.searchsorted(times, t)
    if i.min() < 2 or i.max() > len(times)-2:
        raise ValueError("missing time stencil")
    nodes = [i+j for j in (-2, -1, 0, 1)]
    out = 0.
    for j in nodes:
        weight = np.ones_like(t)
        for k in nodes:
            if k is not j:
                weight *= (t-times[k])/(times[j]-times[k])
        out = out+weight*table[:, j, np.arange(t.shape[-1])]
    return out


class History:
    def __init__(self, grid, model, data):
        self.grid, self.model = grid, model
        self.h, self.m2 = pull(grid.p), grid.p["mass_vector"]**2
        self.times, self.states = data["times"], data["states"][:, :, [0, 1, 2, 6, 7]]
        if (not opening.accurate(data["err"]) or not np.all(np.diff(self.times) > 0)
                or self.states.shape != (len(self.times), 2, 5, model.n)):
            raise ValueError("failed parent coverage")

    def evaluate(self, x, t):
        """Tensor product of sample times per orbit and the specified orbits."""
        bg, f, df = self.grid.matrices(self.model, x)
        q = self.states.reshape(-1, 10, self.model.n)
        table = np.concatenate((q@f.T, q[:, 3:5]@df.T), axis=1)
        z = interpolate(self.times, table.transpose(1, 0, 2), t)
        z[:3] += np.log([bg["N"], bg["W"], bg["R"]])[:, None, :]
        return density(z[:5], z[5:10], z[10], z[11], self.h, self.m2)

    def measure(self, n):
        x, w = gauss(0, self.grid.end, 5*n)
        eturn = float(self.evaluate(x, 0*x[None, :])[0, 0]@w)
        windows = []
        for a, b in WINDOWS:
            u, weight = gauss(a, b, n)
            faces = np.array(CUTS)
            flux = self.evaluate(faces, u[:, None]+faces)/eturn
            crossing = weight@flux
            # Use the same times on each radius in u = t-x, not in t.
            totals = np.zeros(3)
            rows = []
            for j, right in enumerate(CUTS):
                x, w = gauss(CUTS[j-1] if j else 0., right, n)
                z = self.evaluate(x, np.r_[a, b, u][:, None]+x)/eturn
                initial, final = (z[0, :2]-z[4, :2]-z[5, :2])@w
                totals += [initial, final, weight@z[3, 2:]@w]
                _, out, inc, _, scalar, dual, local = crossing[:, j]
                rows.append(dict(x=right, initial=totals[0], final=totals[1], work=totals[2],
                                 out=out, inward=inc, net=scalar+dual,
                                 scalar=scalar, dual=dual, proper_over_turn=local))
            windows.append(rows)
        return dict(order=n, energy=eturn, windows=windows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("root", type=Path)
    args = parser.parse_args()
    p, _ = opening.setup()
    grid = Grid(p)
    records = []
    for n in GRIDS:
        with np.load(args.root/f"run{n}.npz") as data:
            run = History(grid, Packet(p, n), data)
            values = [run.measure(k) for k in (20, 40)]
            records.append(dict(n=n, incoming=data["err"].tolist(), turn=float(data["turn"]),
                                measures=values))
            print(n, values[-1]["energy"], flush=True)
            for window in values[-1]["windows"]:
                print([(round(r["net"], 7), r["initial"]-r["final"]+r["work"]-r["net"])
                       for r in window], flush=True)
    (args.root/"transport.json").write_text(json.dumps(records, indent=2, allow_nan=False)+"\n")
