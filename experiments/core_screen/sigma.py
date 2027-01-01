"""Matched passive sigma evolutions on the measured and modified metrics."""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.integrate import simpson

from experiments.turnaround.flux import interpolate
from experiments.turnaround.history import GRIDS, opening, turn_time
from experiments.turnaround.mesh import Grid, Packet

CUTS = ((.15, .05), (.20, .05), (.30, .05), (.40, .05), (.20, .25))
CONTROLS = ("tangent", "frozen", "null")


def background(grid, model, data, x):
    """Fields are log area (regularized by x), log N/R and chi, then rates and gradients."""
    if (not opening.accurate(data["err"]) or data["n"] != model.n
            or abs(data["turn"]-turn_time(model.n, data["period"])) > 1e-10):
        raise ValueError("parent mismatch")
    bg, f, df = grid.matrices(model, x)
    _, odd, dodd = grid.matrices(model, x, True)
    states = data["states"][:, :, :4]
    q = np.stack([states[:, :, 1]+3*states[:, :, 2],
                  states[:, :, 0]-states[:, :, 2], states[:, :, 3]], axis=2)
    table = np.concatenate((q@f.T, q@df.T), axis=1)
    table[:, :2, 2] = q[:, :, 2]@odd.T
    table[:, 2:, 2] = q[:, :, 2]@dodd.T
    n, w, r = (bg[k] for k in ("N", "W", "R"))
    scale = np.divide(w, x, out=n.copy(), where=x > 0)
    table[:, 0] += np.array([np.log(scale*r**3), np.log(n/r), bg["chi"]])
    # Keep the full 1/x term off axis. At the pole use the regular Laplacian.
    table[:, 2, 0] += n*(bg["dW"]/w+3*bg["dR"]/r)
    table[:, 2, 2] += n*bg["dchi"]
    table[:, 2:, :, 0] = 0
    return table.reshape(len(states), 12, len(x)).transpose(1, 0, 2)


def taper(x):
    z = np.clip((x-.05)/.05, 0., 1.)
    return (1-z)**4*(1+4*z+10*z*z+20*z**3), -140*z**3*(1-z)**3/.05


def derivative(y, dx):
    q = np.pad(y, ((0, 0), (2, 2)), mode="reflect")
    first = (q[:, :-4]-q[:, 4:]+8*(q[:, 3:-1]-q[:, 1:-3]))/(12*dx)
    second = (-q[:, :-4]-q[:, 4:]+16*(q[:, 1:-3]+q[:, 3:-1])-30*y)/(12*dx**2)
    second[:, 0] *= 2
    return first, second


def measure(grid, m, data, cells):
    dx, dt = 1/cells, 1/(4*cells)
    x = np.arange(3*cells//4+1)*dx
    times = data["times"]
    if not np.all(np.diff(times) > 0):
        raise ValueError("parent times")
    table = background(grid, m, data, x)
    mask, slope = taper(x)
    switch = np.array([1., 1., 0.])[:, None]
    linear = np.array([1., 0., 0.])[:, None]

    def sample(t):
        return interpolate(times, table, np.full((1, len(x)), t))[:, 0].reshape(4, 3, -1)

    start = sample(0.)

    def rhs(t, state, bg):
        delta, speed = state
        (area, log_nr, chi), (at, _, ct), (ax, _, cx), _ = bg
        # Difference in log metric from the unmodified run.
        shift = start[0, 0]+t*linear*start[1, 0]-area
        gx = switch*(slope*shift+mask*(start[2, 0]+t*linear*start[3, 0]-ax))
        gt = switch*mask*(linear*start[1, 0]-at)
        potential = switch*mask*(start[0, 1]+t*linear*start[1, 1]-log_nr)
        grad, lap = derivative(delta, dx)
        trig = (np.expm1(2*potential)*np.sin(2*(chi+delta))
                +2*np.cos(2*chi+delta)*np.sin(delta))
        acc = (lap+(ax+gx)*grad-(at+gt)*speed+gx*cx-gt*ct
               -1.5*np.exp(2*log_nr)*trig)
        acc[:, -2:] = 0
        return np.array([speed, acc])

    watch = np.rint(np.array([c[0] for c in CUTS])*cells).astype(int)
    records = []
    state = np.zeros((2, 3, len(x)))
    current = start
    steps = round(.45/dt)
    for i in range(steps+1):
        t = i*dt
        ct, cx = current[1, 2, watch], current[2, 2, watch]
        factor = -m.F*x[watch]*np.exp(current[0, 0, watch])
        vt, vx = state[1][:, watch], derivative(state[0], dx)[0][:, watch]
        actual = factor*ct*cx
        difference = factor*vt*vx
        excess = actual-factor*(ct+vt)*(cx+vx)
        records.append(np.array([np.broadcast_to(actual, excess.shape), excess, difference]))
        if i == steps:
            break
        middle = sample(t+dt/2)
        last = sample(t+dt)
        k1 = rhs(t, state, current)
        k2 = rhs(t+dt/2, state+dt*k1/2, middle)
        k3 = rhs(t+dt/2, state+dt*k2/2, middle)
        k4 = rhs(t+dt, state+dt*k3, last)
        state += dt/6*(k1+2*k2+2*k3+k4)
        current = last
    records = np.array(records)
    rows = []
    for i, (cut, width) in enumerate(CUTS):
        lo, hi = round(cut/dt), round((cut+width)/dt)
        window = records[lo:hi+1, :, :, i]
        actual, excess, quadratic = simpson(window, dx=dt, axis=0)
        early = records[:round((cut-.12)/dt), 1, :, i]
        rows.append(dict(x=cut, width=width, actual=actual[0], excess=excess.tolist(),
                         quadratic=quadratic.tolist(), early=max(abs(early).flat),
                         peak=max(abs(window[:, 0]).flat)))
    return dict(n=m.n, cells=cells, rows=rows)


def run(root):
    p, _ = opening.setup()
    grid = Grid(p)
    rows = []
    for n in GRIDS:
        m = Packet(p, n)
        with np.load(root/f"run{n}.npz") as data:
            for cells in ([200, 400, 800] if n in (96, 128) else [400]):
                entry = measure(grid, m, data, cells)
                rows.append(entry)
                print(n, cells, entry["rows"][-1], flush=True)
    return rows


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("root", type=Path)
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    args.out.write_text(json.dumps(run(args.root), indent=2, allow_nan=False)+"\n")
