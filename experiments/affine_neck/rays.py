"""Reconstruct a radial ray on the signed meridian from the Galerkin states."""
import json

import numpy as np
from scipy.interpolate import CubicSpline, make_interp_spline

from experiments.incoming_neck.launch import space
from geometrodynamics.bulk.null_beam import affine, propagate
from geometrodynamics.waves.vortex_energy import change
from geometrodynamics.waves.vortex_packet import K, Packet

SHIFTS = (-.02, 0., .02)


def along(t, states, centre):
    """Read the metric and physical stress along x=t-centre. The static
    coordinate routines take positive distance from the axis on each side.
    """
    p, coord = space()
    b = p["b"]
    side = np.where(t < centre, -1., 1.)
    x = abs(t-centre)
    ell = coord.ell(x*coord.speed)
    f = p["fields"](ell)
    N, W, R = f["N"], f["W"], f["R"]
    # Remove the positive-radius clamp of the static BVP at its tiny inner cutoff.
    W = np.where(ell < 3e-5*b, ell, W)
    k = (2*np.arange(states.shape[-1])+np.array(Packet.odd, int)[:, None])*coord.speed
    angle = k[None, :, :]*x[:, None, None]
    basis = np.cos(angle)
    q, v = change(states, -1).transpose(1, 0, 2, 3)
    project = lambda matrix, coefs: np.einsum("ijk,ijk->ji", matrix, coefs)
    y = project(basis, q)
    rate = project(basis, v)
    dx = project(-k*np.sin(angle), q)
    d = rate+side*dx
    lapse = N*np.exp(y[0])
    radius = R*np.exp(y[2])
    circle = W*np.exp(y[1])*side
    # T contracted on ∂t + side ∂|x|. W multiplies z and the vortex
    # deviation before differentiation. Cancel W'/W analytically.
    mag = np.exp(-y[1])*(side*N*(f["B"]+2*f["dW"]*y[4])+W*d[4])
    sigma = d[3]+side*N*f["dchi"]
    vortex = W*d[5]+side*N*(f["dg"]+f["dW"]*y[5])
    matter = (mag**2+f["wound"]*sigma**2+vortex**2
              + K*(d[6]**2+(d[7]/(p["mass_vector"]*radius**3))**2))
    s = affine(t, lapse, centre, b)
    h = matter*(b*CubicSpline(t, lapse)(centre)/lapse**2)**2
    return s, radius/b, circle/b, h


def beam(folder, n, sign, shift):
    plus = json.loads((folder/f"175_{n}_1.json").read_text())
    u = plus["when"]+shift
    with np.load(folder/f"175_{n}_{sign}.npz") as data:
        t, clock, curve = data["t"], data["clock"], data["C"]
    centre = float(CubicSpline(clock, t, extrapolate=False)(u))
    axis_C = float(CubicSpline(clock, curve, extrapolate=False)(u))
    modes = np.load(folder/f"{n}_{sign}.npy", mmap_mode="r")
    t = t[:len(modes)]
    keep = abs(t-centre) <= .20
    s, r, w, h = along(t[keep], modes[keep], centre)
    a = make_interp_spline(s, r, k=5)(s, 2)/r
    result = propagate(s, a, h, r, w)
    result["length_check"] = from_lengths(s, r, w)
    return dict(n=n, sign=sign, shift=shift, u=u, centre=centre, axis_C=axis_C, **result)


def quiet():
    """Exploratory check on D without either packet or its compensator."""
    t = np.arange(401)*.001
    z = np.zeros((len(t), 2, 8, 8))
    s, r, w, h = along(t, z, .2005)
    return propagate(s, make_interp_spline(s, r, k=5)(s, 2)/r, h, r, w)


def collect(folder, grids, signs):
    pulses = []
    for path in sorted(folder.glob("*.json")):
        row = json.loads(path.read_text())
        with np.load(path.with_suffix(".npz")) as d:
            # Keep the resolved neighbourhood of the two maxima.
            mask = (d["clock"] >= .5) & (d["clock"] <= .59)
            row["peak_trace"] = np.stack([d["clock"][mask], d["C"][mask]], axis=1).tolist()
        pulses.append(row)
    beams = [beam(folder, n, sign, shift) for n, _ in grids for sign in signs for shift in SHIFTS]
    dense = [beam(folder/"dense", 384, sign, shift) for sign in signs for shift in SHIFTS]
    return dict(pulses=pulses, beams=beams, dense=dense, quiet=quiet())


def from_lengths(s, r, w):
    """Independent exit calculation using only the two signed coordinates.

    For the circle, subtract the double pole and add back its known finite
    primitive jump. A symmetric interpolation spans the removed neighbourhood.
    """
    from scipy.integrate import simpson

    def exit_length(z, polar):
        p = make_interp_spline(s, z, k=5)
        grid = np.linspace(-.5, .5, 2001)
        if polar:
            keep = abs(grid) >= .015
            x = grid[keep]
            regular = 1/p(x)**2-1/x**2
            integral = simpson(make_interp_spline(x, regular, k=5)(grid), x=grid)-4
        else:
            integral = simpson(1/p(grid)**2, x=grid)
        return float(p(.5)*(1/p(-.5)-p(-.5, 1)*integral))

    return [exit_length(r, False), exit_length(w, True)]
