"""Whole-sphere axial impulse of the centered port and its test-mouth drift."""
import argparse
import json
from pathlib import Path

import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.integrate import cumulative_trapezoid, solve_ivp

from . import chase_bridge as bridge


def axial_components(radius, mu):
    return -mu, np.cos(radius) * np.sqrt(1 - mu**2)


def axial_gradient(field, radius, mu):
    radial, polar = axial_components(radius, mu)
    return radial * field[2] + polar * field[3]


def traction(field, radius, mu):
    psi, time, radial, angular = field
    pressure = (time**2 - radial**2 - angular**2 - psi**2) / 2
    return radial * axial_gradient(field, radius, mu) - mu * pressure


def stored(t, radius, port, nodes, weights):
    """Axial field momentum in excess of the incident solution."""
    value = 0.
    for lo, hi in ((0., bridge.B), (bridge.B, radius)):
        r = (lo + (hi-lo) * (1+nodes)/2)[:, None]
        inc, sec = bridge.sphere_fields(t, r, nodes, 0., [(1., 0.)], port)
        # The spherical secondary has zero integrated axial self-momentum.
        density = -(inc[1] * axial_gradient(sec, r, nodes)
                    + sec[1] * axial_gradient(inc+sec, r, nodes))
        value += np.pi * (hi-lo) * weights @ (np.sin(r[:, 0])**2 * (density @ weights))
    return value / bridge.ENERGY


def measure(mode, dt, n):
    t = np.linspace(0., 3.1, round(3.1/dt)+1)
    nodes, weights = leggauss(n)
    waves = [(1., 0.)]
    port = bridge.Port(t, 0., waves, mode)
    inward = np.zeros_like(t)
    force = np.zeros_like(t)
    for i in range(0, len(t), 256):
        part = slice(i, i+256)
        times = t[part, None]
        r = bridge.R
        inc, sec = bridge.sphere_fields(times, r, nodes, 0., waves, port)
        change = traction(inc+sec, r, nodes) - traction(inc, r, nodes)
        inward[part] = -2*np.pi*np.sin(r)**2 * (change @ weights)
        inc_shell = bridge.projected(times, bridge.B, nodes, 0., 1.,
                                     lambda time, d: bridge.free(time, d, 0.))
        force[part] = (-2*np.pi*np.sin(bridge.B)**2 * port.j[part]
                       * (axial_gradient(inc_shell, bridge.B, nodes) @ weights))
    impulse = cumulative_trapezoid(force, t, initial=0) / bridge.ENERGY
    flux_integral = cumulative_trapezoid(inward, t, initial=0) / bridge.ENERGY
    initial = stored(0., bridge.R, port, nodes, weights)
    rows = []
    for stop in (1.05, 1.15, 1.25, 1.45, 3.1):
        i = round(stop/dt)
        field_change = stored(t[i], bridge.R, port, nodes, weights) - initial
        delivered = flux_integral[i] - field_change
        rows.append(dict(t=stop, inward=flux_integral[i], field_change=field_change,
                         exterior_impulse=delivered, shell_impulse=impulse[i],
                         balance_error=delivered-impulse[i]))
    return t, impulse, rows


def drift(tracker, t, impulse, loading):
    """Feed the resolved shell impulse, cross-checked on the observer sphere, to A+."""
    frames = tracker.initial_frames("comoving")
    paths = [tracker.evolve(mouth, 1.e-12) for mouth in frames]
    def rhs(eta, state):
        p = loading * np.interp(eta-2.7, t, impulse, left=0.)
        a = tracker.scale(eta)
        return (tracker.speed(eta, p), a**2 / np.hypot(a, p))
    sol = solve_ivp(rhs, (tracker.START, tracker.STOP), (0., 0.), method="DOP853",
                    dense_output=True, max_step=.005, rtol=1.e-11, atol=1.e-14)
    if not sol.success:
        raise RuntimeError(sol.message)
    def positive_a(eta):
        angle, tau = sol.sol(eta)
        x, tangent = tracker.rotate_frame(frames[0].position[:, None],
                                          frames[0].tangent[:, None], angle)
        return np.vstack((x, tangent, tau))
    paths[0] = positive_a
    result = tracker.match(frames, paths)
    return dict(loading=loading, mirror_rad=result["mirror_position"],
                signed_final_rad=sol.y[0, -1], correct=result["correct_assignments"])


def run(tracker):
    result = {}
    for mode in ("off", "matched", "reflecting"):
        grids = []
        for dt, n in ((.001, 40), (.0005, 80)):
            t, impulse, rows = measure(mode, dt, n)
            grids.append(dict(dt=dt, n=n, balances=rows, tracker=[
                drift(tracker, t, impulse, load) for load in (0., .25, 1.)]))
        result[mode] = grids
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    # Use the pinned sibling checkout of PR 386 (see the report for PYTHONPATH).
    import two_pair_identity
    args.output.write_text(json.dumps(run(two_pair_identity), indent=2, allow_nan=False)+"\n")
