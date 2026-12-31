"""Registered numerical gates for first exits, angular receivers and caustics."""
import numpy as np

from .background import ENERGY, WEAK
from .fan import Q


def monitor(row, end):
    t = np.asarray(row["trace"])
    size = round(end*200)+1
    if (t.shape[1:] != (6,) or not np.isfinite(t).all()
            or not np.allclose(t[:, 0], np.arange(len(t))/200, rtol=0., atol=1e-10)
            or np.min(t[:, 3:]) < 0):
        raise ValueError("invalid monitor")
    errors = t[:size, 3:].max(axis=0)
    launch = (0 < row["reserve"] <= 1 and 0 <= row["flux"] < 1e-10
              and abs(row["energy"]/(ENERGY[row["case"]]*WEAK)-1) < 1e-8)
    return dict(valid=bool(launch and len(t) >= size and max(errors) < 1e-6),
                errors=errors.tolist(), end=float(t[-1, 0]))


def continuation(rows):
    common = min(len(row["trace"]) for row in rows)
    t = np.array([row["trace"][:common] for row in rows])
    diff = np.abs(t[0, :, 1:3]-t[1, :, 1:3]).max(axis=1)
    valid = (t[:, :, 3:].max(axis=(0, 2)) < 1e-6) & (diff < .001)
    last = int(np.logical_and.accumulate(valid).sum())-1
    if last < 0:
        return None
    return dict(end=t[0, last, 0], max_log_difference=diff[:last+1].max(),
                max_log_excursion=np.abs(t[:, :last+1, 1:3]).max(axis=(0, 1)).tolist(),
                values=t[:, last, 1:3].tolist())


def intervals(direction):
    edges = np.r_[0, np.flatnonzero(np.diff(direction))+1, len(direction)]
    return [dict(start=float(Q[i]), end=float(Q[j-1]), count=int(j-i), sign=int(direction[i]),
                 middle=int((i+j-1)//2)) for i, j in zip(edges[:-1], edges[1:]) if direction[i]]


def summary(a, end):
    if a.shape != (len(Q), 6) or not np.isfinite(a).all():
        raise ValueError("invalid fan")
    side, time, crossing, phi, gain, error = a.T
    if not (np.isin(side, [-1, 0, 1]).all() and np.all(np.where(side == 0, time == -1,
            (time > 0) & (time <= end))) and np.all((crossing == -1) | ((crossing > 0)
            & (crossing <= np.where(side == 0, end, time)))) and np.all((side != -1) | (crossing > 0))
            and np.min(phi) > 0 and np.min(gain) > 0 and np.min(error) >= 0):
        raise ValueError("invalid events")
    return dict(exits=intervals(side), through=int((side < 0).sum()),
                returned=int((side > 0).sum()), pending=int((side == 0).sum()),
                crossed_then_returned=int(((side > 0) & (crossing > 0)).sum()),
                crossed=int((crossing > 0).sum()), max_energy_error=float(error.max()))


def compare(runs, angular, end, valid=True):
    """Shape is grid, sign (+ then −), ray, observable."""
    a = np.asarray(runs)
    if a.shape[:2] != (2, 2):
        raise ValueError("need two pairs")
    maps = [[summary(r, end) for r in pair] for pair in a]
    side, t, _, phi, _, err = np.moveaxis(a, -1, 0)
    agreed = np.all((side != 0) & (t <= end-.005) & (err < 1e-5), axis=(0, 1))
    agreed &= (side[0] == side[1]).all(axis=0) & (abs(t[0]-t[1]) <= .002).all(axis=0)
    if angular:
        mu = np.cos(phi)
        agreed &= ((side < 0) & (abs(mu) > .001)).all(axis=(0, 1))
        agreed &= (abs(phi[0]-phi[1]) < .0001).all(axis=0)
        agreed &= (np.sign(mu[0]) == np.sign(mu[1])).all(axis=0)
        target = np.sign(mu[1])
    else:
        target = side[1]
    switches = agreed & (target[0] != target[1])
    groups = intervals(np.where(switches, target[0], 0))
    result = dict(count=int(switches.sum()), eligible=int(agreed.sum()), groups=groups, maps=maps,
                  passed=any(g["count"] >= 5 for g in groups) if valid and err.max() < 1e-5 else None)
    if groups:
        i = max(groups, key=lambda g: g["count"])["middle"]
        result.update(q=float(Q[i]), example=a[1, :, i].tolist(),
                      max_time_change=float(abs(t[0]-t[1])[:, switches].max()),
                      max_angle_change=float(abs(phi[0]-phi[1])[:, switches].max()))
    return result


def control(pair):
    plus, minus = pair
    return bool(np.array_equal(plus[:, 0], minus[:, 0]) and
                np.max(abs(plus[:, 1]-minus[:, 1])) <= 1e-7 and
                np.max(abs(plus[:, 3]-minus[:, 3])) <= 1e-7)


def circles(data):
    z = np.asarray(data)
    if z.shape != (2, 2, 2, 31, 3) or not np.isfinite(z).all():
        raise ValueError("incomplete circle series")
    root, error, length = np.moveaxis(z, -1, 0)
    if (np.min(root) <= -.5 or np.max(root) > 1 or np.min(length) <= 0 or np.min(error) < 0
            or np.max(error) >= 1e-4 or np.max(abs(root[:, 0]-root[:, 1])) >= 1e-4):
        return dict(P4=None, P5=None)
    strong, weak = root[:, :, 1]-root[:, :, 0]
    resolved = abs(strong[1]) > np.maximum(1e-7, 5*abs(strong[1]-strong[0]))
    p4 = False if (resolved & (strong[1] < 0)).any() else (True if resolved.all() else None)
    norms = np.linalg.norm(strong, axis=1)
    if np.min(norms) == 0:
        return dict(P4=p4, P5=None)
    ratios = np.linalg.norm(strong-175*weak, axis=1)/norms
    p5 = bool(max(ratios) < .15) if abs(ratios[0]-ratios[1]) < .01 else None
    return dict(P4=p4, P5=p5, ratios=ratios.tolist(), unresolved=np.flatnonzero(~resolved).tolist(),
                maximum_orbit_error=float(error.max()), gaps=strong[1].tolist())
