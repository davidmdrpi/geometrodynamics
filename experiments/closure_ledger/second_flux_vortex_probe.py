"""Exploratory: can a field that is wound around the circle hold its size? The full equations, for some changes only.

This is not registered and gives no verdict. Results: docs/second_flux.md. Registered test: second_flux_probe.py.

The space of two_flux_space.py gets one more field, a complex scalar g(l) exp(i theta) / sqrt(kappa) with the potential
U = mass^2 (g^2 - v^2)^2 / (8 v^2) / kappa. It vanishes on both necks, so each of them carries a vortex. Its
field adds g'^2 + U / 2 to kappa R_ll, g^2 / W^2 + U / 2 to that of the circle, and U / 2 to the others. It takes the
place of a part of the second flux. I look only at changes that keep sphere and circle and do not twist the circle.

    OPENBLAS_NUM_THREADS=1 python -m experiments.closure_ledger.second_flux_vortex_probe
"""

from __future__ import annotations

import json
import math
from concurrent.futures import ProcessPoolExecutor
from datetime import datetime, timezone
from typing import Dict, List

import numpy as np
from scipy.integrate import solve_bvp
from scipy.interpolate import CubicSpline
from scipy.linalg import eig

from experiments.closure_ledger.second_flux_probe import HERE, pair
from geometrodynamics.bulk import two_flux_space

CASES = {"narrow neck": (0.05, 0.70, 3.0), "first": (0.10, 0.70, 3.0), "wide neck": (0.15, 0.70, 3.0),
         "more flux": (0.10, 0.80, 3.0), "heavier field": (0.10, 0.70, 5.0),         # b, q^2 / b^4, mass times b
         "heaviest field": (0.10, 0.70, 10.0)}
PARTS = np.round(np.arange(0.80, 0.295, -0.01), 2)        # P^2 / b^4 over that of one flat neck without the new field
TIP = 1e-3                                                               # start of the solution, in units of b


def potential(g, v, mass):
    """U and its two derivatives"""
    return (mass ** 2 * (g * g - v * v) ** 2 / (8 * v * v), mass ** 2 * g * (g * g - v * v) / (2 * v * v),
            mass ** 2 * (3 * g * g - v * v) / (2 * v * v))


def slopes(y, q2, p2, pull, wound, v, mass):
    """As in two_flux_space, with g and its slope as two more unknowns"""
    n, dn, W, dW, R, dR, chi, dchi, g, dg = y
    U, dU, _ = potential(g, v, mass)
    base = np.array(two_flux_space._slopes(None, y[:8], q2, p2, pull + U / 2, wound))
    base[3] = base[3] - g * g / W
    return np.vstack([base, [dg, g / W ** 2 + dU - dg * (dn + dW / W + 3 * dR / R)]])


class Space:
    """A closed space at rest with a vortex on each neck. ``near`` is a solution that is not far away."""

    FINER_START = False                                      # with one more term of the series around the neck

    def __init__(self, b: float, flux: float, part: float, mass: float, near: "Space" = None,
                 *, tip=TIP, tol=1e-7):
        self.tip = tip
        self.b, self.part, self.mass, one = b, part, mass / b, two_flux_space.two_numbers(flux, part)
        self.q2, self.p2 = flux * b ** 4, one["second"] * b ** 4
        top, x = math.asinh(1.6 / b), np.linspace(0, 1, 160)
        self.scale = np.array([1, 1 / b, b, 1, b, 1, b, 1, b * b, b])[:, None]
        self.place = lambda x, end: self.tip * b + (end - self.tip * b) * np.sinh(top * x) / math.sinh(top)
        self.where = lambda l: np.arcsinh((l - self.tip * b) / (self.end - self.tip * b) * math.sinh(top)) / top
        if near is None:                                     # the space without the vortex and with the full flux
            p = two_flux_space.static_space(b, flux)
            l = self.place(x, p["end"])
            v = one["circle"] * math.sqrt(one["light"] / 2)
            start = np.vstack([p["solution"](l), v * b * b * np.tanh(l / b), v * b / np.cosh(l / b) ** 2]) / self.scale
            numbers = [one["Lambda"] / 2, 3 - one["Lambda"] * b * b, v, p["end"]]
        else:
            x, start, numbers = near.found.x, near.found.y, near.found.p

        def equations(x, z, p):
            speed = (p[3] - self.tip * b) * top * np.cosh(top * x) / math.sinh(top)
            numbers = self.q2, self.p2, p[0] * b * b, p[1], p[2] * b * b, self.mass
            return speed * slopes(z * self.scale, *numbers) / self.scale

        def ends(first, last, p):                            # the slopes on the neck are those of a smooth space
            n, dn, W, dW, R, dR, chi, dchi, g, dg = first * self.scale[:, 0]
            _, en, _, eW, eR, edR, echi, _, _, eg = last * self.scale[:, 0]
            l, three, two = self.tip * b, 2 * self.q2 / b ** 6, self.p2 / b ** 6 / 4
            rest = p[0] * b * b + potential(0.0, p[2] * b * b, self.mass)[0] / 2
            bend = 2 / b ** 2 - rest - three + two - p[1] * math.sin(chi) ** 2 / b ** 2
            more = np.zeros(14)
            if self.FINER_START:                             # ln N = n2 l^2, W = l + W3 l^3, R = b (1 + R2 l^2), g also
                n2, R2 = (three + two - rest) / 4, bend / 4
                W3 = -((rest - three + 3 * two + dg * dg) / 2 + n2 + 3 * R2) / 3
                g3 = -dg * (2 * W3 + self.mass ** 2 / 4 + n2 + 3 * R2) / 4
                more[[0, 2, 3, 4, 7]] = l * l * np.array([n2, W3, 3 * W3, R2, 2 * g3 / b])
            return -more + np.array([n, (dn + (rest - three - two) * l / 2) * b, W / l - 1, dW - 1, R / b - 1,
                             dR - b * bend * l / 2, dchi - 1.5 * math.sin(chi) * math.cos(chi) * l / b ** 2,
                             (dg - g / l) / b, en, eW, edR, eR - 1, echi - math.pi / 2, eg / b])

        self.found = solve_bvp(equations, ends, x, start, p=numbers, tol=tol, max_nodes=20000)
        if not self.found.success:
            raise ValueError("no space at rest found: " + self.found.message)
        self.end = float(self.found.p[3])
        self.Lambda, self.wound, self.v = 2 * self.found.p[0] * b * b, float(self.found.p[1]), self.found.p[2] * b * b
        self.lapse = math.exp(-self.found.y[0, -1])

    def fields(self, l: np.ndarray) -> Dict[str, np.ndarray]:
        n, dn, W, dW, R, dR, chi, dchi, g, dg = self.found.sol(self.where(np.maximum(l, self.tip * self.b))) * self.scale
        U, dU, ddU = potential(g, self.v, self.mass)
        N = np.exp(n) * self.lapse
        return dict(N=N, dN=N * dn, W=W, dW=dW, R=R, dR=dR, chi=chi, dchi=dchi, H=math.sqrt(8 * self.q2) / R ** 3,
                    B=math.sqrt(self.p2) * np.exp(-n) / R ** 3, wound=self.wound, Lambda=self.Lambda,
                    g=g, dg=dg, U=U, dU=dU, ddU=ddU)

    def _points(self):
        """Places between the neck and the equator, with weights for integrals"""
        edges = np.concatenate([[self.tip * self.b], np.geomspace(0.2 * self.b, self.end, 14)])
        x, w = np.polynomial.legendre.leggauss(30)
        half = (np.diff(edges) / 2)[:, None]
        return (((edges[:-1] + edges[1:]) / 2)[:, None] + half * x).ravel(), (half * w).ravel()

    def support(self) -> List[float]:
        """What the second flux and the new field supply of ``integral of N W R^3 (rho + p_theta) = N(0) b^3``

        The space needs this along the circle, from the neck to the equator. The two shares have to add up to 1.
        """
        l, w = self._points()
        f = self.fields(l)
        volume = w * f["N"] * f["W"] * f["R"] ** 3 / (self.lapse * self.b ** 3)
        return [float(np.sum(volume * f["B"] ** 2)), float(np.sum(volume * (f["g"] / f["W"]) ** 2))]

    def errors(self) -> List[float]:
        """Of the equation that was not used, and of the relation in ``support``"""
        f = self.fields(self._points()[0])
        n, u, r = f["dN"] / f["N"], f["dW"] / f["W"], f["dR"] / f["R"]
        left = n * u + 3 * n * r + 3 * u * r + 3 * r * r - 3 / f["R"] ** 2
        right = (-f["Lambda"] - f["H"] ** 2 / 4 + f["B"] ** 2 / 2 + (f["dg"] ** 2 - (f["g"] / f["W"]) ** 2) / 2 - f["U"]
                 + f["wound"] * (f["dchi"] ** 2 - 3 * np.sin(f["chi"]) ** 2 / f["R"] ** 2) / 2)
        return [float(np.abs(left - right).max() * self.b ** 2), sum(self.support()) - 1]


def radial_changes(fields, b: float, end: float, mirror: int = 1, points: int = 70) -> np.ndarray:
    """All lambda = q^2 for changes that keep sphere and circle. Derived apart from closed_shapes, in another gauge.

    With ds^2 = exp(2 s) (-dt^2 + dx^2) + W^2 dtheta^2 + R^2 dOmega^2 all equations but the constraints are waves. False
    modes move at the speed 1 between fixed ends here, and do not grow. The unknowns are the changes of s, ln W, ln R,
    chi, ln(R^3 a' / W) with the potential a of the second flux, and g.
    """
    x = np.cos(np.pi * np.arange(points + 1) / points)
    c = np.r_[2, np.ones(points - 1), 2] * (-1.0) ** np.arange(points + 1)
    D = np.outer(c, 1 / c) / (x[:, None] - x + np.eye(points + 1))
    D = D - np.diag(D.sum(1))
    top, one, none = math.asinh(end / b), np.eye(points + 1), np.zeros((points + 1, points + 1))
    f = fields(np.maximum(b * np.sinh((1 - x) / 2 * top), 1e-5 * b))
    N, dot = f["N"], np.diag
    first = (-2 / top * N / (b * np.cosh((1 - x) / 2 * top)))[:, None] * D                         # d/dx
    second = first @ first
    circle, sphere, bend = N * f["dW"] / f["W"], N * f["dR"] / f["R"], N * f["dchi"]
    sn, cs, W2, R2, N2 = np.sin(f["chi"]), np.cos(f["chi"]), f["W"] ** 2, f["R"] ** 2, N ** 2
    h, B, F, Lambda = f["H"] ** 2 / 2, f["B"] ** 2, f["wound"], f["Lambda"]
    g, dg, U, dU, ddU = (f.get(name, 0 * x) for name in ("g", "dg", "U", "dU", "ddU"))
    plain, moves = second + dot(circle + 3 * sphere) @ first, N * dg
    pull_W = Lambda / 2 - h / 2 + 3 * B / 4 + g ** 2 / W2 + U / 2
    pull_R = 2 / R2 - Lambda / 2 - h / 2 - F * sn ** 2 / R2 + B / 4 - U / 2
    # B^2 changes by B^2 (2 p - 2 s - 6 r), in the order s, w, r, chi, p, g
    W_row = [dot(2 * N2 * pull_W - 1.5 * N2 * B), plain + dot(circle) @ first - dot(2 * N2 * g ** 2 / W2),
             3 * dot(circle) @ first + dot(N2 * (3 * h - 4.5 * B)), none, dot(1.5 * N2 * B),
             dot(N2 * (2 * g / W2 + dU / 2))]
    R_row = [dot(-2 * N2 * pull_R + 0.5 * N2 * B), dot(sphere) @ first,
             plain + 3 * dot(sphere) @ first + dot(N2 * (4 / R2 - 3 * h - 2 * F * sn ** 2 / R2 + 1.5 * B)),
             dot(2 * N2 * F * sn * cs / R2), dot(-0.5 * N2 * B), dot(N2 * dU / 2)]
    chi_row = [dot(-6 * N2 * sn * cs / R2), dot(bend) @ first, 3 * dot(bend) @ first + dot(6 * N2 * sn * cs / R2),
               plain - dot(3 * N2 * (cs ** 2 - sn ** 2) / R2), none, none]
    flux_row = [none, none, none, none, second + dot(circle - 3 * sphere) @ first, none]
    g_row = [dot(-2 * N2 * (g / W2 + dU)), dot(moves) @ first + dot(2 * N2 * g / W2), 3 * dot(moves) @ first,
             none, none, plain - dot(N2 * (1 / W2 + ddU))]
    s_row = [second + dot(N2 * (Lambda - h + U)), dot(circle) @ first,
             dot(N2 * (3 * h - 1.5 * B)) + 3 * dot(sphere) @ first, dot(F * bend) @ first, dot(N2 * B / 2),
             dot(N2 * dU / 2) + dot(moves) @ first]
    s_row = [s - (w - second * (j == 1)) / 2 - 1.5 * (r - second * (j == 2))
             for j, (s, w, r) in enumerate(zip(s_row, W_row, R_row))]
    left = np.array([s_row, W_row, R_row, chi_row, flux_row, g_row])
    right = np.einsum("ij,pq->ijpq", np.eye(6), one)
    right[4, 1], right[4, 2] = one, -3 * one
    for i in range(6):                                       # on the neck g is zero, and the others are even
        left[i, :, [0, -1]] = right[i, :, [0, -1]] = 0
        left[i, i, 0] = one[0] if i == 5 else D[0]
        left[i, i, -1] = D[-1] if (mirror > 0) != (i == 3) else one[-1]
    values = eig(left.transpose(0, 2, 1, 3).reshape(6 * (points + 1), -1),
                 right.transpose(0, 2, 1, 3).reshape(6 * (points + 1), -1), right=False)
    return values[np.isfinite(values) & (np.abs(values) < 1e6)]


def look(space: Space) -> Dict:
    """The two slow changes, over b^2, and the rates of all that grow, on two grids"""
    out = {"part": space.part, "Lambda": space.Lambda / space.b ** 2, "strength": space.v / space.b ** 2,
           "support": space.support()[0], "errors": space.errors()}
    for name, points in (("first", 60), ("second", 76)):
        values = radial_changes(space.fields, space.b, space.end, points=points)
        slow = values[(np.abs(values) > 1e-6) & (np.abs(values) < 5 * space.b ** 2)] / space.b ** 2
        q = np.sqrt(values[np.abs(values) > 1e-6].astype(complex))
        out[name] = {"slow": [pair(z) for z in sorted(slow, key=lambda z: (-round(z.real, 5), z.imag))],
                     "grow": [pair(z) for z in q[(q.real > 0.1 * space.b) & (np.abs(q.imag) < 12)]]}
    return out


def case(name: str) -> List[Dict]:
    """From much second flux to little, one space after the other"""
    rows, near = [], None
    for part in PARTS:
        near = Space(*CASES[name][:2], float(part), CASES[name][2], near)
        rows.append(look(near))
    return rows


def window(rows: List[Dict]) -> List[float]:
    """Where neither slow change grows: from the part where the two become a pair to that where the first one is zero

    Both are values of P^2 / b^4 over ``at_rest(Q)``, that of one flat neck without the new field.
    """
    parts = np.array([x["part"] for x in rows])
    a, b = (np.array([complex(*x["second"]["slow"][i]) for x in rows]) for i in (0, 1))
    zero = int(np.argmax(a.real < 0))
    top = np.interp(0, [-a[zero - 1].real, -a[zero].real], [parts[zero - 1], parts[zero]])
    apart = ((a - b) ** 2).real                              # this is smooth where the two meet
    meet = int(np.argmax(apart < 0))
    return [float(np.interp(0, [-apart[meet - 1], -apart[meet]], [parts[meet - 1], parts[meet]])), float(top)]


def support(rows: List[Dict]) -> List[float]:
    """The share of the needed stress that the second flux supplies at both ends of the window"""
    parts, shares = (np.array([x[name] for x in rows])[::-1] for name in ("part", "support"))
    return [float(x) for x in CubicSpline(parts, shares)(window(rows))]


def flat_over_closed(name: str) -> float:
    """P^2 / b^4 of one flat neck over that of the closed space, both without the new field"""
    b, flux, _ = CASES[name]
    return float(two_flux_space.at_rest(flux) / two_flux_space.static_space(b, flux)["second"])


def run_probe() -> Dict:
    with ProcessPoolExecutor(4) as pool:
        rows, over = (dict(zip(CASES, pool.map(work, CASES))) for work in (case, flat_over_closed))
    return {"timestamp_utc": datetime.now(timezone.utc).isoformat(), "verdict_class": "EXPLORATORY_NO_VERDICT",
            "windows": {name: window(x) for name, x in rows.items()}, "flat_over_closed": over,
            "support": {name: support(x) for name, x in rows.items()}, "cases": rows}


def main() -> int:
    result = run_probe()
    folder = HERE / "runs" / (datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ") + "_second_flux_vortex_probe")
    folder.mkdir(parents=True)
    (folder / "probe.json").write_text(json.dumps(result, indent=1) + "\n")
    print(result["verdict_class"], result["windows"])
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
