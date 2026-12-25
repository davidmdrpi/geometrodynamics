"""The smooth neck in a closed volume that is free to change its size. Can the neck keep the action of a wave?

Protocol: docs/kept_action_prereg.md. Results: docs/kept_action.md. The neck, its waves and its detector are those of
waves/flux_exchange.py. There the volume is held at rest, and the action comes back.

A wave in a volume of the radius ``size`` has the frequency 1.5 / size. The detector sits on the neck and keeps its
own frequency. So when the volume grows, the wave passes the detector's frequency only once.

**What moves the volume.** Away from the neck space is -dt^2 + size^2 dOmega_4^2 + W^2 dtheta^2 with W = const. I take
the energy density of its matter as ``(1 + excess) 6 / (kappa size^2)``. A field that is wound once around the volume
has this. With ``excess = 0`` an empty volume is at rest at every size. Einstein's constraint for one neck, that is for
one half of the closed space, is

    E = (4 / kappa) size^2 (speed^2 - excess),

with the energy E of waves and detector. So a volume that is at rest when it is empty has to move when a packet is in
it. Nothing depends on time from outside. The empty neck itself is taken to have no net pull on the volume.

**The shape.** The hole and the shell of dust around it, up to R = r, do not change. Outside the shell the matter moves
away when the volume grows. It leaves a gap without energy, and the mass inside its edge stays the same:

    gap:     R'^2 = 1 - r^4 / R^2        from R = r to r sqrt(size)
    beyond:  R'^2 = 1 - R^2 / size^2     up to the equator, R = size

R' is the slope of R along the way out. mu is 3/16 of the curvature of this shape at rest, so it is zero in the gap.
The circle keeps its size, and clocks in the volume all run at the same rate.
"""

from __future__ import annotations

import math
from types import SimpleNamespace
from typing import Optional, Tuple

import numpy as np
from scipy.integrate import solve_ivp
from scipy.linalg import eigh
from scipy.optimize import brentq, minimize_scalar

from geometrodynamics.bulk.smooth_neck import GRAVITY
from geometrodynamics.waves.flux_exchange import OPEN, MovingNeck

EDGE = 0.3                          # the edge of the gap is smooth: mu rises between 0.7 and 1.3 times its distance


def smooth_step(x):
    """From 0 to 1, and its slope"""
    x = np.clip(x, 0, 1)
    return x * x * (3 - 2 * x), 6 * x * (1 - x)


class FreeVolume(MovingNeck):
    """A state is one of ``MovingNeck``, followed by the size of the volume and by the momentum of the size.

    ``fixed`` keeps the volume at its size. ``shape`` is "gap" as above, or "stretched": every length outside the shell
    is multiplied by a factor that rises from 1 at the shell to ``size`` at the equator. That one serves as a check.
    """

    def __init__(self, b: float, flux: float, *, excess: float = 0.0, fixed: bool = False, shape: str = "gap",
                 waves: int = 24, swings: int = 4, forms: int = 20, **more):
        self.excess, self.fixed, self.shape, self.size, self.parts = excess, fixed, shape, 1.0, None
        super().__init__(b, flux, waves=waves, swings=swings, forms=forms, **more)
        n, (_, shell, equator) = self.n, self.neck["ends"]
        self.outside = self.l[n:] > shell
        self.way = (self.l[n:][self.outside] - shell) / (equator - shell)            # 0 at the shell, 1 at the equator
        self.resize(1.0)
        self.unmoved = self.parts
        self.empty = super().energy(np.zeros(2 * (len(self.swing) + len(self.omega) + len(self.tone))))

    # ---- the volume --------------------------------------------------------------------------------------------------

    def _gap(self, size: float):
        """For the points outside the shell: R, the part of mu, the length of the whole way, and their slopes in size"""
        r = self.neck["outer"]
        root = math.sqrt(size - r * r)
        gap, angle = r * (root - math.sqrt(1 - r * r)), math.asin(r / math.sqrt(size))
        d_gap, d_angle = r / (2 * root), -r / (2 * size * root)
        way, d_way = gap + size * (math.pi / 2 - angle), d_gap + math.pi / 2 - angle - size * d_angle
        x, d_x = self.way * way, self.way * d_way
        y, turn = r * math.sqrt(1 - r * r) + x, angle + (x - gap) / size
        near = np.sqrt(r ** 4 + y * y)
        inside, far = x < gap, size * np.sin(turn)
        d_far = np.sin(turn) + size * np.cos(turn) * (d_angle + (d_x - d_gap) / size - (x - gap) / size ** 2)
        if gap > 0:                                       # sizes below 1 only occur in trial steps of the solver
            part, slope = smooth_step((x / gap - 1 + EDGE) / (2 * EDGE))
            slope = slope * (d_x / gap - x * d_gap / gap ** 2) / (2 * EDGE)
        else:
            part, slope = np.ones_like(x), np.zeros_like(x)
        return (np.where(inside, near, far), part, way), (np.where(inside, y * d_x / near, d_far), slope, d_way)

    def volume(self, size: float) -> Tuple[Tuple[np.ndarray, ...], Tuple[np.ndarray, ...]]:
        """Outside the mouth: length over that at size 1, R over that at size 1, mu, and their slopes in the size"""
        o, one = self.outside, np.ones(self.outside.size)
        A, F, mu, dA, dF, dmu = one.copy(), one.copy(), self.mu[self.n:].copy(), 0 * one, 0 * one, 0 * one
        if self.shape == "gap":
            (R, part, way), (dR, slope, d_way) = self._gap(size)
            (first, _, least), _ = self._gap(1.0)
            A[o], F[o], dA[o], dF[o] = way / least, R / first, d_way / least, dR / first
            dmu[o] = mu[o] * (slope - 2 * part / size) / size ** 2
            mu[o] *= part / size ** 2
        else:
            rise = smooth_step(self.way)[0]
            A[o] = F[o] = 1 + (size - 1) * rise
            dA[o] = dF[o] = rise
            dmu[o] = -2 * mu[o] * rise / F[o] ** 3
            mu[o] /= F[o] ** 2
        return (A, F, mu), (dA, dF, dmu)

    def resize(self, size: float) -> None:
        """Sets the size of the volume, without moving anything else"""
        if self.parts is not None and size == self.size:
            return
        (A, F, mu), (dA, dF, dmu) = self.volume(size)
        n = self.n
        w, R, a, f = self.w[n:] * self.N[n:], self.R[n:] * F, dA / A, dF / F
        V, soft = self.z[n:] * F ** 3, self.mass2 * R ** 6
        self.size = size
        self.parts = np.array([w / (A * V), w * V / A, w * A * V * mu, w * A * V / R ** 6, w * V / (A * soft),
                               w * soft / (A * V)])
        self.by_size = self.parts * [-a - 3 * f, 3 * f - a, a + 3 * f, a - 3 * f, -a - 3 * f, 3 * f - a]
        self.by_size[2] += w * A * V * dmu

    def _energy(self, r, dr, pr, phi, dphi, p, Pi, dPi, alpha):
        out = super()._energy(r, dr, pr, phi, dphi, p, Pi, dPi, alpha)
        if self.parts is None:                                                       # still at work in __init__
            return out
        n = self.n
        fields = np.array([p[n:], dphi[n:], phi[n:], Pi[n:] - self.pull * phi[n:], dPi[n:], alpha[n:]])
        push = self.parts * fields
        squares = fields * fields
        out["H"] += 0.5 * np.sum((self.parts - self.unmoved) * squares)
        self.strain = 0.5 * float(np.sum(self.by_size * squares))                    # dE / dsize at fixed fields
        for name, new in zip(("p", "dphi", "phi", "Pi", "dPi", "alpha"),
                             (push[0], push[1], push[2] - self.pull * push[3], push[3], push[4], push[5])):
            out[name][n:] = new
        return out

    # ---- motion ------------------------------------------------------------------------------------------------------

    def load(self, state) -> float:
        """The energy E of waves, detector and moving neck. An empty neck at rest does not count."""
        self.resize(state[-2])
        return self.energy(state[:-2]) - self.empty

    def total(self, state) -> float:
        """Einstein's constraint: this is zero."""
        size, push = state[-2:]
        return self.load(state) + 4 / GRAVITY * self.excess * size ** 2 - GRAVITY / 16 * (push / size) ** 2

    def speed(self, state) -> float:
        return 0.0 if self.fixed else -GRAVITY / 8 * state[-1] / state[-2] ** 2

    def rates(self, t, state) -> np.ndarray:
        size, push = state[-2:]
        self.resize(size)
        inner = super().rates(t, state[:-2])
        if self.fixed:
            return np.append(inner, [0.0, 0.0])
        pull = GRAVITY / 8 * push ** 2 / size ** 3 + 8 / GRAVITY * self.excess * size + self.strain
        return np.append(inner, [self.speed(state), -pull])

    def follow(self, state, until: float, last: float = math.inf, accuracy: float = 1e-7):
        """Follows the motion up to the time ``until``.

        It ends early if the neck opens, or when the size passes ``last``. The result says so in ``opened`` and
        ``arrived``. If there is a ``last`` and both are false, the time was not enough.
        """
        def opened(t, y):
            return self.radius(y) - OPEN

        def there(t, y):
            return y[-2] - last if last < math.inf else -1.0

        opened.terminal = there.terminal = True
        there.direction = 1 if self.speed(state) > 0 and last > state[-2] else -1
        scale = np.full(state.size, max(np.abs(state[:-2]).max(), 1e-9))
        scale[-2:] = 1, max(abs(state[-1]), 1e-9)
        with np.errstate(over="raise", invalid="raise", divide="raise"):
            out = solve_ivp(self.rates, (0, until), state, method="DOP853", rtol=accuracy, atol=accuracy * scale,
                            events=(opened, there), dense_output=True)
        if out.status < 0:
            raise RuntimeError(out.message)
        out.opened, out.arrived = (bool(times.size) for times in out.t_events)
        return out

    # ---- small oscillations ------------------------------------------------------------------------------------------

    def modes(self, size: float) -> SimpleNamespace:
        """Small oscillations in a volume that is held at this size.

        ``waves`` and ``detector`` are the frequencies of the free waves, and of the vector's lowest oscillation with
        the static waves that it drags along. ``normal`` are the frequencies of the common swings of waves and vector.
        ``is_detector`` is the detector's part in each of them, and row j of ``is_wave`` that of wave j.
        """
        self.resize(size)
        n, m2 = self.n, self.mass2
        w, z, form, mu = self.w[:n] * self.N[:n], self.z[:n], self.form[:n], self.mu[:n]
        hole = np.array([w / z, w * z, w * z * mu, w * form, w * form / m2, w * m2 / form])
        q, df, f, D, dPi, alpha = np.hstack([hole, self.parts])

        def product(a, weight, b):
            return (a.T * weight) @ b

        fast, soft = product(self.pu, q, self.pu), product(self.pv, alpha, self.pv)
        stiff = product(self.du, df, self.du) + product(self.u, f + self.pull ** 2 * D, self.u)
        own = product(self.dv, dPi, self.dv) + product(self.v, D, self.v)
        reads = self.pull * product(self.u, D, self.v)
        lag = np.linalg.solve(stiff, reads)
        heavy, slow = np.linalg.inv(fast), np.linalg.inv(soft)
        waves, wave = eigh(stiff, heavy)
        dressed, swing = eigh(own - reads.T @ lag, slow)
        none, a = np.zeros_like(reads), len(self.omega)
        inertia = np.block([[heavy, none], [none.T, slow]])
        normal, shape = eigh(np.block([[stiff, -reads], [-reads.T, own]]), inertia)
        return SimpleNamespace(
            waves=np.sqrt(waves), detector=float(np.sqrt(dressed[0])), dressed=np.sqrt(dressed),
            normal=np.sqrt(normal), shape=shape, inertia=inertia, lag=lag, free=wave.T @ heavy, own=swing.T @ slow,
            to_free=wave.T, to_own=swing.T, is_wave=(wave.T @ heavy @ shape[:a]) ** 2,
            is_detector=(swing[:, 0] @ slow @ shape[a:]) ** 2)

    def start(self, action: float, phase: float = 0.0, *, size: float = 1.0, alone: bool = False, weight: float = 0.0,
              outwards: bool = True) -> np.ndarray:
        """A packet with ``action b^3`` in a volume of this size, whose speed follows from the constraint.

        The packet is the common swing that is mostly the first wave, or this wave ``alone``. The neck is at rest.
        ``weight`` is an additional energy that nothing balances, for example a part of the neck's own.
        """
        m, a, J = self.modes(size), len(self.omega), action * self.b ** 3
        if alone:
            omega, none = m.waves[0], np.zeros(len(self.tone))
            shape, push = np.append(m.to_free[0], none), np.append(m.free[0], none)
        else:
            k = int(np.argmax(m.is_wave[0]))
            omega, shape, push = m.normal[k], m.shape[:, k], m.inertia @ m.shape[:, k]
        x = math.sqrt(2 * J / omega) * math.cos(phase) * shape
        y = -math.sqrt(2 * J * omega) * math.sin(phase) * push
        if alone:
            y[a:] = -m.lag.T @ y[:a]
        state = np.concatenate([np.zeros(2 * len(self.swing)), x[:a], y[:a], x[a:], y[a:], [size, 0.0]])
        if not self.fixed:
            square = self.excess + GRAVITY * (self.load(state) + weight) / (4 * size ** 2)
            if square < 0:
                raise ValueError("a volume of this size cannot have such a packet")
            state[-1] = (-1 if outwards else 1) * 8 / GRAVITY * size ** 2 * math.sqrt(square)
        return state

    def shares(self, state, modes: Optional[SimpleNamespace] = None) -> SimpleNamespace:
        """Actions over b^3, for the swings that belong to the present size.

        ``kept`` is that of the common swing that is mostly the detector, and ``waves`` are those of the common swings
        that are mostly one of the waves. These actions would stay constant if the volume were held at this size.
        ``detector`` and ``alone`` are the actions of the detector and of the free waves themselves.
        """
        m, (_, _, q, k, Q, P) = modes or self.modes(state[-2]), self._split(state[:-2])

        def action(x, y, omega):
            return (y * y / omega + omega * x * x) / (2 * self.b ** 3)

        common = action(m.shape.T @ (m.inertia @ np.append(q, Q)), m.shape.T @ np.append(k, P), m.normal)
        return SimpleNamespace(
            detector=float(action(m.own @ Q, m.to_own @ (P + m.lag.T @ k), m.dressed)[0]),
            alone=action(m.free @ (q - m.lag @ Q), m.to_free @ k, m.waves),
            kept=float(common[np.argmax(m.is_detector)]), waves=common[np.argmax(m.is_wave, axis=1)])

    def crossing(self, wave: int = 0) -> Tuple[float, float, float]:
        """The size at which detector and wave swing at the same rate, their coupling g there, and how fast they part.

        ``2 g`` is the least distance between their two common frequencies. The last number is the slope of the
        difference of the two single frequencies, per size.
        """
        def ahead(size):
            m = self.modes(size)
            return float(m.waves[wave]) - m.detector

        size = brentq(ahead, 1.0, 1.2 * self.omega[wave] / self.frequency, xtol=1e-10)

        def split(size):
            m = self.modes(size)
            low, high = np.sort(m.normal[np.argsort(np.abs(m.normal - m.detector))[:2]])
            return high - low

        least = minimize_scalar(split, bounds=(max(1.0, 0.9 * size), 1.1 * size), method="bounded",
                                options=dict(xatol=1e-7)).fun
        return size, float(least) / 2, abs(ahead(size + 1e-3) - ahead(size - 1e-3)) / 2e-3
