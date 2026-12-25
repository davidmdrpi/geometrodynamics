"""Waves give their action to a detector through the flux that holds the smooth neck open. Neck and waves both move.

Protocol: docs/smooth_neck_prereg.md. Results: docs/smooth_neck.md. The neck at rest: bulk/smooth_neck.py.

Besides gravity and the three-form with the flux Phi0 there are

- a scalar phi. Its waves in the volume have nearly the frequencies 3/2, 7/2, ... of BAM's antipodal rule.
- a vector A with the mass m. In six dimensions it is a massive two-form with one index along the circle. Pi is its
  electric flux through the spheres. The lowest oscillation of Pi is the detector. Its frequency is below m, so gravity
  binds it to the neck.

They are coupled by ``a sqrt(kappa) phi F ^ H``, with F = dA and the three-form H of the neck. a = sqrt(2) is the
strength of the axion's coupling in type IIB theory. The energy density of the electric field is then
``(Pi - pull phi)^2 / (2 R^6)`` with ``pull = a sqrt(kappa) Phi0``. So the static flux itself couples detector and
waves, at a constant rate.

Everything is the same all over the sphere and the circle. In the hole the coordinate is ``z = R^3 W / W0``. Then the
radius r = ln R(z, t), phi and Pi are the only unknowns, and their kinetic energy is positive. ``g^zz = 9 R^6 X``
follows from Einstein's equations, with kappa = 3/16 and with alpha the momentum of Pi (minus the component of A along
z):

    X' = -g X + c,   X(0) = 1 / (9 W0^2),   energy of the hole = -(3 / kappa) R^3 sqrt(X) at the mouth,
    g = (12 r'^2 + kappa phi'^2 + kappa Pi'^2 / (m^2 R^6)) z
        + (kappa^2 p_r^2 / 12 + kappa p^2 + kappa m^2 R^6 alpha^2) / z,
    c = z / (9 R^8) (6 - (2 Lambda + kappa mu phi^2) R^2 - kappa (Phi0^2 + (Pi - pull phi)^2) / R^4).

The volume outside the mouth does not move. mu is 3/16 of the curvature at rest. All actions and energies count one
neck, that is one half of the closed space.
"""

from __future__ import annotations

import math
from typing import Dict, Tuple

import numpy as np
from numpy.polynomial import legendre
from scipy.integrate import solve_ivp
from scipy.linalg import eigh
from scipy.optimize import brentq

from geometrodynamics.bulk.smooth_neck import GRAVITY, LAMBDA, fields, static_neck
from geometrodynamics.waves.mirror_neck import partial_sums

COUPLING = math.sqrt(2)
CONFORMAL = 3 / 16
OPEN = 2.0                          # a run ends when the neck's radius has doubled


class MovingNeck:
    """Expansion in modes. A state is (radius, its momentum, waves, their momentum, Pi, its momentum).

    The detector drags a static part of the waves along, which is counted with the detector. ``frequency`` is that of
    this dressed detector. The mass is tuned for a neck that does not move: the two oscillations nearest to the wave
    number ``wave`` share the detector equally. ``time`` is then half a beat of the two, when the detector is fullest.
    ``detuned`` multiplies the mass afterwards and leaves ``time`` as it is.
    """

    def __init__(self, b: float, flux: float, *, coupling: float = COUPLING, wave: int = 0, detuned: float = 1.0,
                 waves: int = 32, swings: int = 12, forms: int = 24, cells: Tuple[int, int, int] = (8, 2, 8),
                 order: int = 10):
        self.b, self.flux, self.coupling, self.wave = b, flux, coupling, wave
        self.neck = p = static_neck(b, flux)
        self._mesh(p["ends"], cells, order)
        f, n = fields(p, self.l), self.n
        self.N, self.R = f["N"], f["R"]
        self.z, self.mu = self.R ** 3 * f["W"] / p["circle"], CONFORMAL * f["ricci"]
        self.form = self.z / self.R ** 6
        self.log_R, self.dlog_R = np.log(self.R[:n]), f["dR"][:n] / self.R[:n]
        self.dz = self.z[:n] * (f["dW"][:n] / f["W"][:n] + 3 * self.dlog_R)
        self.at_tip = 1 / (9 * p["circle"] ** 2)
        self.held = math.sqrt(4 * p["q2"] / GRAVITY)                                        # Phi0
        self.pull = coupling * math.sqrt(GRAVITY) * self.held
        self.mass2 = 1.0
        nothing, wide = np.zeros(n), np.zeros(len(self.l))
        self.calculated_lapse = self._energy(*[nothing] * 3, *[wide] * 6)["lapse"]
        self._waves(waves)
        self._swings(swings, order)
        self._tune(forms, detuned)

    # ---- the mesh ----------------------------------------------------------------------------------------------------

    def _mesh(self, ends, cells, order):
        """Elements with polynomials of degree ``order``. ``rest`` integrates from each point to the mouth."""
        points = order + 4
        nodes, weights = legendre.leggauss(points)
        edges = np.concatenate([ends[0] * np.linspace(0, 1, cells[0] + 1) ** 1.5,
                                np.linspace(ends[0], ends[1], cells[1] + 1)[1:],
                                np.linspace(ends[1], ends[2], cells[2] + 1)[1:]])
        half = np.diff(edges) / 2
        self.l = ((edges[:-1] + half)[:, None] + half[:, None] * nodes).ravel()
        self.w = (half[:, None] * weights).ravel()
        corners = np.cos(np.pi * np.arange(order, -1, -1) / order)
        inverse = np.linalg.inv(legendre.legvander(corners, order))
        value = legendre.legvander(nodes, order) @ inverse
        slope = legendre.legval(nodes, legendre.legder(np.eye(order + 1), axis=0)).T @ inverse
        self.value = np.zeros((len(self.l), len(half) * order + 1))
        self.slope = np.zeros_like(self.value)
        for e, h in enumerate(half):
            rows, columns = slice(e * points, (e + 1) * points), slice(e * order, (e + 1) * order + 1)
            self.value[rows, columns], self.slope[rows, columns] = value, slope / h
        self.n, self.points, self.half = cells[0] * points, points, half
        above = 1 - partial_sums(points) / weights
        self.rest = np.kron(np.triu(np.ones((cells[0], cells[0])), 1), np.ones((points, points)))
        self.rest += np.kron(np.eye(cells[0]), above)

    # ---- energy and equations of motion ------------------------------------------------------------------------------

    def _energy(self, r, dr, pr, phi, dphi, p, Pi, dPi, alpha) -> Dict:
        """The energy, and its exact derivatives for this mesh.

        ``r`` is the change of ln R at the points of the hole. The momenta are densities per length at rest.
        """
        n, k, m2, w, z, dz = self.n, GRAVITY, self.mass2, self.w[:self.n], self.z[:self.n], self.dz
        lnR, slope, f, df, q = self.log_R + r, self.dlog_R + dr, phi[:n], dphi[:n], p[:n]
        area = np.exp(2 * lnR)
        soft = m2 * area ** 3                                                               # m^2 R^6
        along, across = w * z / dz, w / (z * dz)
        g = (along * (12 * slope ** 2 + k * df ** 2 + k * dPi[:n] ** 2 / soft)
             + across * (k * k * pr ** 2 / 12 + k * q ** 2 + k * soft * alpha[:n] ** 2))
        damp, all_damp = np.exp(-self.rest @ g), np.exp(-g.sum())
        D = Pi[:n] - self.pull * f
        flux = k * (self.held ** 2 + D ** 2) / area ** 2
        weight = w * z * dz / (9 * area ** 4)
        c = weight * (6 - (2 * LAMBDA + k * self.mu[:n] * f ** 2) * area - flux) * damp
        X = self.at_tip * all_damp + c.sum()
        factor = -3 * self.neck["mouth"] ** 3 / k
        H, by_X = factor * np.sqrt(X), factor / (2 * np.sqrt(X))
        by_g = -by_X * (self.at_tip * all_damp + c @ self.rest)
        by_c = by_X * weight * damp
        out = dict(r=by_c * (-48 + 6 * (2 * LAMBDA + k * self.mu[:n] * f ** 2) * area + 12 * flux)
                   + 6 * k * by_g * (across * soft * alpha[:n] ** 2 - along * dPi[:n] ** 2 / soft),
                   dr=by_g * along * 24 * slope, pr=by_g * across * k * k * pr / 6, lapse=by_g * 2 * k / dz)
        by_D = -2 * k * by_c * D / area ** 2
        by_phi = -2 * k * by_c * self.mu[:n] * f * area - self.pull * by_D
        push = 2 * k * by_g
        inner = (by_phi, push * along * df, push * across * q, by_D, push * along * dPi[:n] / soft,
                 push * across * soft * alpha[:n])
        # the volume, at rest
        w, N, z, form, mu = (a[n:] for a in (self.w, self.N, self.z, self.form, self.mu))
        f, df, q, dPi, alpha = (a[n:] for a in (phi, dphi, p, dPi, alpha))
        D = Pi[n:] - self.pull * f
        H = H + 0.5 * (w * N) @ (q ** 2 / z + z * (df ** 2 + mu * f ** 2) + form * (D ** 2 + dPi ** 2 / m2)
                                 + m2 / form * alpha ** 2)
        outer = (w * N * (z * mu * f - self.pull * form * D), w * N * z * df, w * N * q / z, w * N * form * D,
                 w * N * form * dPi / m2, w * N * m2 / form * alpha)
        out.update({name: np.concatenate(both) for name, *both in
                    zip(("phi", "dphi", "p", "Pi", "dPi", "alpha"), inner, outer)})
        out.update(H=H, damp=damp, c=c, below=self.at_tip * all_damp + c.sum())
        return out

    def _split(self, state):
        a, b, c = len(self.swing), len(self.omega), len(self.tone)
        return np.split(state, np.cumsum([a, a, b, b, c]))

    def _fields(self, state):
        y, py, q, k, Q, P = self._split(state)
        return (self.s @ y, self.ds @ y, self.ps @ py, self.u @ q, self.du @ q, self.pu @ k, self.v @ Q, self.dv @ Q,
                self.pv @ P)

    def energy(self, state) -> float:
        return float(self._energy(*self._fields(state))["H"])

    def rates(self, t, state) -> np.ndarray:
        h = self._energy(*self._fields(state))
        return np.concatenate([self.ps.T @ h["pr"], -(self.s.T @ h["r"] + self.ds.T @ h["dr"]),
                               self.pu.T @ h["p"], -(self.u.T @ h["phi"] + self.du.T @ h["dphi"]),
                               self.pv.T @ h["alpha"], -(self.v.T @ h["Pi"] + self.dv.T @ h["dPi"])])

    def run(self, state, until: float, longest: float = math.inf):
        """Follows the motion in steps up to ``longest``. ``status`` is 1 if the neck opens to ``OPEN`` on the way."""
        def opened(t, state):
            return self.radius(state) - OPEN

        opened.terminal = True
        with np.errstate(over="raise", invalid="raise", divide="raise"):
            out = solve_ivp(self.rates, (0, until), state, method="DOP853", rtol=1e-8, atol=1e-12, max_step=longest,
                            events=opened, dense_output=True)
        if out.status < 0:
            raise RuntimeError(out.message)
        return out

    # ---- modes -------------------------------------------------------------------------------------------------------

    def _modes(self, count, stiff, pressed, inertia):
        """Lowest modes of ``int stiff f'^2 + pressed f^2`` for the kinetic energy ``int inertia (df/dt)^2``.

        Returns the frequencies, and the shapes of the field, of its slope and of its momentum.
        """
        K = (self.slope.T * (self.w * stiff)) @ self.slope + (self.value.T * (self.w * pressed)) @ self.value
        square, shape = eigh(K, (self.value.T * (self.w * inertia)) @ self.value, subset_by_index=(0, count - 1))
        value = self.value @ shape
        return np.sqrt(square), value, self.slope @ shape, inertia[:, None] * value

    def _waves(self, count):
        """Waves that are even about the equator, with the static flux at work"""
        stiff = self.N * self.z
        self.omega, self.u, self.du, self.pu = self._modes(
            count, stiff, stiff * self.mu + self.pull ** 2 * self.N * self.form, self.z / self.N)

    def _swings(self, count, order):
        """Small motions of the radius, held at the mouth. ``swing`` holds their squared frequencies."""
        n, inner = self.n, self.n // self.points * order
        value, slope = self.value[:n, :inner], self.slope[:n, :inner]
        none, wide, step = np.zeros(n), np.zeros(len(self.l)), 1e-20

        def push(v):                                     # exact second derivatives, by a complex step
            h = self._energy(1j * step * (value @ v), 1j * step * (slope @ v), none, *[wide] * 6)
            return (value.T @ h["r"] + slope.T @ h["dr"]).imag / step

        K = np.array([push(v) for v in np.eye(inner)])
        inertia = 12 * self.z[:n] / (GRAVITY * self.calculated_lapse)
        M = (value.T * (self.w[:n] * inertia)) @ value
        self.swing, shape = eigh((K + K.T) / 2, M, subset_by_index=(0, count - 1))
        self.s, self.ds, self.tip = value @ shape, slope @ shape, shape[0]
        self.ps = inertia[:, None] * self.s

    # ---- the detector ------------------------------------------------------------------------------------------------

    def _detect(self, mass, count):
        """Modes of the massive vector, and all small oscillations of vector and waves together"""
        self.mass2, stiff = mass ** 2, self.N * self.form
        self.tone, self.v, self.dv, self.pv = self._modes(
            count, stiff / mass ** 2, stiff, self.form / (self.N * mass ** 2))
        reads = self.pull * (self.u.T * (self.w * stiff)) @ self.v
        self.lag = reads / self.omega[:, None] ** 2                                  # what a static vector drags along
        square, self.turn = eigh(np.diag(self.tone ** 2) - reads.T @ self.lag)
        self.dressed = np.sqrt(square)
        back = np.hstack([-(self.lag @ self.turn).T, np.eye(count)])
        G = back.T @ back
        G[:len(self.omega), :len(self.omega)] += np.eye(len(self.omega))
        self.scale = np.append(self.omega, self.dressed)
        square, shape = eigh(self.scale[:, None] * G * self.scale)
        self.normal = np.sqrt(square), shape
        return shape[len(self.omega)] ** 2                                           # the detector's part in each

    def _tune(self, count, detuned):
        m = self.wave

        def uneven(mass):
            part = self._detect(mass, count)
            return part[m] - part[m + 1]

        low = self.omega[m]
        while uneven(1.1 * low) > 0:
            low *= 1.1
        self.mass = brentq(uneven, low, 1.1 * low, xtol=1e-13)
        self._detect(self.mass, count)
        self.time = math.pi / float(self.normal[0][m + 1] - self.normal[0][m])
        self.round_trip = 2 * self.neck["light"]
        self.mass *= detuned
        self._detect(self.mass, count)
        self.frequency = float(self.dressed[0])

    def _free(self, state):
        """Waves without the part that the vector drags along, and the vector's own oscillations"""
        _, _, q, k, Q, P = self._split(state)
        return q - self.lag @ Q, k, self.turn.T @ Q, self.turn.T @ (P + self.lag.T @ k)

    def _state(self, q, k, Q, P) -> np.ndarray:
        """The inverse of ``_free``, with the neck at rest"""
        Q = self.turn @ Q
        return np.concatenate([np.zeros(2 * len(self.swing)), q + self.lag @ Q, k, Q, self.turn @ P - self.lag.T @ k])

    def packet(self, size: float, phase: float = 0.0) -> np.ndarray:
        """One wave with the action ``size b^3``. The detector and the neck are at rest."""
        q, k = np.zeros((2, len(self.omega)))
        J, omega = size * self.b ** 3, self.omega[self.wave]
        q[self.wave] = math.sqrt(2 * J / omega) * math.cos(phase)
        k[self.wave] = -math.sqrt(2 * J * omega) * math.sin(phase)
        return self._state(q, k, *np.zeros((2, len(self.tone))))

    def actions(self, state) -> Tuple[float, float, float]:
        """Action of the detector, of the free waves, and of the vector's higher oscillations"""
        q, k, Q, P = self._free(state)
        vector = (P ** 2 / self.dressed + self.dressed * Q ** 2) / 2
        return float(vector[0]), 0.5 * float(np.sum(self.omega * q * q + k * k / self.omega)), float(vector[1:].sum())

    def radius(self, state) -> float:
        """The neck's radius over b"""
        return math.exp(float(self.tip @ state[:len(self.swing)]))

    def small_motion(self, state, t: float) -> np.ndarray:
        """The same start after the time t, calculated for a neck that does not move"""
        q, k, Q, P = self._free(state)
        f, U = self.normal
        n = len(self.omega)
        x, v = U.T @ (np.append(k, P) / self.scale), -U.T @ (self.scale * np.append(q, Q))
        x, v = U @ (np.cos(f * t) * x + np.sin(f * t) / f * v), U @ (np.cos(f * t) * v - f * np.sin(f * t) * x)
        x, v = x * self.scale, -v / self.scale
        return self._state(v[:n], x[:n], v[n:], x[n:])

    # ---- check -------------------------------------------------------------------------------------------------------

    def _derivative(self, f):
        """d/dl at the points of the hole, element by element"""
        nodes = legendre.leggauss(self.points)[0]
        d = legendre.legval(nodes, legendre.legder(np.eye(self.points), axis=0)).T
        d = d @ np.linalg.inv(legendre.legvander(nodes, self.points - 1))
        return (f.reshape(-1, self.points) @ d.T / self.half[:self.n // self.points, None]).ravel()

    def metric(self, state) -> Dict[str, np.ndarray]:
        """-N^2 dt^2 + A^2 dl^2 + W^2 dtheta^2 + R^2 dOmega^2 in the hole, and the fields there"""
        h, n = self._energy(*self._fields(state)), self.n
        r, _, _, phi, _, _, Pi, dPi, alpha = self._fields(state)
        R = np.exp(self.log_R + r)
        A = self.dz / (3 * R ** 3 * np.sqrt((h["below"] - self.rest @ h["c"]) / h["damp"]))
        return dict(R=R, A=A, W=self.neck["circle"] * self.z[:n] / R ** 3, N=h["lapse"] * A, phi=phi[:n], Pi=Pi[:n],
                    dPi=dPi[:n], alpha=alpha[:n])

    def einstein(self, run, times, step: float = 2e-3) -> Dict[str, float]:
        """How well a run satisfies Einstein's equations in six dimensions, relative to their largest term.

        Two components of Ricci's tensor and the two constraints. All derivatives come from the metric itself, in time
        from five moments around each of the ``times``. Mean squares over the hole and over the times.
        """
        size, sums = self.w[:self.n] * self.z[:self.n], {}
        for t in times:
            for name, both in self._einstein([self.metric(run.sol(t + j * step)) for j in (-2, -1, 0, 1, 2)], step):
                sums[name] = sums.get(name, 0) + np.array([size @ part ** 2 for part in both])
        return {name: float(math.sqrt(error / term)) for name, (error, term) in sums.items()}

    def _einstein(self, five, step):
        """What is left of each equation at the third of five moments, and the size of its largest term"""
        now, V, k, n = five[2], self.z[:self.n], GRAVITY, self.n
        N, A, R = now["N"], now["A"], now["R"]
        d, l = self._derivative, self.l[:n]

        def dt(f):
            f = [f(m) for m in five]
            return (f[0] - 8 * f[1] + 8 * f[3] - f[4]) / (12 * step)

        def ddt(f):
            f = [f(m) for m in five]
            return (-f[0] + 16 * f[1] - 30 * f[2] + 16 * f[3] - f[4]) / (12 * step ** 2)

        def log(name):
            return lambda m: np.log(m[name])

        def slope(name):                                 # W = l near the neck
            return d(np.log(now["W"] / l)) + 1 / l if name == "W" else d(np.log(now[name]))

        def wave(name):                                  # the d'Alembertian of ln R or ln W
            f = log(name)
            return (-(ddt(f) + dt(f) * (dt(log("A")) - dt(log("N")))) / N ** 2
                    + d(N * V / A * slope(name)) / (N * A * V))

        push = LAMBDA / 2 + k * self.mu[:n] * now["phi"] ** 2 / 4
        flux = k * (self.held ** 2 + (now["Pi"] - self.pull * now["phi"]) ** 2) / (2 * R ** 6)
        phi_t, phi_l = dt(lambda m: m["phi"]) / N, d(now["phi"]) / A
        along, time = -now["alpha"] * R ** 3 / (A * V), -now["dPi"] / (self.mass2 * A * R ** 3)      # the vector
        vector = k * self.mass2 * (along ** 2 - time ** 2)
        yield "circle", (-wave("W") - push + flux - 0.75 * vector, flux)
        yield "sphere", (2 / R ** 2 - wave("R") - push - flux + 0.25 * vector, 2 / R ** 2)
        mixed = sum(i * (d(dt(log(f))) + dt(log(f)) * slope(f) - slope("N") * dt(log(f)) - dt(log("A")) * slope(f))
                    for f, i in (("W", 1), ("R", 3))) / (N * A)
        current = k * phi_t * phi_l + k * self.mass2 * time * along
        yield "momentum", (-mixed - current, np.abs(current) + 3 * np.abs(slope("R") * dt(log("R"))) / (N * A))
        w, r = slope("W") / A, slope("R") / A
        turns = {i: dt(log(i)) / N for i in ("A", "W", "R")}
        curved = 6 / R ** 2 - 2 * d(d(V) / A) / (A * V) + 6 * w * r + 6 * r ** 2
        bent = 2 * (turns["A"] * (turns["W"] + 3 * turns["R"]) + 3 * turns["W"] * turns["R"] + 3 * turns["R"] ** 2)
        scalar = phi_t ** 2 + phi_l ** 2 + self.mu[:n] * now["phi"] ** 2
        matter = k * (scalar + self.mass2 * (along ** 2 + time ** 2)) / 2
        yield "energy", ((curved + bent) / 2 - matter - flux - LAMBDA, 3 / R ** 2)
