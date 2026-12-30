"""A closed space at rest with a wave packet inside. Its two magnetic fluxes are set for this packet.

All couplings are those of an empty space at rest. Only the three-form flux q and the Maxwell flux Phi differ a little.
Protocol and results: docs/loaded_space_prereg.md, docs/loaded_space.md.
"""

import copy

import numpy as np
from numpy.polynomial import chebyshev as cheb
from scipy.linalg import LinAlgError, lu_factor, lu_solve

from geometrodynamics.bulk.smooth_neck import GRAVITY as K
from geometrodynamics.waves.vortex_packet import MU, Modes, Packet

ARRAYS = "N W R a w r c wxx chi B h g gx U dU ddU wind".split()     # one value per node


class Loaded(Packet):
    """A packet of two coupled modes, each with half of the action J, in a space with the fluxes q (1+a), Phi (1+b).

    The empty space ``p`` is only the reference and may grow by itself. ``rest`` averages the packet's stress over its
    fast oscillation. ``solve`` and ``launch`` give initial data for the full equations.
    """

    steady = False

    def __init__(self, p, n, basis=40):
        super().__init__(p, n)
        self.basis, size = basis, 6*n
        self.empty = self.h, self.B.copy(), self.aH
        self.inverse = np.linalg.inv(self.matrix[:size, :size])
        self.pair = self.modes[:, :6].reshape(2, -1).T
        self.look = self.project[:, :size]
        self.start, self.load = (np.zeros(4), np.zeros(size)), 0.
        self.change(0., 0.)

    def change(self, first, second):
        """Set the relative changes of the two fluxes. The empty space is then no longer at rest"""
        h, B, aH = self.empty
        self.fluxes = first, second
        self.h, self.B, self.aH = h*(1+first)**2, B*(1+second), aH*(1+first)
        u, m = self.N**2*h*first*(2+first), B**2*second*(2+second)
        self.background_acc = np.stack([m/4-u, 3*m/4-u/2, u/2-m/4]+5*[0*m])
        self.background_C = -(u+m)/2

    def packet_modes(self, y):
        """The packet's normal modes on the static geometry y. Both waves of the pair have the same sign"""
        p = dict(self.p, q2=self.p["q2"]*(1+self.fluxes[0])**2)
        modes = Modes(p, self.basis, p["mass_vector"],
                      lambda u: (cheb.chebvander(u, self.n)@self.rows[0][-1]@y[:3].T).T)
        modes.normal = modes.normal*np.where(modes.wave@modes.M@modes.normal[:modes.n] < 0, -1, 1)
        return modes

    def stress(self, y, modes, place, rate):
        """What the pair adds to the accelerations of s, w, r and to the constraint.

        ``place`` and ``rate`` (2 x 2) hold products of the two coordinates and of their velocities."""
        T = modes.basis(self.nodes)
        phi, pi = T@modes.normal[:modes.n, :2], T@modes.normal[modes.n:, :2]
        px, bx = self.D[6]@phi, self.D[7]@pi
        mean = lambda f, c: np.sum(f@c*f, 1)
        lapse2, inv = self.N**2*np.exp(2*y[0]), np.exp(-6*y[2])/self.R**6
        scalar = MU*lapse2*mean(phi, place)
        flux = lapse2*inv*mean(pi-self.aH*phi, place)
        grad, kinetic = mean(px, place), mean(phi, rate)
        curl, push = inv*mean(bx, place)/self.m2, inv*mean(pi, rate)/self.m2
        dw = K*(scalar/4-flux/2+3*(push-curl)/4)
        dr = K*(scalar/4+flux/2-(push-curl)/4)
        trace = K*(scalar/2-flux+(push-curl)/2+grad-kinetic)
        return np.stack([(trace-dw-3*dr)/2, dw, dr]), -K*(scalar+flux+grad+kinetic+curl+push)/2

    def settle(self, x, z, J):
        """Balance everything except the two slow changes. Returns what is left of the four other conditions.

        x holds the two slow changes and the relative changes of the two fluxes."""
        zero, last, past = np.zeros((8, self.n)), np.inf, []
        self.change(x[2], x[3])
        for _ in range(60):
            y = np.concatenate([(self.pair@x[:2]+z).reshape(6, -1), zero[:2]])
            modes = self.packet_modes(y)
            w = modes.tone[:2]
            stress, energy = self.stress(y, modes, np.diag(J/2/w), np.diag(J/2*w))
            force = self.rhs(y, zero)[:6]
            force[:3] += stress
            step = self.inverse@force.ravel()
            step -= self.pair@(self.look@step)
            now = np.abs(step).max()
            if now < 1e-12 or (now < 1e-9 and now > last/2):
                break
            past = past[-7:]+[(z, step)]                            # Anderson's mixing of the last steps
            dz, df = (np.diff(a, axis=0).T for a in zip(*past))
            z, last = z-step-(dz-df)@np.linalg.lstsq(df, step, rcond=None)[0], now
        else:
            raise ValueError("the fast changes don't settle")
        return np.r_[self.look@force.ravel(), self.axis(y), self.eq[1]@y[1]], z, y, modes, energy

    def rest(self, J, step=.1):
        """Set the two fluxes so that the space is at rest with a packet of action J. Go there in small steps.

        The axis stays regular and the circle at the equator keeps its size. ``slow`` holds the frequencies of the two
        slow changes at fixed fluxes and action. ``left`` is what remains of the integrated energy constraint, in
        units of the packet's part. It isn't used here, so it checks the result."""
        count = int(np.ceil(abs(J-self.load)/(step*self.p["b"]**3)-1e-9))
        for part in np.linspace(self.load, J, count+1)[1:] if count else [J]:
            x, z = self.start
            x, h = x.copy(), 1e-6*np.eye(4)
            for _ in range(12):
                left, z = self.settle(x, z, part)[:2]
                slope = np.stack([self.settle(x+e, z, part)[0]-self.settle(x-e, z, part)[0] for e in h], 1)/2e-6
                move = np.linalg.solve(slope, -left)
                x += move
                if np.abs(move).max() < 1e-9:
                    break
            else:
                raise ValueError("no space at rest found")
            _, z, self.still, self.packet, energy = self.settle(x, z, part)
            self.start, self.load, self.stiff, self.solves = (x, z), part, slope[:2, :2], None
        values = np.linalg.eigvals(self.stiff).astype(complex)
        self.slow = np.sqrt(-values[np.argsort(-values.real)])
        own = self.integral@energy
        rest = self.integral@self.rhs(self.still, np.zeros_like(self.still), True)[0]
        self.left = abs(rest/own+1) if J else abs(rest)
        return self

    def span(self, step=.05, most=1.2, tol=1e-4):
        """Smallest and largest packet, in units of b^3, with which both slow changes only swing"""
        seen, b3 = {}, self.p["b"]**3

        def at(j, which):                                           # both have to be positive
            if j not in seen:
                self.rest(j*b3)
                half, product = np.trace(self.stiff)/2, np.linalg.det(self.stiff)
                seen[j] = product, half*half-product
            return seen[j][which]

        def zero(which, low, high):
            while high-low > tol:
                a, c = at(low, which), at(high, which)
                j = np.clip(low-a*(high-low)/(c-a), low+.02*(high-low), high-.02*(high-low))
                if abs(at(j, which)) < 1e-10:
                    return float(j)
                low, high = (j, high) if at(j, which)*a > 0 else (low, j)
            return float((low+high)/2)
        low = 0. if at(0., 0) > 0 else None
        for j in np.round(np.arange(step, most+step/2, step), 6):
            if low is None and at(j, 0) > 0:
                low = zero(0, j-step, j)
            if at(j, 1) < 0:
                return low, zero(1, j-step, j)
        return low, None

    def rim(self, most=.4, fine=1e-9):
        """The other static state with the same two fluxes: its circle, and its extra action in units of b^3.

        A packet that exceeds the one at rest by more than this can't swing back. The search follows the static
        states with the same Maxwell flux towards a larger circle until the three-form flux is the same again.
        Returns None if there is no such state."""
        (x, z), b3 = self.start, self.p["b"]**3
        scale = np.array([1, 1, 100, 1/b3])
        first = np.r_[x[:3], self.load]*scale

        def left(u, z, circle, flux, value):
            v = u/scale
            f, z, y = self.settle(np.r_[v[:3], x[3]], z, v[3])[:3]
            c = self.eq[1]@y[1]
            return np.r_[f[:3], circle*c+flux*(u[2]-first[2])-value], z, c

        def state(u, z, *goal):
            slope = None
            for i in range(12):
                f, z, _ = left(u, z, *goal)
                if slope is None or i > 3:
                    slope = np.stack([left(u+e, z, *goal)[0]-left(u-e, z, *goal)[0] for e in 1e-6*np.eye(4)], 1)/2e-6
                move = np.linalg.solve(slope, -f)
                u = u+move
                if np.abs(move).max() < fine:
                    return u, z, left(u, z, *goal)[2]
            raise ValueError("no static state")

        def along(c):                                               # the polynomial through the last four states
            near = path[-4:]
            part = [np.prod([(c-d)/(e-d) for d, *_ in near if d != e]) for e, *_ in near]
            return [sum(a*state[i] for a, state in zip(part, near)) for i in (1, 2)]

        path, size, old = [(0., first, z)], .003, None
        while path[-1][0] < most and size > 1e-4:
            c = path[-1][0]+size
            try:
                u, z, _ = state(*along(c), 1, 0, c)
                path.append((c, u, z))
                new = (u[2]-first[2])/c
                if old is not None and old*new < 0:
                    u, z, c = state(*along(c+(path[-2][0]-c)*new/(new-old)), 0, 1, 0)
                    self.change(*x[2:])
                    return float(c), float(u[3]-first[3])
                old, size = new, min(1.6*size, .03)
            except (ValueError, LinAlgError):
                size /= 3
        self.change(*x[2:])

    def vibrations(self, fastest=5.):
        """The fast round vibrations of the empty space, and how much of the packet's action they can take.

        The packet's stress also oscillates with 2 w1, w1 + w2 and 2 w2. A vibration close to one of these takes up
        action, two units from the packet for each unit of its own. Returns the frequencies of the vibrations, and for
        each of them the largest part of J that it takes at the three frequencies. This is the lowest order, for a
        vibration that is quiet at the start. A mere change of the coordinates has no energy and takes nothing.
        Solutions that break the constraints are left out, because no start contains them."""
        empty, size, w = Loaded(self.p, self.n, self.basis), 6*self.n, self.packet.tone[:2]
        values, vectors = np.linalg.eig(empty.matrix[:size, :size])
        speed, zero = np.sqrt(-values.astype(complex)), np.zeros_like(self.still)
        found = []
        for i in np.argsort(speed.real):
            if abs(speed[i].imag) < 1e-6 and .5 < speed[i].real < fastest:
                wave = np.concatenate([vectors[:, i].real.reshape(6, -1), zero[:2]])
                momentum = empty.rhs(zero, 1e-20j*wave, True)[1].imag/1e-20
                if np.abs(momentum[1:-1]).max() < 1e-2*np.abs(wave).max():
                    found.append((i, empty._support_energies(zero, wave)[0]))
        pick, energy = np.array(found).T
        pick = pick.astype(int)
        speed = speed.real[pick]
        action = energy*speed/(2*K*self.circle)                     # for the size 1, in the unit of the packet's J
        part = []
        for a, c in ((0, 0), (0, 1), (1, 1)):
            place = self.load/2/np.sqrt(w[a]*w[c])*np.array([[a+c == 0, a+c == 1], [a+c == 1, a+c == 2]])
            force = np.zeros((6, self.n))
            force[:3] = self.stress(self.still, self.packet, place, -place*w[a]*w[c])[0]
            reach = np.linalg.solve(vectors, force.ravel()).real[pick]/(speed**2-(w[a]+w[c])**2)
            part.append(8*action*reach**2/self.load)
        return speed, np.array(part).T

    def beat(self, J):
        """Answer of the geometry to the beat between wave and detector. A launch on it leaves no free swing"""
        w = self.packet.tone[:2]
        c = J/2/np.sqrt(w[0]*w[1])*np.array([[0, 1], [1, 0]])
        force = np.zeros((6, self.n))
        force[:3] = self.stress(self.still, self.packet, c, c*w[0]*w[1])[0]
        size = force.size
        y = -np.linalg.solve(self.matrix[:size, :size]+(w[1]-w[0])**2*np.eye(size), force.ravel()).reshape(6, -1)
        y[0] -= self.axis(y)
        return y

    def solve(self, J, phase, kick=0.):
        """All of the packet in the wave. Solve the constraints for the slow velocity ``kick``.

        Returns the state and what is left of the integrated constraint."""
        n, zero = self.n, np.zeros_like(self.still)
        if self.solves is None:
            e = np.zeros((n, *zero.shape), complex)
            e[:, :3] = 1e-25j*np.eye(n)[:, None]
            h = np.array([self.rhs(self.still+z, zero, True)[0].imag for z in e]).T/1e-25
            p = np.array([self.rhs(self.still, z, True)[1].imag for z in e]).T/1e-25
            self.solves = (lu_factor(np.block([[h, np.ones((n, 1))], [self.eq[0, None], np.zeros((1, 1))]])),
                           lu_factor(np.vstack([p[:-1], self.eq[0]])))
        modes, w = self.packet, self.packet.tone[:2]
        T, pair = modes.basis(self.nodes), modes.normal[:, :2]
        y, v = self.still.copy(), zero.copy()
        y[:6] += self.beat(J)
        y[6:] = (pair@(np.sqrt(J/w)*np.cos(phase))).reshape(2, -1)@T.T
        rates = (pair@(-np.sqrt(J*w)*np.sin(phase))).reshape(2, -1)@T.T
        v[:6] = kick
        for _ in range(12):
            d = y-self.still
            v[6:] = rates*np.exp([-d[1]-3*d[2], -d[1]+3*d[2]])
            C, M = self.rhs(y, v, True)
            step = lu_solve(self.solves[0], np.r_[C, 0])
            y[:3] -= step[:-1]
            v[:3] -= lu_solve(self.solves[1], np.r_[M[:-1], 0])
            if np.abs(step[:-1]).max() < 1e-15:
                break
        return y, v, step[-1]

    def matched(self, phase=0.):
        """The action for which this start needs no slow velocity. It is close to that of the packet at rest"""
        J = self.load*np.array([1, 1.001])
        left = [self.solve(x, phase)[2] for x in J]
        for _ in range(8):
            new = J[1]-left[1]*(J[1]-J[0])/(left[1]-left[0])
            J, left = [J[1], new], [left[1], self.solve(new, phase)[2]]
            if abs(J[1]/J[0]-1) < 1e-13 or left[1] == left[0]:
                break
        return J[1]

    def swing(self, which):
        """One of the two slow changes of the empty space, with a regular axis"""
        y = self.modes[which, :6].copy()
        y[0] -= self.axis(y)
        return y

    def launch(self, J, phase=0., sign=1):
        """Exact start for another action J. The slower swing pays for a surplus, the faster one takes a deficit"""
        over = self.solve(J, phase)[2]
        for which in (0, 1):
            size = 1e-6
            for _ in range(30):                      # the constraint is nearly linear in the square of the velocity
                y, v, left = self.solve(J, phase, sign*size*self.swing(which))
                ratio = over/(over-left) if left != over else -1.
                if not ratio > 0 or abs(ratio-1) < 1e-12:
                    break
                size *= np.sqrt(ratio)
            if ratio > 0:
                return y, v
        raise ValueError("neither slow swing can pay for this packet")

    def share(self, y, v):
        """The detector's part of the action J of the packet at rest. States may have one more axis"""
        modes, still = self.packet, self.still
        T = modes.basis(self.nodes)
        form, drag = T@modes.form, T@(modes.lag@modes.form)
        w = self.integral/self.circle
        Q = (w*form*np.exp(still[1]-3*still[2])/(self.m2*self.R**6))@y[7]
        P = (w*drag)@(np.exp(y[1]+3*y[2])*v[6])+(w*form/(self.m2*self.R**6))@(np.exp(y[1]-3*y[2])*v[7])
        return (modes.nu*Q**2+P**2/modes.nu)/2/self.load

    def wide(self):
        """A copy whose arrays have one more axis for several states side by side"""
        new = copy.copy(self)
        for name in ARRAYS+["background_C"]:
            setattr(new, name, getattr(self, name)[:, None])
        new.background_acc = self.background_acc[..., None]
        return new


class Stepper:
    """Implicit Radau collocation for y'' = f(y, y') and several states side by side.

    The Newton matrix is the linear part of the empty space. A Chebyshev grid with n nodes doesn't resolve
    frequencies above about 0.8 n, and some of these modes grow. Two things stop this: a drag on their velocities, and
    the method's own damping at a large time step. A drag that starts lower doesn't fit a changed geometry, and a
    step below 0.15 damps too little for n < 60. Either lets grid modes grow while the circle is far from rest.
    """

    def __init__(self, model, dt, stages=5, tol=1e-11, most=40, cut=.8):
        self.model, self.dt, self.tol, self.most = model, dt, tol/dt**2, most
        x = np.polynomial.Polynomial([0, 1])
        c = np.sort((x**(stages-1)*(x-1)**stages).deriv(stages-1).roots().real)
        powers = np.arange(stages)
        A = dt*(c[:, None]**(powers+1)/(powers+1))@np.linalg.inv(c[:, None]**powers)
        self.stages, self.A, self.AA, self.c = stages, A, A@A, dt*c
        values, vectors = np.linalg.eig(model.matrix)
        real = vectors.real.copy()                   # complex pairs only get their real part, iteration does the rest
        for i in np.flatnonzero(values.imag > 0):
            real[:, np.argmin(abs(values-values[i].conj()))] = vectors[:, i].imag
        self.vectors, self.back = real, np.linalg.inv(real)
        self.drag = np.maximum(np.sqrt(abs(values))-cut*model.n, 0)[:, None, None]
        self.solve = np.linalg.inv(np.eye(stages)-values.real[:, None, None]*self.AA+self.drag*A).transpose(0, 2, 1)
        self.wide = model.wide()

    def step(self, y, v):
        """One time step for states (fields, nodes, states). Also returns which of them have converged"""
        shape, n = y.shape, self.stages
        flat = lambda a: a.reshape(-1, shape[2]*n)
        Y0, V0, rate = y[..., None]+v[..., None]*self.c, v[..., None], (self.back@v.reshape(-1, shape[2]))[..., None]
        k, mode = np.zeros((*shape, n)), np.zeros((shape[0]*shape[1], shape[2], n))
        for _ in range(self.most):
            Y, V = Y0+k@self.AA.T, V0+k@self.A.T
            f = self.wide.rhs(Y.reshape(*shape[:2], -1), V.reshape(*shape[:2], -1))
            miss = (self.back@flat(f)).reshape(mode.shape)-mode-self.drag*(rate+mode@self.A.T)
            change = miss@self.solve
            mode += change
            change = (self.vectors@flat(change)).reshape(k.shape)
            k += change
            worst = np.abs(change).max(axis=(0, 1, 3))
            if np.all((worst < self.tol) | ~(worst < 1e9)):
                break
        return y+self.dt*v+k@self.AA[-1], v+k@self.A[-1], worst < self.tol


COLUMNS = "circle neck detector constraint axis".split()


def follow(model, starts, periods, dt, stop=.3, parts=20):
    """Follow several starts for some exchange times, or until the log of the circle has changed by ``stop``.

    Returns the times in exchange times, one row of ``COLUMNS`` for each time and start (nan after its end), and when
    and why each of them ended: held, gone, or not converged."""
    y, v = [np.stack(a, -1) for a in zip(*[start[:2] for start in starts])]
    T, count = model.packet.time, len(starts)
    per = int(np.ceil(T/dt/parts))*parts                            # so that the full exchange times are on the grid
    s, every, total = Stepper(model, T/per), per//parts, int(round(periods*per))
    left, end, why = np.arange(count), np.full(count, float(periods)), ["held"]*count
    times, rows = [], []

    def drop(which, reason, t):
        for a in left[which]:
            end[a], why[a] = t, reason
        return y[..., ~which], v[..., ~which], left[~which]

    for i in range(total+1):
        circle = model.eq[1]@y[1]
        if i % every == 0:
            row = np.full((count, len(COLUMNS)), np.nan)
            C = np.abs(s.wide.rhs(y, v, True)[0])*model.p["b"]**2
            row[left] = np.stack([circle, model.tip[2]@(y[2]-model.still[2][:, None]), model.share(y, v),
                                  np.median(C, 0), np.abs(model.tip[0]@(y[0]-y[1]))], -1)
            times.append(i/per)
            rows.append(row)
        y, v, left = drop(~(np.abs(circle) < stop), "gone", i/per)
        if i == total or not len(left):
            break
        y, v, good = s.step(y, v)
        y, v, left = drop(~good, "not converged", i/per)
        if not len(left):
            break
    return dict(t=np.array(times), rows=np.array(rows), end=end, why=why)
