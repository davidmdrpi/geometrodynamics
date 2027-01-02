"""Locate a velocity fold without dividing by the vanishing rate determinant."""
from dataclasses import dataclass

import numpy as np
from scipy.integrate import solve_ivp

from geometrodynamics.bulk.auxiliary_focusing import Sheet, stiff_wall_determinant, weights
from geometrodynamics.bulk.palatini_core import MULT, STRESS, kretschmann


@dataclass
class Fold:
    model: object

    def evaluate(self, y, report=False):
        m, e = self.model, self.model.eps
        if e <= 0:
            raise ValueError("positive coupling only")
        w, r, a, b, _, ct, _, pt, _, electric, ld = y[:11]
        terms, rates, force = m.terms(y)
        _, vacuum, sigma, magnetic, wall, dual = terms
        # The sphere pressure factor is evolved. The other two follow by sums
        # and differences which cancel the dominant kinetic term analytically.
        d = np.exp(ld)
        pressure = d+2*e*(sigma+wall-magnetic-dual)
        density = 2-d+2*e*(vacuum+2*sigma+magnetic+dual)
        factors = np.array([density, pressure, d])
        if min(factors.real) <= 0:
            raise ValueError("deformation left regular branch")
        # For small stress use the accurately evaluated entry differences.
        direct = e*(STRESS@terms)
        logs = np.log(factors)
        weak = abs(direct) < 1e-5
        logs[weak] = np.log1p(direct[weak])
        log_c = MULT@logs/4
        omega = np.exp(log_c)/factors
        ricci = -np.expm1(logs-log_c)/e
        lapse = np.sqrt(omega[0])
        # Unknowns are physical volume rate / d and physical sphere rate.
        change = np.array([[d/2, -1.5], [0., 1.]])
        rates[:, :2] = rates[:, :2]@change
        rates[0, 1] = 0.  # exactly zero, since K' contains -2K(2h+3j)
        logd = e*(STRESS@rates)/factors[:, None]
        corr = (MULT@logd/4-logd[1:])/2
        matrix = change+corr[:, :2]
        drive = lapse*y[2:4]-corr[:, 2]
        (aa, ab), (ba, bb) = matrix
        det = 2*(aa*bb-ab*ba)
        scaled = 2*np.array([bb*drive[0]-ab*drive[1], aa*drive[1]-ba*drive[0]])
        h, j = change@scaled
        th, drag = 2*a+3*b, d*scaled[0]
        if th.real >= 0:
            raise ValueError("auxiliary clock")
        if report == "slope":
            return det
        if report:
            residual, rho = m.constraint(y, omega, ricci)
            return dict(det=det, d=d, ratio=pressure/d, forcing=j*np.sqrt(e),
                        limit_det=stiff_wall_determinant(d, pressure/d),
                        hamiltonian=abs(residual/rho), pressure_error=max(abs((factors-1)-direct)),
                        radius=np.exp(r), plane=np.exp(w), inward=-(a+3*b)/(m.initial_plane*
                        np.exp(w)*np.sqrt(omega[1])), elapsed=y[11], light=y[12],
                        gravity=y[13], clock=y[14], integrals=y[15:].tolist())
        bend = 2*(m.matter.length/m.matter.radius)**2*np.exp(-2*r)/omega[2]
        qtick = det/(-th)
        tick = qtick/lapse
        light = m.matter.length/m.initial_plane*np.exp(-w)*tick
        grav = light*np.sqrt(omega[0]/omega[1])
        scale = -th*lapse
        return np.r_[h/scale, j/scale, qtick*(ricci[1]-th*a), qtick*(ricci[2]-th*b-bend),
                     tick*ct, tick*force[0]-drag*ct/scale, tick*pt, tick*force[1]-drag*pt/scale,
                     tick*force[2], tick*force[3]-2*h*electric/scale,
                     logd[2]@np.r_[scaled, det]/scale, tick, light, grav, det,
                     weights(factors)*[qtick, tick, grav, light]]

    def curvature(self, y):
        """Physical K in entry units using regular-clock derivatives."""
        v = self.evaluate(y)
        derivative = self.evaluate(y+1e-22j*v).imag/1e-22
        h, j = v[:2]/v[11]
        u, w = (derivative[:2]-np.array([h, j])*derivative[11])/v[11]**2+[h*h, j*j]
        m = self.model.matter
        return kretschmann(h, j, u, w, (m.length/m.radius)**2*np.exp(-2*y[1]))

    def asymptote(self, state, sol, last):
        v = self.evaluate(state)
        trial = state+1e-22j*v
        slope = self.evaluate(trial, "slope").imag/1e-22
        beta = -self.evaluate(trial)[11].imag/2e-22
        coefficient = (2*v[0]**2+3*v[1]**2)/(4*beta)
        # Integrate the last ticks directly instead of subtracting nearly equal times.
        x, w = np.polynomial.legendre.leggauss(8)
        checks = []
        for gap in (.01, .001, .0001):
            left = last-gap
            dt = gap/2*sum(weight*self.evaluate(sol(left+gap*(xi+1)/2))[11]
                           for xi, weight in zip(x, w, strict=True))
            checks.append(dict(gap=gap, remaining=dt,
                               scaled=self.curvature(sol(left))*dt**3))
        return dict(slope=slope, beta=beta, coefficient=coefficient, checks=checks)

    def solve(self, initial, fine):
        m = self.model
        start = np.r_[initial[:10], np.log1p(m.eps*(STRESS@m.terms(initial)[0])[2]), np.zeros(8)]

        def fold(t, y):
            return self.evaluate(y, True)["det"]

        def turn(t, y):
            return self.evaluate(y, True)["forcing"]

        def first(t, y):
            return y[10]-np.log(.01)

        fold.terminal = True
        sol = solve_ivp(lambda t, y: self.evaluate(y), (0, 80), start, method="DOP853",
                        dense_output=True, events=(fold, turn, first), max_step=.025 if fine else .06,
                        rtol=2e-11 if fine else 2e-9, atol=1e-33)
        if sol.status != 1 or len(sol.y_events[2]) != 1:
            raise ValueError(sol.message)
        records = [self.evaluate(z, True) for z in sol.y.T]
        end = records[-1]
        sheet = Sheet.from_entry(m, m.diagnostics(initial))
        fractions = end["integrals"]/sheet.budgets(end["inward"])
        return dict(end=end, law=self.asymptote(sol.y[:, -1], sol.sol, sol.t[-1]),
                    turns=[self.evaluate(z, True) for z in sol.y_events[1]],
                    primary=self.evaluate(sol.y_events[2][0], True),
                    fractions=fractions.tolist(), max_error=max(r["hamiltonian"] for r in records),
                    max_drift=max(r["pressure_error"] for r in records),
                    min_growth=min(np.diff([r["inward"] for r in records])))
