"""Independent characteristic check for the reflected two-mode boundary solve."""
import json

import numpy as np
from scipy.integrate import cumulative_trapezoid, simpson

from .field_only_two_time import EPOCH, LENGTH, OUT, matched_force, measured, solve_boundary


def profiles(x):
    """Continuum-normalized cut profiles and their derivatives in x=s/L."""
    inside = abs(x) < 3/8
    k = 4*np.pi/3
    c = np.cos(k*x)
    bump = np.where(inside, c**6, 0.)
    derivative = np.where(inside, -6*k*c**5*np.sin(k*x), 0.)
    return np.array([bump, x*bump]), np.array([derivative, bump+x*derivative])


class CharacteristicLine:
    def __init__(self, tracker, steps_per_transit):
        self.lag = steps_per_transit
        self.dt = LENGTH/self.lag
        self.start, self.stop = tracker.START, tracker.STOP
        self.time = self.start+self.dt*np.arange(int(np.ceil((self.stop-self.start)/self.dt))+1)
        self.a = tracker.scale(self.time)
        self.x = np.linspace(-.5, .5, self.lag+1)
        phi, deriv = profiles(self.x)
        norms = np.sqrt(simpson(phi*phi, x=self.x, axis=1))
        self.phi, self.deriv = phi/norms[:, None], deriv/norms[:, None]
        st = np.arange(24801)*.000125
        self.force = np.interp(self.time-EPOCH, st, matched_force(st, 80), left=0., right=0.)

    def integrate(self, coeff, modes, drive, linear, record=False):
        coeff = np.atleast_2d(coeff)
        init_v = coeff[:, modes:] @ self.phi[:modes]
        slope = coeff[:, :modes] @ self.deriv[:modes]
        # Waves incident on each endpoint from the initial slice, until L.
        left_in = (init_v+slope)/2
        right_in = (init_v-slope)[:, ::-1]/2
        initial = np.stack((left_in, right_in), axis=-1)
        emit = np.zeros((len(self.time), len(coeff), 2))
        p = np.zeros((len(coeff), 2))
        q = np.zeros_like(p)
        velocity = np.zeros_like(p)
        trace = np.zeros((len(self.time), 4)) if record else None
        for i in range(len(self.time)-1):
            incoming = initial[:, i] if i < self.lag else emit[i-self.lag, :, ::-1]
            emit[i] = velocity-incoming
            next_in = initial[:, i+1] if i+1 < self.lag else emit[i+1-self.lag, :, ::-1]
            load = incoming+next_in
            load[:, 0] += drive*(self.force[i]+self.force[i+1])/2
            # Trapezoidal p' = F + 2*incoming - v, solve local endpoint
            # equation for the new p. The contraction factor is dt/(2*a).
            rhs = p + self.dt*(load-velocity/2)
            new_p = rhs.copy()
            a = self.a[i+1]
            for _ in range(4):
                new_v = new_p/(a if linear else np.hypot(a, new_p))
                new_p = rhs-self.dt*new_v/2
            new_v = new_p/(a if linear else np.hypot(a, new_p))
            q += self.dt*(velocity+new_v)/2
            velocity, p = new_v, new_p
            if record:
                trace[i+1] = [*q[0], *velocity[0]]
        emit[-1] = velocity-emit[-1-self.lag, :, ::-1]
        # At the true final cut, reconstruct u and u_t from the two waves
        # in transit. The left endpoint sets only the integration constant.
        distance = LENGTH*(self.x+.5)
        right = np.array([np.interp(self.stop-distance, self.time, y) for y in emit[:, :, 0].T])
        left = np.array([np.interp(self.stop-LENGTH+distance, self.time, y) for y in emit[:, :, 1].T])
        # q at the true (off-grid) cut from the last interval.
        q_end = q-(self.time[-1]-self.stop)*velocity
        u = q_end[:, :1]+cumulative_trapezoid(left-right, distance, axis=1, initial=0.)
        v = left+right
        def project(field):
            if modes == 0:
                return np.empty((len(field), 0))
            return simpson(field[:, None, :]*self.phi[None, :modes, :], x=self.x, axis=-1)
        final = np.column_stack((project(u/LENGTH), project(v)))
        if record:
            return final[0], trace, float(abs(u[0, -1]-q_end[0, 1]))
        return final


def run(tracker, out=OUT):
    results = {}
    for n in (128, 256, 512):
        line = CharacteristicLine(tracker, n)
        coeff, signs, singular, count = solve_boundary(line, 2, True, True)
        final, trace, end_error = line.integrate(coeff, 2, True, False, record=True)
        # Interpolate to a truly symmetric time mesh before mirroring.
        time = np.linspace(line.start, line.stop, len(trace))
        symmetric = np.column_stack([np.interp(time, line.time, col) for col in trace.T])
        line.time, line.a = time, tracker.scale(time)
        initial_v = coeff[2:] @ line.phi
        initial_slope = coeff[:2] @ line.deriv
        initial_momentum = LENGTH*simpson(initial_v, x=line.x)
        initial_energy = LENGTH/2*simpson(initial_v**2+initial_slope**2, x=line.x)
        results[n] = dict(coeff=coeff.tolist(), initial_momentum=float(initial_momentum),
                          initial_energy=float(initial_energy), field_error=float(abs(final-signs*coeff).max()),
                          endpoint_reconstruction_error=end_error, singular_values=singular.tolist(),
                          nonlinear_corrections=count, **measured(tracker, line, symmetric))
    out.mkdir(parents=True, exist_ok=True)
    (out/"characteristics.json").write_text(json.dumps(results, indent=2, allow_nan=False)+"\n")
    return results


if __name__ == "__main__":
    import two_pair_identity
    run(two_pair_identity)
