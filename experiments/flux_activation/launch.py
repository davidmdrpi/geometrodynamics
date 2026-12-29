"""Same original action and local energy, different radial stresses."""
from types import SimpleNamespace

import numpy as np
from scipy.integrate import solve_ivp

from geometrodynamics.waves.vortex_energy import Coordinate, Samples, apply, change, source
from geometrodynamics.waves.vortex_packet import K, pull

TIMES = (.003125, .00625, .0125, .025, .05, .1, .2, .5, 1.)


def geometry(ref, s, mass):
    """Use the auxiliary equilibrium only as coordinates and initial geometry."""
    gap = s.wound-ref.wound
    if gap <= 0:
        raise ValueError("packet would require negative energy")

    def fields(ell):
        f = s.fields(ell)
        N, W, R = f['N'], f['W'], f['R']
        f['ddW'] = (-W*((f['Lambda']+f['U'])/2-f['H']**2/4+3*f['B']**2/4)
                    - f['g']**2/W - f['dW']*(f['dN']/N+3*f['dR']/R))
        f['wound'] = ref.wound
        radial = gap*(N*f['dchi'])**2
        angular = gap*(N*np.sin(f['chi'])/R)**2
        f['hamiltonian'] = (radial+3*angular)/2
        acc = np.zeros((8, len(ell)))
        acc[2] = -angular
        acc[0] = (-radial+3*angular)/2
        f['acceleration'] = acc
        return f

    # chi(l) = chi_0 + chi''(0) l²/2 + O(l⁴)
    theta = s.fields(np.array([s.tip*s.b]))['chi'][0]
    theta -= .75*np.sin(theta)*np.cos(theta)*s.tip**2
    scale = gap*(np.sin(theta)/s.b)**2
    return dict(b=s.b, end=s.end, lapse=s.lapse, mass=s.mass, vev=s.v, fields=fields,
                q2=ref.q2, mass_vector=mass, analytic_axis=True, scale=scale)


def initial(grid, fraction, sign=1):
    if not 0 <= fraction < 1 or sign not in (-1, 1):
        raise ValueError('invalid mixture')
    p = grid.p
    y = np.zeros((8, len(grid.ell)))
    v = np.zeros_like(y)
    y[7] = sign*p['b']**3*np.sqrt(3*p['scale']*fraction/K)
    kinetic = 2*grid.background_C/K-grid.N**2*y[7]**2/grid.R**6
    if not np.all(kinetic > 0):
        raise ValueError('insufficient kinetic budget')
    v[6] = np.sqrt(kinetic)
    return y, v


def check(p, n, fraction, sign=1):
    grid, _ = Samples.monitor(SimpleNamespace(p=p, n=n, coord=Coordinate(p)))
    y, v = initial(grid, fraction, sign)
    C, M = grid.rhs(y, v, True)
    acceleration = grid.rhs(y, v)
    acc = acceleration[2]/grid.N**2
    eps = 1.e-22j
    jerk = grid.rhs(y+eps*v, v+eps*acceleration)[2].imag/eps.imag/grid.N**3
    scale = p['scale']
    return dict(fraction=fraction, sign=sign, n=n,
                normalized_jerk=(grid.tip[2]@jerk)*p['b']**3/(scale*pull(p)),
                normalized_acceleration=grid.tip[2]@acc/scale,
                relative_energy_error=max(abs(C/grid.background_C)),
                momentum=max(abs(M)), min_kinetic_share=min(K*v[6]**2/(2*grid.background_C)))


def evolve(p, n, fraction, sign=1, times=TIMES):
    """Undamped cosine collocation, check constraints off the evolution nodes."""
    coord = Coordinate(p)
    m = 2*n
    theta = (np.arange(m)+.5)*np.pi/(2*m)
    g = Samples(p, coord, theta)
    T, D, DD = coord.basis(theta, n)
    project = T.transpose(0, 2, 1)*2/m
    project[~np.array(g.odd), 0] *= .5
    u, l = g.w, g.r
    drift = np.array([0*u, 2*(u+3*l), u+3*l, u+3*l, 3*(u+l), 3*(u+l), u+3*l, u-3*l])
    wave = DD+drift[..., None]*D
    y, v = initial(g, fraction, sign)
    z = np.array([apply(project, change(a)) for a in (y, v)])

    def rhs(t, state):
        q, r = state.reshape(z.shape)
        force = np.array(source(g, apply(T, q), apply(D, q), apply(T, r)))
        acc = apply(project, apply(wave, q)+force)
        return np.stack([r, acc]).ravel()

    sol = solve_ivp(rhs, (0., times[-1]), z.ravel(), t_eval=times, method="DOP853",
                    atol=1e-18, rtol=1e-11, max_step=.25/n)
    if not sol.success:
        raise ValueError(sol.message)
    monitor, basis = Samples.monitor(SimpleNamespace(p=p, n=n+16, coord=coord))
    out = []
    for t, state in zip(sol.t, sol.y.T):
        q, r = state.reshape(z.shape)
        point = [change(apply(basis[:, :, :n], a), -1) for a in (q, r)]
        C, M = monitor.rhs(*point, True)
        out.append(dict(time=t, log_tip=q[2].sum(), tip_rate=r[2].sum(),
                        axis=abs((q[0]-q[1]).sum()), C=max(abs(C)), M=max(abs(M))))
    return dict(n=n, fraction=fraction, sign=sign, samples=out)
