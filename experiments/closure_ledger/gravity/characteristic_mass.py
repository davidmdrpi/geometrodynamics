"""5D Einstein–Maxwell–scalar incoming null cones in an areal-radius gauge."""
from typing import NamedTuple

import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
from scipy.special import beta, betainc

from .subgap_neck import reference


class Cone(NamedTuple):
    r: np.ndarray
    jac: np.ndarray
    xi: np.ndarray
    k: np.ndarray
    mass: np.ndarray
    F: np.ndarray
    theta: np.ndarray
    fp: np.ndarray
    rate: np.ndarray
    foot_log_rate: float
    foot_mass: float
    log_ratio: np.ndarray


def integral(f, h, reverse=True):
    """Cumulative integral from the left, or to the right, by corrected trapezoids."""
    slope = np.gradient(f, edge_order=2)
    panels = h * ((f[1:] + f[:-1]) / 2 - np.diff(slope) / 12)
    if reverse:
        return np.r_[np.cumsum(panels[::-1])[::-1], 0.]
    return np.r_[0., np.cumsum(panels)]


class Neck:
    def __init__(self, gap, epsilon, cells, stretch):
        self.ref = ref = reference(gap)
        self.a, self.b, self.c = a, b, c = ref['squared_horizons']
        self.mu, self.q = ref['mu'], ref['charge']
        self.load = epsilon * ref['mass_gap']
        self.lo, self.width = b + .3*(b-a), 2.7*(b-a)
        roots = np.roots([1., -2., 2*(self.mu+self.load), -2*self.q**2])
        if np.max(abs(roots.imag)) > 1e-12:
            raise ValueError('loaded exterior needs three distinct real horizons')
        self.outer = np.sort(roots.real)
        if self.lo + self.width >= self.outer[-1]:
            raise ValueError('initial shell reaches the cosmological turning sphere')
        self.rc = np.sqrt(self.outer[-1])
        self.h = 1/cells
        y = np.linspace(0., 1., cells+1)
        self.y, self.stretch = y, stretch
        radii = np.sqrt([a,b,c])
        coeff = np.array([-1,1,-1])/(2*np.asarray(ref['kappa']))
        def tortoise(r):
            return np.dot(coeff, np.log(abs((r-radii)/(r+radii))))
        foot = np.sqrt(self.lo)
        center = brentq(lambda r: tortoise(r)-tortoise(foot),
                        np.nextafter(radii[0],radii[1]), np.nextafter(radii[1],radii[0]),
                        xtol=1e-15)
        eta = np.arcsin(np.sqrt((center**2-a)/(b-a)))
        tau = quad(lambda t: np.sqrt(2*(a+(b-a)*np.sin(t)**2)/(c-a-(b-a)*np.sin(t)**2)),
                   eta, np.pi/2)[0]
        # State: center radius, log foot distance, proper time, center mass
        # increment, integrated radial velocity, interior scalar gradients.
        self.initial = np.r_[center, np.log(self.rc-foot), tau, 0.,
                             -np.sqrt(-self.metric(center)), np.zeros(cells-1)]

    def metric(self, r):
        s = r*r
        return (s-self.a)*(s-self.b)*(self.c-s)/(2*s*s)

    def fields(self, state):
        center, logdist = state[:2]
        dist = np.exp(logdist)
        foot = self.rc-dist
        s = foot**2
        z = np.clip((s-self.lo)/self.width, 0., 1.)
        m_foot = self.load*betainc(9,9,z)
        if z == 1:
            a,b,_ = self.outer
            slope = (s-a)*(s-b)*(self.rc+foot)/(2*s*s)
            f_foot = slope*dist
        else:
            f_foot = self.metric(foot)-m_foot/s
            slope = f_foot/dist
        # Resolve both the neck and the outgoing pulse near the cosmological
        # sphere. Differentiate the normalized logistic map at fixed grid label.
        B = min(14., np.logaddexp(0.,np.log(.1)-logdist))
        Bdot = 0. if B >= 14. else slope*.1/(.1+dist)
        A, y = self.stretch, self.y
        t = 1/(1+np.exp(A-(A+B)*y))
        norm = t[-1]-t[0]
        shape = (t-t[0])/norm
        jac = (foot-center)*(A+B)*t*(1-t)/norm
        moving = (foot-center)*Bdot*(y*t*(1-t)-shape*t[-1]*(1-t[-1]))/norm
        r = center+(foot-center)*shape
        dm_ds = self.load*(z*(1-z))**8/(self.width*beta(9,9))
        grad = np.sqrt(6*dm_ds/s)
        xi = np.r_[state[5], state[5:], 0.]
        if grad:
            xi[-1] = foot**1.5*grad/np.sqrt(f_foot)
        theta_foot = .5*f_foot*xi[-1]
        base = self.metric(r)
        for _ in range(12):
            log_ratio = -integral(xi**2*jac/(3*r*r), self.h)
            k = .5*np.exp(log_ratio)
            mass = (k[0]*state[3]+integral(k*base*xi**2*jac/3, self.h, False))/k
            F = base-mass/r**2
            speed = k*F
            theta = theta_foot+integral(1.5*speed*xi*jac/r, self.h)
            if F[0] >= 0 or np.min(k) < 1e-12 or not np.isfinite(F).all():
                raise ArithmeticError('trapped areal chart or lapse limit')
            center_xi = -theta[0]/speed[0]
            if abs(center_xi-xi[0]) < 1e-12*(1+abs(center_xi)):
                break
            xi[0] = center_xi
        else:
            raise ArithmeticError('reflection boundary iteration limit')
        fp = 2*(self.mu+mass)/r**3-4*self.q**2/r**5-r
        rate = (speed-2*speed[0]*(1-shape)-f_foot*shape-moving)/jac
        return Cone(r, jac, xi, k, mass, F, theta, fp, rate, slope, m_foot, log_ratio)

    def rhs(self, state, fields):
        r, jac, xi, k, mass, F, theta, fp, rate, slope, _, _ = fields
        tau_dot = 2*k[0]*np.sqrt(-F[0])
        stress = (theta[0]/(r[0]**1.5*k[0]))**2/(-F[0])
        acc = r[0]/2-(self.mu+mass[0])/r[0]**3+2*self.q**2/r[0]**5-r[0]*stress/6
        deriv = np.gradient(xi, self.h, edge_order=2)
        # Third-order upwind derivative on the moving mesh. Centered
        # second order at the first/last interior point.
        deriv[2:-2] = np.where(rate[2:-2]>=0,
            (xi[:-4]-6*xi[1:-3]+3*xi[2:-2]+2*xi[3:-1])/(6*self.h),
            (-xi[4:]+6*xi[3:-1]-3*xi[2:-2]-2*xi[1:-3])/(6*self.h))
        scalar = -rate*deriv-1.5*theta/r-k*fp*xi
        return np.r_[2*k[0]*F[0], -slope, tau_dot, 2*theta[0]**2/(3*k[0]),
                     tau_dot*acc, scalar[1:-1]]


def run(gap=.05, epsilon=.005, cells=192, stretch=5., duration=200., outputs=20, clock_targets=()):
    if not (0 < gap < 1 and epsilon >= 0 and cells >= 16 and stretch > 0 and duration > 0 and outputs >= 1):
        raise ValueError("invalid geometry, load, mesh or output interval")
    model = Neck(gap,epsilon,cells,stretch)
    state = model.initial.copy()
    v = 0.
    samples, clocks = [], []
    targets = iter(sorted(t for t in clock_targets if t >= state[2]))
    next_clock = next(targets, np.inf)
    stop = 'requested advanced time'
    max_step = .2
    steps = 0
    # At fixed computational y compare neighboring cones for the unused
    # lapse equation. Remove the known vacuum part before differencing.
    def sample(v, state, fields, rhs):
        r,jac,xi,k,mass,F,theta,fp,rate,_,m_foot,_ = fields
        dt = min(.0001, .05*model.h/(1+np.max(abs(rate))))
        left = model.fields(state-dt*rhs)
        right = model.fields(state+dt*rhs)
        dlogk = (right.log_ratio-left.log_ratio)/(2*dt)
        dlogk += rate*jac*xi**2/(3*r*r)
        fp0 = 2*model.mu/r**3-4*model.q**2/r**5-r
        C0 = .5+3*model.mu/r**4-10*model.q**2/r**6
        residual = np.gradient(dlogk+(k-.5)*fp0+k*(fp-fp0),model.h,edge_order=2)/jac
        residual += (2*k-1)*C0+6*k*mass/r**4+xi*theta/r**3
        core = (r <= np.sqrt(model.b))
        core[:2] = False
        core[-2:] = False
        peak = np.argmax(abs(residual[2:-2]))+2
        return dict(v=v,tau=state[2],r=r[0],U=-np.sqrt(-F[0]),U_acc=state[4],
                    delta_mu=mass[0],delta_mu_inward=mass[0]+.5*(m_foot-mass[-1])/k[0],
                    foot_mass_error=mass[-1]-m_foot,min_k=np.min(k),
                    sigma_residual_peak_r=r[peak],sigma_residual_core_max=np.max(abs(residual[core])),
                    sigma_residual_rms=np.sqrt(np.mean(residual[2:-2]**2)),
                    sigma_residual_max=np.max(abs(residual[2:-2])))
    fields=model.fields(state)
    for target in np.linspace(0.,duration,outputs+1):
        try:
            while v < target-1e-12:
                cfl = .6*model.h/max(1e-12,np.max(abs(fields.rate)))
                h = min(target-v,max_step,cfl)
                if cfl < 1e-9:
                    raise ArithmeticError('CFL time step limit')
                a=model.rhs(state,fields)
                y=state+h*a/2
                b=model.rhs(y,model.fields(y))
                y=state+h*b/2
                c=model.rhs(y,model.fields(y))
                y=state+h*c
                d=model.rhs(y,model.fields(y))
                new=state+h*(a+2*b+2*c+d)/6
                fresh=model.fields(new)
                if next_clock <= new[2]:
                    end_rhs = model.rhs(new, fresh)
                    # Hermite dense output stays within this accepted RK step.
                    def dense(w):
                        return ((1+2*w)*(1-w)**2*state+w*(1-w)**2*h*a
                                +w*w*(3-2*w)*new+w*w*(w-1)*h*end_rhs)
                    while next_clock <= new[2]:
                        w = brentq(lambda z: dense(z)[2]-next_clock, 0., 1.)
                        event = dense(w)
                        cone = model.fields(event)
                        clocks.append(sample(v+w*h,event,cone,model.rhs(event,cone)))
                        next_clock = next(targets, np.inf)
                state, fields = new, fresh
                v+=h
                steps+=1
            samples.append(sample(v,state,fields,model.rhs(state,fields)))
        except ArithmeticError as exc:
            stop=str(exc)
            break
    return dict(gap=gap,epsilon=epsilon,cells=cells,stretch=stretch,steps=steps,
                stop=stop,last_accepted_v=v,reference=model.ref,load=model.load,samples=samples,clocks=clocks)
