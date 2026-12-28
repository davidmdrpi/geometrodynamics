"""Smooth two-axis extension of the constrained #444 data. See docs/vortex_closed.md."""

import numpy as np

from .vortex_tail import K, RHO


def switch(u):
    """Flat step and its first two ordinary derivatives."""
    if u <= 0 or u >= 1:
        return float(u >= 1), 0., 0.
    # Logistic of 1/(1-u) - 1/u. Return the machine limit in the flat ends.
    if min(u, 1-u) < .001:
        return float(u > .5), 0., 0.
    a, b = 1/u, 1/(1-u)
    p = np.exp(-a)/(np.exp(-a)+np.exp(-b))
    dp = p*(1-p)*(a*a+b*b)
    return p, dp, dp*(1-2*p)*(a*a+b*b)+2*p*(1-p)*(b**3-a**3)


def step(x, left, right):
    """Step with radial Euler derivatives d = x d/dx."""
    f, u, v = switch((x-left)/(right-left))
    k = x/(right-left)
    return np.array([f, k*u, k*u+k*k*v])


def product(a, b):
    return np.array([a[0]*b[0], a[1]*b[0]+a[0]*b[1],
                     a[2]*b[0]+2*a[1]*b[1]+a[0]*b[2]])


def constant(c):
    return np.array([c, 0., 0.])


def taper(x, T):
    """Integral of a flat window in log x, with its first two Euler derivatives."""
    from scipy.integrate import quad

    left, right = 64*T, .25
    width = np.log(2.)
    total = np.log(right/left)-width
    if x <= left:
        return constant(0.)
    if x >= right:
        return constant(total)
    if 2*left <= x <= right/2:
        return np.array([np.log(x/left)-width/2, 1., 0.])
    rising = x < 2*left
    u = np.log(x/left if rising else right/x)/width
    area = width*quad(lambda t: switch(t)[0], 0, u, epsabs=1.e-14, epsrel=1.e-13)[0]
    value, slope, _ = switch(u)
    return np.array([area if rising else total-area, value, (1 if rising else -1)*slope/width])


def profiles(data, x, flux, *, slow=False):
    """Northern gauge. Eight values and Euler derivatives, then scaled free rates.

    Positions here use regular w but physical A_theta, g and Pi.
    The electric velocity is T Pi_t. Rows 0 and 3 of rates are placeholders.
    """
    T = float(data["T"])
    if not 0 < x <= 2:
        raise ValueError("use the open northern half including its equator")
    q, v = np.array([data["positions"], data["velocities"]], float)
    q[:3, 0] = np.log(q[:3, 0])
    q[7, 1:] *= T
    v[7] *= T
    X = np.array([x, x, x])
    patch = step(x, T, 2*T)
    flat = np.array([constant(a) for a in q[:, 0]])
    # Fixed small increase above the tip R. Keep this offset separate in the derivatives.
    flat[4] = constant(0.)
    rates = np.array([constant(a) for a in v[:, 0]])
    rates[[0, 3, 4, 5, 6, 7]] = 0.
    if x < 2*T:
        y = x*x/(float(RHO)*T)
        power = 2*np.arange(q.shape[1])
        basis = y**(power//2)*np.array([np.ones_like(power), power, power**2])
        for i in range(8):
            free = q[i].copy()
            free[0] -= flat[i, 0]
            flat[i] += product(constant(1)-patch, basis@free)
            speed = v[i].copy()
            speed[0] -= rates[i, 0]
            rates[i] += product(constant(1)-patch, basis@speed)
        flat[4] = product(product(X, X), flat[4])
        rates[4] = product(product(X, X), rates[4])
        rates[5] = product(X, rates[5])
    flat[2] += 1.e-15*patch
    mix = step(x, 2*T, 3*T)
    iso = (v[1, 0]+3*v[2, 0])/4
    for i in (1, 2):
        rates[i] += mix*(iso-v[i, 0])
    # Outside 3T prescribe isotropic expansion and rotate kinetic energy to phi.
    turn = switch(x/T-3)[0]
    if slow and x > 64*T:
        f, df, ddf = taper(x, T)
        flat[2] += np.array([f, df, ddf])/4
        iso *= np.exp(-f/2)
        rates[1] = rates[2] = iso*np.array([1., -df/2, df**2/4-ddf/2])
    outer = step(x, .25, 1.)
    flat[1] += product(outer, np.array([-np.log(x), -1., 0.]))
    flat[2] -= flat[2, 0]*outer
    flat[3] += (np.pi/2-q[3, 0])*outer
    flat[4] += flux*outer
    flat[5] = product(X, flat[5])+q[5, 0]*product(constant(1)-X, outer)
    return flat, rates, iso, turn


def constraints(model, T, x, jets, rates):
    """T² C, xT M from the absolute constraints, using Euler derivatives."""
    (s, w, r, c, _, g, phi, pi), first, second = jets.T
    ds, dw, dr, dc, da, dg, dp, db = first
    st, wt, rt, ct, at, gt, pt, bt = rates[:, 0]
    z = dw+3*dr
    l = wt+3*rt
    f, inv, lapse = np.exp(-2*w)/x**2, np.exp(-6*r), (T*np.exp(s))**2
    a = (T/x)**2
    k = float(K)
    E = (a*(-second[1]-3*second[2]-dw-dw**2-6*dr**2-3*dw*dr+ds*(1+z))
         +st*l+3*rt*(wt+rt)+lapse*((3-1.5*model.F*np.sin(c)**2)*np.exp(-2*r)
         -model.lam-model.alpha*(g*g-model.vev2)**2-2*model.q2*inv)
         -(f*(a*da**2+at**2)+model.F*(ct**2+a*dc**2)+lapse*f*g*g+a*dg**2+gt**2
           +k*(lapse*(2.25*phi**2+inv*(pi-model.hc*phi)**2)+a*dp**2+pt**2
               +inv*(a*db**2+bt**2)/model.m2))/2)
    M = (-(rates[1, 1]+3*rates[2, 1])+ds*l+st*(1+z)-(1+dw)*wt-3*dr*rt
         -model.F*dc*ct-f*da*at-dg*gt-k*(dp*pt+inv*db*bt/model.m2))
    return np.array([E, M])


def extend(data, model, x, flux, *, slow=False):
    """Evaluate the exact branch pointwise in floating arithmetic."""
    T = float(data["T"])
    jets, rates, iso, turn = profiles(data, x, flux, slow=slow)
    rates[[0, 3], :] = 0.
    f = model.F
    if x < 3*T:
        _, m = constraints(model, T, x, jets, rates)
        slope = 1+jets[1, 1]+3*jets[2, 1]
        b = f*jets[3, 1]/slope
        rates[0, 0] = -m/slope
        energy = constraints(model, T, x, jets, rates)[0]
        l = rates[1, 0]+3*rates[2, 0]
        shift = l*b/f
        if energy <= 0:
            raise ArithmeticError("no positive kinetic reserve")
        rates[3, 0] = shift+np.sqrt(shift**2+2*energy/f)
        rates[0, 0] += b*rates[3, 0]
    else:
        rates[0, 0] = iso
        if slow and 64*T < x < .25:
            rates[0, 0] += 4*rates[1, 1]/(1+3*jets[2, 1])
        energy = constraints(model, T, x, jets, rates)[0]
        if energy <= 0:
            raise ArithmeticError("no positive kinetic reserve")
        rates[3, 0] = np.sqrt(2*energy/f)*np.cos(np.pi*turn/2) if turn < 1 else 0.
        rates[6, 0] = np.sqrt(2*energy/float(K))*np.sin(np.pi*turn/2)
    return jets, rates[:, 0], energy, constraints(model, T, x, jets, rates)
