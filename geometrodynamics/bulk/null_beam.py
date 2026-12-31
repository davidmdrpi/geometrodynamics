"""Parallel radial pencils through a smooth polar chart in the round six-dimensional model."""
import numpy as np
from scipy.integrate import cumulative_simpson, simpson, solve_ivp
from scipy.interpolate import CubicSpline, make_interp_spline


def affine(t, lapse, centre, b):
    """Signed λ/b. The local photon frequency at the crossing is one."""
    if not (t[0] < centre < t[-1] and b > 0 and np.all(lapse > 0)):
        raise ValueError("invalid null chart")
    elapsed = cumulative_simpson(lapse**2, x=t, initial=0.)
    return (elapsed-CubicSpline(t, elapsed)(centre))/(b*CubicSpline(t, lapse)(centre))


def propagate(s, a, h, radius, circle):
    """Dimensionless affine grid and tidal data. A signed W solves the circle equation.

    Each row of initial data contains a Jacobi field and its derivative. The last
    two fields check the R and W coordinate solutions, separate from the beam.
    """
    arrays = np.asarray([s, a, h, radius, circle])
    if not np.isfinite(arrays).all() or np.min(radius) <= 0 or np.min(np.diff(s)) <= 0:
        raise ValueError("singular null data")
    if s[0] > -.5 or s[-1] < .5:
        raise ValueError("beam not covered")
    tidal = CubicSpline(s, np.stack([a, -h-3*a], axis=1), extrapolate=False)
    orbit = make_interp_spline(s, np.stack([radius, circle], axis=1), k=5)
    initial = np.r_[1., 1., orbit(-.5), 0., 0., orbit(-.5, 1)]

    def rhs(lam, z):
        r, w = tidal(lam)
        return [*z[4:], r*z[0], w*z[1], r*z[2], w*z[3]]

    def zero(lam, z):
        return min(z[0], z[1])

    zero.terminal = True
    grid = np.linspace(-.5, .5, 1001)
    sol = solve_ivp(rhs, (-.5, .5), initial, t_eval=grid, method="DOP853",
                    events=zero, rtol=2e-11, atol=2e-13, max_step=.005)
    if sol.status == 1:
        return {"caustic": float(sol.t_events[0][0])}
    if not sol.success or sol.t.size != grid.size or np.min(sol.y[:2]) <= 0:
        raise ValueError("invalid Jacobi solution")
    r, w, _, _, dr, dw, _, _ = sol.y
    alpha, beta = dr/r, dw/w
    expansion = 3*alpha+beta
    shear = .75*(alpha-beta)**2
    ar, aw = tidal(grid).T
    ricci = -3*ar-aw

    def measure(area, theta, source, sigma, dim):
        terms = [float(simpson(x, x=grid)) for x in (source, sigma, theta**2/dim)]
        return dict(log_area=float(np.log(area[-1])), expansion=float(theta[-1]),
                    ricci=terms[0], shear=terms[1], dilution=terms[2],
                    residual=float(abs(theta[-1]+sum(terms))))

    section = measure(r*r, 2*alpha, -2*ar, 0*alpha, 2)
    bulk = measure(r**3*w, expansion, ricci, shear, 4)
    history = np.array([grid, r, w, 2*alpha, expansion, shear, -2*ar, ricci])
    return dict(caustic=None, section=section, bulk=bulk, minimum=float(np.min([r, w])),
                orbit_error=float(np.max(abs(sol.y[2:4].T-orbit(grid)))),
                centre_C=float(-2*tidal(0.)[0]), centre_H=float(-sum(tidal(0.)*[3, 1])),
                history=history[:, ::10].T.tolist())
