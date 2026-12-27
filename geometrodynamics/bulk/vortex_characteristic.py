"""Conditional electric curvature estimate on a shrinking two-dimensional disk.

All spatial tensor norms use ordered Cartesian indices. The radial coordinate
is conformal x. See docs/vortex_characteristic.md for the continuum proof.
"""

from dataclasses import dataclass
from functools import lru_cache
from math import comb, factorial, pi, sqrt

import numpy as np

from geometrodynamics.waves.vortex_packet import pull

ELL = 1.e-10
TRACE = max(1/(3*sqrt(2*pi)), 3*sqrt(5/24)/(2*sqrt(pi)))


@dataclass(frozen=True)
class Hypotheses:
    """Sufficient conditions beyond the start of the tail in #437."""

    T0: float = 1.e-19
    floor: float = .1
    energy: float = 1.e-5
    coefficients: float = 1.e7
    drive: float = 1.e8
    drive_growth: float = .1
    exponent: float = .05


def estimate(h=Hypotheses()):
    """Uniform bound for the parameter box in #437 with m >= 2.

    Pointwise bounds are prefactors of exp(exponent * xi). The inputs
    describe a continuum solution. No samples are used to set the bounds.
    """
    if (not np.isfinite(list(vars(h).values())).all()
            or not (0 < h.T0 <= ELL and 12*h.floor >= 1)
            or min(h.energy, h.coefficients, h.drive) < 0):
        raise ValueError("invalid energy or noncausal disk")
    C = h.coefficients
    # At the axis Ta >= 0.1 in the bootstrap, b = 0 and V <= 1.
    if 3*h.T0*C > .1:
        raise ValueError("damping may change sign in the disk")
    growth = h.T0*(2+6*C)+11*ELL*C
    decay = 4*h.floor+h.exponent-h.drive_growth
    if growth > h.exponent or decay <= 0:
        raise ValueError("insufficient growth allowance or nonintegrable drive")
    drive_cost = 24*h.T0*h.drive/decay
    energy = h.energy+drive_cost
    curvature = TRACE*energy
    # Integrate the original differential inequality against exp(-floor*xi)
    # for the actual impulse in the Y equation. Drop the final energy.
    weighted_flux = None
    if h.floor > growth and 5*h.floor > h.drive_growth:
        weighted_drive = 24*h.T0*h.drive/(5*h.floor-h.drive_growth)
        weighted_flux = TRACE*(h.energy+weighted_drive)/(h.floor-growth)
    # 2 sqrt(kappa)/m <= 1, alpha/c <= 62.5 in the narrowed box.
    return dict(growth=growth, drive_cost=drive_cost, energy=energy,
                curvature=curvature, flux=curvature, spatial=62.5*curvature,
                weighted_flux=weighted_flux,
                sufficient=bool(curvature <= 1.e-5 and 62.5*curvature <= .001
                                and h.exponent <= .05 and h.floor <= .1))


def trace_bound(T, first, third):
    """Bound T |Pi_xx(0)| from the first and third commuted energy norms."""
    return first/(3*sqrt(2*pi))+3*sqrt(5/24)/(2*sqrt(pi))*T*T*third


def boundary_flux(time, normal, transverse, value, speed):
    """Pointwise moving-boundary term, with speed = -d(radius)/dt."""
    return time*normal-speed*(time**2+normal**2+transverse**2+value**2)/2


@lru_cache(maxsize=None)
def _cardinal(width):
    """Polynomial weights in squared cell units, on the first half-integer nodes."""
    nodes = (np.arange(width)+.5)**2
    rows = []
    for i, x in enumerate(nodes):
        other = np.delete(nodes, i)
        rows.append(np.polynomial.polynomial.polyfromroots(other)/np.prod(x-other))
    return np.asarray(rows)


def even_polynomial(samples, ratio):
    """Coefficients in powers of (x/(3T))². Last dimension enumerates cells."""
    width = samples.shape[-1]
    coeff = (samples-samples[..., :1])@_cardinal(width)
    coeff[..., 0] += samples[..., 0]
    return coeff*ratio[:, None, None]**(2*np.arange(width))


def tensor_bounds(coeff, order):
    """Upper estimates of sup T^j |D^j p| for a radial polynomial on the disk.

    Absolute polynomial coefficients bound every ordered derivative component.
    Floating point reconstruction provides no enclosure of the actual fields.
    """
    degree = range(0, 2*coeff.shape[-1], 2)
    return np.array([abs(coeff)@np.array([
        (sqrt(2)/3)**j*factorial(k)/factorial(k-j) if k >= j else 0. for k in degree])
        for j in range(order+1)])


def products(left, right, order):
    return np.array([sum(comb(j, k)*left[k]*right[j-k] for k in range(j+1))
                     for j in range(order+1)])


def diagnostic(p, T, spacing, samples, width):
    """Conditional size checks for even reconstructions, not subcell measurements.

    At these scales retain only the leading static axis background.
    Static N0 is constant, W0 = N0*x, R0 = b, so only dynamical log
    perturbations contribute to the derivatives of the metric coefficients.
    """
    ratio = 3*T*p["lapse"]/spacing
    if np.any(ratio >= .5):
        raise ValueError("diagnostic expects an unsampled disk")
    poly = even_polynomial(samples[..., :width], ratio)
    s, w, r, phi, flux, wt, rt, ft = np.moveaxis(poly, 1, 0)
    a = tensor_bounds(wt-3*rt, 3)
    b = tensor_bounds(w-3*r, 4)[1:]/T
    ds = tensor_bounds(s, 3)
    V = [p["mass_vector"]**2*p["lapse"]**2*np.exp(2*(s[:, 0]+abs(s[:, 1:]).sum(axis=1)))]
    for j in range(3):
        V.append(2*sum(comb(j, k)*ds[k+1]*V[j-k] for k in range(j+1)))
    V = np.asarray(V)
    C = (a[1:]+b[1:]+V[1:]).max(axis=0)
    drive = pull(p)*products(V, tensor_bounds(phi, 3), 3).max(axis=0)

    # Only the starting slice of the flux itself enters this test.
    q = tensor_bounds(flux[0], 4)
    v = tensor_bounds(ft[0], 3)
    norms = [3*sqrt(pi)*T[0]**(1-j)*np.hypot(np.hypot(q[j], v[j]), q[j+1]/T[0])
             for j in range(4)]
    weights = [1/ELL, 1., T[0], T[0]**2]
    return np.array(norms)*weights, C, drive, 1/ratio
