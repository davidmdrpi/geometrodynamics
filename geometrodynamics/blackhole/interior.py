"""
Nonsingular black-hole interior from a wormhole-network core.

The standard Schwarzschild metric has f(r) = 1 - 2M/r → singular at r=0.
The wormhole-network core replaces the singularity with a regular de
Sitter-like interior parameterised by the core length scale l, which
is determined by the collective throat structure.

The effective metric function is the Hayward form:

    f(r) = 1 - 2M r² / (r³ + 2M l²)

Properties:
  - f(r) → 1 - 2M/r  for r >> l   (Schwarzschild exterior)
  - f(r) → 1 - r²/l²  for r << l   (de Sitter core, regular)
  - f(0) = 1  (no singularity)
  - Horizon exists at r_H ≈ 2M for l << M

The physical interpretation: the de Sitter core is the effective
geometry of the coherent wormhole-network interior, where throat
repulsion prevents collapse to a point.

For a Kerr-like extension, we use the Ghosh-Kumar rotating regular
metric that reduces to Hayward in the non-rotating limit.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Optional, Tuple

import numpy as np
from scipy.optimize import brentq
from scipy.integrate import solve_ivp


# ── Metric functions ─────────────────────────────────────────────────────────

def f_schwarzschild(r: float | np.ndarray, M: float) -> float | np.ndarray:
    """Standard Schwarzschild metric function f(r) = 1 - 2M/r."""
    r = np.asarray(r, dtype=float)
    with np.errstate(divide="ignore", invalid="ignore"):
        return np.where(r > 0, 1.0 - 2.0 * M / r, -np.inf)


def f_hayward(
    r: float | np.ndarray,
    M: float,
    l: float,
) -> float | np.ndarray:
    """Hayward regular metric function.

    f(r) = 1 - 2M r² / (r³ + 2M l²)

    Parameters
    ----------
    r : float or array
        Radial coordinate.
    M : float
        Mass parameter.
    l : float
        Core length scale from the wormhole-network interior.
        l → 0 recovers Schwarzschild.
    """
    r = np.asarray(r, dtype=float)
    denom = r ** 3 + 2.0 * M * l ** 2
    with np.errstate(divide="ignore", invalid="ignore"):
        return np.where(denom > 0, 1.0 - 2.0 * M * r ** 2 / denom, 1.0)


def df_hayward_dr(
    r: float | np.ndarray,
    M: float,
    l: float,
) -> float | np.ndarray:
    """Radial derivative df/dr of the Hayward metric function.

    Used for surface gravity κ = ½|f'(r_H)| and geodesic equations.
    """
    r = np.asarray(r, dtype=float)
    r3 = r ** 3
    ml2 = 2.0 * M * l ** 2
    denom = r3 + ml2
    with np.errstate(divide="ignore", invalid="ignore"):
        num = -2.0 * M * r * (2.0 * denom - 3.0 * r ** 3) / denom ** 2
        return np.where(denom > 0, num, 0.0)


# ── Horizon finder ───────────────────────────────────────────────────────────

def find_horizons(
    M: float,
    l: float,
    r_min: float = 1e-6,
    r_max: float | None = None,
    n_scan: int = 2000,
) -> list[float]:
    """Find radii where f(r) = 0 (horizons) for the Hayward metric.

    Returns all horizon radii in ascending order.  For l << M there are
    two horizons (outer ≈ 2M, inner ≈ l²/M^{1/3}).  For l above a critical
    value l_crit, there are no horizons (no trapped surface).

    Parameters
    ----------
    r_max : float or None
        Upper bound of the scan window.  Default ``None`` auto-scales
        to ``max(10 * M, 50)`` so that the outer horizon at ≈ 2M is
        always inside the window regardless of mass.
    """
    if r_max is None:
        r_max = max(10.0 * M, 50.0)
    rs = np.linspace(r_min, r_max, n_scan)
    fs = f_hayward(rs, M, l)
    horizons = []
    for i in range(len(fs) - 1):
        if fs[i] * fs[i + 1] < 0:
            try:
                rh = brentq(lambda r: float(f_hayward(r, M, l)), rs[i], rs[i + 1])
                horizons.append(float(rh))
            except ValueError:
                pass
    return sorted(horizons)


def critical_core_scale(M: float) -> float:
    """Critical core scale l_crit above which no horizon forms.

    For the Hayward metric the degenerate-root condition gives
    l_crit ≈ 0.77 · M  (linear in M, found numerically).

    We compute it by binary search for the largest l at which
    ``find_horizons`` still returns at least one root.
    """
    def has_horizon(l_test):
        return len(find_horizons(M, l_test)) > 0

    l_lo = 0.0
    l_hi = 5.0 * M
    for _ in range(80):
        l_mid = 0.5 * (l_lo + l_hi)
        if has_horizon(l_mid):
            l_lo = l_mid
        else:
            l_hi = l_mid
    return 0.5 * (l_lo + l_hi)


# ── Surface gravity and temperature ─────────────────────────────────────────

def surface_gravity(M: float, l: float) -> float:
    """Surface gravity κ = ½ |f'(r_H)| at the outer horizon.

    Returns 0 if no horizon exists (l > l_crit).
    """
    horizons = find_horizons(M, l)
    if not horizons:
        return 0.0
    r_h = horizons[-1]  # outer horizon
    return 0.5 * abs(float(df_hayward_dr(r_h, M, l)))


def hawking_temperature(M: float, l: float) -> float:
    """Hawking temperature T = κ/(2π) in geometric units (ℏ = 1).

    For l → 0: T → 1/(8πM) (standard Schwarzschild).
    For l → l_crit: T → 0 (extremal regular BH, zero temperature).
    """
    return surface_gravity(M, l) / (2.0 * np.pi)


# ── Kretschner scalar (curvature invariant) ──────────────────────────────────

def kretschner_hayward(r: float | np.ndarray, M: float, l: float) -> float | np.ndarray:
    """Kretschmann scalar K = R_{abcd} R^{abcd} for the Hayward metric.

    For ds² = -f dt² + dr²/f + r² dΩ² the contraction is

        K = (f'')² + 4 (f'/r)² + 4 ((1 - f)/r²)².

    All three terms are evaluated from closed-form derivatives of
    f = 1 - 2M r²/D with D = r³ + 2M l², written so that they stay finite at
    r = 0 when l > 0:

        (1 - f)/r² = 2M/D,
        f'/r       = -2M (4M l² - r³)/D²,
        f''        = -2M [(4M l² - 4r³) D - 6r² (4M l² r - r⁴)]/D³.

    Limits: Schwarzschild (l = 0) gives K = 48 M²/r⁶; Hayward (l > 0) is
    continuous at the center with K(0) = 24/l⁴.  Scalar input returns a float.
    """
    scalar = np.ndim(r) == 0
    r = np.asarray(r, dtype=float)
    ml2 = 2.0 * M * l ** 2
    D = r ** 3 + ml2
    with np.errstate(divide="ignore", invalid="ignore"):
        shape = 2.0 * M / D
        slope = -2.0 * M * (2.0 * ml2 - r ** 3) / D ** 2
        curv = -2.0 * M * ((2.0 * ml2 - 4.0 * r ** 3) * D
                           - 6.0 * r ** 2 * (2.0 * ml2 * r - r ** 4)) / D ** 3
        K = curv ** 2 + 4.0 * slope ** 2 + 4.0 * shape ** 2
    K = np.where(D > 0, K, np.inf)
    if scalar:
        return float(K)
    return K


# ── Radial geodesics ─────────────────────────────────────────────────────────

GEODESIC_OUTCOMES = ("turning_point", "floor_reached", "time_limit", "integration_failed")


@dataclass
class RadialGeodesic:
    """Result of integrating a timelike geodesic through the interior.

    ``outcome`` records what the integration observed. It is not a statement
    about geodesic completeness, which needs a separate extension argument:

    * ``"turning_point"`` – dr/dτ changed sign from negative to non-negative;
    * ``"floor_reached"`` – r reached the numerical floor near r = 0.  This
      happens both at the Schwarzschild singularity and when a geodesic
      crosses a regular center with nonzero speed (for example Hayward with
      E > 1);
    * ``"time_limit"`` – τ reached ``tau_max`` with neither event;
    * ``"integration_failed"`` – the solver stopped early.
    """
    tau: np.ndarray        # proper time
    r: np.ndarray          # radial coordinate
    t: np.ndarray          # coordinate time (may diverge at horizon)
    outcome: str           # one of GEODESIC_OUTCOMES
    r_min: float           # minimum radius reached
    first_integral_residual: float  # max |ṙ² - E² + f(1 + L²/r²)| along the path


def integrate_radial_geodesic(
    M: float,
    l: float,
    r_start: float,
    dr_start: float | None = None,
    tau_max: float = 50.0,
    E: float = 1.0,
    L: float = 0.0,
) -> RadialGeodesic:
    """Integrate a timelike geodesic in the Hayward spacetime.

    Uses proper time τ as the affine parameter and the first integral

        (dr/dτ)² = E² - f(r) (1 + L²/r²),

    whose radial equation is

        d²r/dτ² = -½ f'(r) (1 + L²/r²) + f(r) L²/r³.

    The integration stops at a turning point, at the numerical floor near
    r = 0, at ``tau_max`` or on solver failure, and reports which happened in
    ``outcome``.  None of these outcomes by itself proves or disproves
    geodesic completeness.

    Parameters
    ----------
    r_start : float
        Initial radial coordinate.
    dr_start : float, optional
        Initial dr/dτ.  Defaults to the infalling root of the first integral.
        A supplied value must satisfy the first integral.
    E : float
        Conserved energy per unit mass.
    L : float
        Conserved angular momentum per unit mass (0 for radial motion).

    Raises
    ------
    ValueError
        If no timelike geodesic with this E and L exists at ``r_start``, or
        ``dr_start`` is inconsistent with the first integral.
    """
    R_FLOOR = 1e-10

    def potential(r):
        return float(f_hayward(r, M, l)) * (1.0 + L ** 2 / r ** 2)

    rdot_sq = E ** 2 - potential(r_start)
    if rdot_sq < 0:
        raise ValueError(
            f"No timelike geodesic with E={E}, L={L} at r={r_start}: "
            f"E² - f(1 + L²/r²) = {rdot_sq:.3e} < 0"
        )
    if dr_start is None:
        dr_start = -np.sqrt(rdot_sq)
    elif abs(dr_start ** 2 - rdot_sq) > 1e-9 * max(1.0, E ** 2):
        raise ValueError(
            f"dr_start={dr_start} violates the first integral: "
            f"(dr/dτ)² should be {rdot_sq:.12g}"
        )

    def rhs(tau, y):
        r, rdot = y
        r_eff = max(r, R_FLOOR)
        fp = float(df_hayward_dr(r_eff, M, l))
        rddot = -0.5 * fp * (1.0 + L ** 2 / r_eff ** 2)
        if L != 0.0:
            rddot += L ** 2 * float(f_hayward(r_eff, M, l)) / r_eff ** 3
        return [rdot, rddot]

    def floor(tau, y):
        return y[0] - R_FLOOR
    floor.terminal = True
    floor.direction = -1

    def turning(tau, y):
        return y[1]
    turning.terminal = True
    turning.direction = 1

    sol = solve_ivp(
        rhs, [0, tau_max], [r_start, dr_start],
        method="RK45",
        max_step=0.005,
        events=[floor, turning],
        rtol=1e-10, atol=1e-13,
    )

    if sol.status == 1 and sol.t_events[0].size:
        outcome = "floor_reached"
    elif sol.status == 1 and sol.t_events[1].size:
        outcome = "turning_point"
    elif sol.status == 0:
        outcome = "time_limit"
    else:
        outcome = "integration_failed"

    r_arr = sol.y[0]
    rdot_arr = sol.y[1]
    r_min = float(np.min(r_arr))
    r_safe = np.maximum(r_arr, R_FLOOR)
    residual = float(np.max(np.abs(
        rdot_arr ** 2 - E ** 2
        + f_hayward(r_safe, M, l) * (1.0 + L ** 2 / r_safe ** 2)
    )))

    # Reconstruct coordinate time by post-integration quadrature
    t_arr = np.zeros_like(sol.t)
    for i in range(1, len(sol.t)):
        dtau = sol.t[i] - sol.t[i - 1]
        r_mid = max(0.5 * (r_arr[i] + r_arr[i - 1]), R_FLOOR)
        f_mid = float(f_hayward(r_mid, M, l))
        if abs(f_mid) > 1e-10:
            t_arr[i] = t_arr[i - 1] + E / f_mid * dtau
        else:
            t_arr[i] = t_arr[i - 1]

    return RadialGeodesic(
        tau=sol.t,
        r=r_arr,
        t=t_arr,
        outcome=outcome,
        r_min=r_min,
        first_integral_residual=residual,
    )


# ── Penrose diagram coordinates ──────────────────────────────────────────────

def tortoise_hayward(
    r: float | np.ndarray,
    M: float,
    l: float,
    dr: float = 0.001,
) -> float | np.ndarray:
    """Tortoise coordinate r* = ∫ dr/f(r) for the Hayward metric.

    Computed by numerical quadrature from r to a reference point.
    """
    r = np.atleast_1d(np.asarray(r, dtype=float))
    result = np.zeros_like(r)
    r_ref = 10.0 * M  # reference point where r* ≈ r

    for i, ri in enumerate(r):
        if ri <= 0:
            result[i] = -np.inf
            continue
        n_pts = max(int(abs(ri - r_ref) / dr), 100)
        rs = np.linspace(ri, r_ref, n_pts)
        fs = f_hayward(rs, M, l)
        # Avoid division by zero at horizons
        fs = np.where(np.abs(fs) < 1e-12, np.sign(fs) * 1e-12, fs)
        integrand = 1.0 / fs
        result[i] = -float(np.trapezoid(integrand, rs))

    if len(result) == 1:
        return float(result[0])
    return result
