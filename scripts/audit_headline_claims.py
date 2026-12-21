#!/usr/bin/env python
"""Recompute the numbers behind docs/audits/2026-12-21_repository_audit.md.

    python scripts/audit_headline_claims.py

Read-only: it changes no module and writes no file. Runs in a few seconds.
"""
from __future__ import annotations

import inspect
import math

import numpy as np
import sympy as sp
from scipy.optimize import least_squares

import geometrodynamics.qcd.residual_audit as residuals
import geometrodynamics.tangherlini.operator_audit as operators
import geometrodynamics.tangherlini.radial as radial
from geometrodynamics.tangherlini.alpha_q import throat_du_dr
from geometrodynamics.tangherlini.lepton_spectrum import (
    LEPTON_BASELINE_RESISTANCE, calibrate_electron_predict_heavier)

PI = math.pi
M_E, M_MU, M_TAU = 0.51099895, 105.6583755, 1776.86
EPS_CANONICAL = 5e-4                 # hard-coded in radial.py / operator_audit.py
EPS_CLOSED_FORM = 7 * PI / 62500     # README: "resistance / k_5^4"


def lepton(transport=25.1, pinhole=22.5, resistance=LEPTON_BASELINE_RESISTANCE,
           beta=50 * PI, action_base=2 * PI, action_slope=0.5):
    fit = calibrate_electron_predict_heavier(
        phase_per_pass=0.001, transport_strength=transport,
        hard_pinhole_gamma=pinhole, resistance_scale=resistance,
        resistance_model="exponential", depth_cost_mode="tunnel_only",
        winding_mode="max", action_base=action_base, k_uplift_beta=beta,
        action_slope=action_slope)
    return np.array([fit.predicted_mev[3], fit.predicted_mev[5]])


def with_cutoff(function, eps):
    """Copy of `function` with its hard-coded inner cutoff replaced by `eps`."""
    source = inspect.getsource(function)
    assert "rs + 5e-4" in source, "inner cutoff literal moved; update this script"
    scope = dict(inspect.getmodule(function).__dict__)
    exec("from __future__ import annotations\n"
         + source.replace("rs + 5e-4", f"rs + {eps!r}"), scope)
    return scope[function.__name__]


def report_leptons():
    print("\n[1] Lepton ladder with the 'derived' inputs substituted")
    gamma = operators.vmax_sum(radial.V_scalar_tangherlini, 1, 5)
    rows = {
        "locked fit values": {},
        "transport = 8 pi": dict(transport=8 * PI),
        "resistance = 7 pi/100": dict(resistance=7 * PI / 100),
        "both of the above": dict(transport=8 * PI, resistance=7 * PI / 100),
        f"pinhole = sum V_max = {gamma:.4f}": dict(pinhole=gamma),
        "all three": dict(transport=8 * PI, resistance=7 * PI / 100, pinhole=gamma),
    }
    for name, kw in rows.items():
        mu, tau = lepton(**kw)
        print(f"  {name:32s} mu {100*(mu/M_MU-1):+7.2f}%   tau {100*(tau/M_TAU-1):+7.2f}%")
    base = dict(transport=25.1, pinhole=22.5, resistance=LEPTON_BASELINE_RESISTANCE,
                action_base=2 * PI, action_slope=0.5)
    print("  d ln m_mu / d ln x:", {
        k: round(float(np.log(lepton(**{k: v * 1.0001})[0]
                              / lepton(**{k: v * 0.9999})[0]) / 2e-4), 1)
        for k, v in base.items()})

    rng = np.random.default_rng(1)
    hits, n = 0, 40
    for _ in range(n):
        r1 = math.exp(rng.uniform(math.log(20), math.log(600)))
        r2 = r1 * math.exp(rng.uniform(math.log(5), math.log(40)))
        target = np.array([r1, r2])
        for x0 in ([25, 22, .2], [20, 5, .2], [25, 60, .2], [10, 1, .05], [25, 100, .5]):
            sol = least_squares(
                lambda x: np.log(lepton(*np.exp(x)) / M_E / target),
                np.log(x0), max_nfev=200)
            if np.abs(sol.fun).max() < 1e-3:
                hits += 1
                break
    print(f"  random (mu/e, tau/e) targets fitted to 0.1% by the 3 free knobs, "
          f"beta = 50 pi held: {hits}/{n}")


def report_barriers():
    print("\n[2] 'V_max' is the potential at R_OUTER = 1.26, not a barrier peak")
    r = np.linspace(1.0, 3.0, 200001)
    peaks = 0.0
    for ell in range(1, 6):
        v = radial.V_scalar_tangherlini(r, ell)
        peaks += float(v.max())
        print(f"  l={ell}: peak at r={r[np.argmax(v)]:.4f}")
    mu, tau = lepton(pinhole=peaks)
    print(f"  sum of true peaks {peaks:.4f} -> mu {100*(mu/M_MU-1):+.1f}%, "
          f"tau {100*(tau/M_TAU-1):+.1f}%")


def report_charge():
    print("\n[3] Throat 'charge' Q against grid size (omega converges, Q does not)")
    for n in (40, 80, 160, 240):
        omega, funcs, _ = radial.solve_radial_modes(1, N=n)
        print(f"  N={n:3d}  omega={omega[0]:.6f}  Q={abs(throat_du_dr(funcs[0])):10.4f}")


def report_cutoff():
    print("\n[4] Spectrum and quark residuals against the inner cutoff")
    V = radial.V_scalar_tangherlini
    original = operators.chebyshev_grid
    try:
        for eps in (2e-3, 1e-3, EPS_CANONICAL, EPS_CLOSED_FORM, 1e-4, 1e-5):
            omega = with_cutoff(radial.solve_radial_modes, eps)(1)[0][0]
            grid = with_cutoff(original, eps)
            operators.chebyshev_grid = residuals.chebyshev_grid = grid
            transport = residuals.derive_transport(V)[0]
            resistance = residuals.derive_resistance(V)
            err = residuals.ladder_error(
                pinhole=residuals.derive_pinhole(V), transport=transport,
                resistance=resistance)[2]
            print(f"  eps={eps:.3e}  omega(1,0)={omega:.5f}  transport={transport:.4f}"
                  f"  resistance={resistance:.4f}  quark max err={100*err:.1f}%")
    finally:
        operators.chebyshev_grid = residuals.chebyshev_grid = original
    print("  fitted lock: transport=0.54, resistance=0.14")


def report_compton():
    print("\n[5] Compton vertex")
    x, c = sp.symbols("x c", positive=True)
    klein_nishina = x**2 * (x + 1 / x - (1 - c**2)) / 2
    baseline = (1 + c**2) / 2 * (1 + 1 / x)**2 / 4
    vertex = (2 * x / (1 + x))**2 * (x**2 + x * (1 - x)**2 / (1 + c**2))
    print("  K^2 Q - KN/baseline =", sp.simplify(vertex - klein_nishina / baseline))


if __name__ == "__main__":
    report_leptons()
    report_barriers()
    report_charge()
    report_cutoff()
    report_compton()
