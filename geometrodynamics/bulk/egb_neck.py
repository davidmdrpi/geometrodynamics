"""Breathing of a round S^3 neck in 5D Einstein-Gauss-Bonnet gravity.

Companion to ``docs/egb_neck_breathing.md``. The field equations are
``G_ab + alpha H_ab = 8 pi G_5 T_ab``. All statements concern the centre of a
mirror-symmetric neck, where the areal radius ``rho(tau, s)`` has zero slope.
The static neck there has radius ``b`` and flare length ``L`` defined by
``rho'' = b / L^2``. BAM's scalar-flat neck ``rho^2 = b^2 + s^2`` has ``L = b``.
Stresses below are ``8 pi G_5`` times the physical ones.
"""

from __future__ import annotations

from typing import Tuple


def _positive(**values: float) -> None:
    for name, value in values.items():
        if not value > 0:
            raise ValueError(f"{name} must be positive")


def inertia_factor(radius: float, speed: float, coupling: float) -> float:
    """``B^2 + 4 alpha (1 + B_dot^2)``, the coefficient of ``B_ddot``."""
    _positive(radius=radius)
    return radius ** 2 + 4 * coupling * (1 + speed ** 2)


def neck_acceleration(radius: float, speed: float, pressure: float, coupling: float) -> float:
    """Proper acceleration of the neck radius for total radial pressure ``pressure``."""
    factor = inertia_factor(radius, speed, coupling)
    if factor == 0:
        raise ZeroDivisionError("the radial equation does not fix the acceleration here")
    return -(radius * (1 + speed ** 2) + pressure * radius ** 3 / 3) / factor


def static_pressure(b: float) -> float:
    """Radial pressure that holds a static neck. It does not depend on the coupling."""
    _positive(b=b)
    return -3 / b ** 2


def null_energy(b: float, flare: float, coupling: float) -> float:
    """``density + radial pressure`` of the matter in a static neck."""
    _positive(b=b, flare=flare)
    return -3 * (b ** 2 + 4 * coupling) / (b * flare) ** 2


def frequency_squared(b: float, response: float, coupling: float) -> float:
    """Proper-time frequency squared when the total tension varies as ``B^-response``."""
    _positive(b=b)
    return (response - 2) / inertia_factor(b, 0, coupling)


def tensor_time_coefficients(b: float, flare: float, coupling: float) -> Tuple[float, float]:
    """Time coefficients of two shear polarisations, in units where GR gives one.

    First ``h_{s theta}`` moving along the sphere, then the sphere's own shear
    moving along the neck. At the centre of a static neck both spatial
    coefficients equal one, so each wave needs a positive value here.
    """
    _positive(b=b, flare=flare)
    return 1 + 4 * coupling / b ** 2, 1 - 4 * coupling / flare ** 2


def coupling_window(b: float, flare: float) -> Tuple[float, float]:
    """Open interval of couplings for which both time coefficients are positive."""
    _positive(b=b, flare=flare)
    return -b ** 2 / 4, flare ** 2 / 4


def slowest_frequency_squared(b: float, flare: float, response: float) -> float:
    """Infimum of the frequency squared over the window, for ``response > 2``."""
    if not response > 2:
        raise ValueError("a stable neck needs a response above two in this window")
    return frequency_squared(b, response, coupling_window(b, flare)[1])
