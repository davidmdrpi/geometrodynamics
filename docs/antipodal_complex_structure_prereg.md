# Protocol: does BAM's finite handle preserve the antipodal complex structure?

Registered 21 December 2026, before any handle spectrum was computed.

## What is already known, and is not a prediction

For the conformally coupled scalar on R x S^n (unit radius) the frequencies are
`omega = l + (n-1)/2` and the antipodal map P acts on degree l as (-1)^l. Let U(pi) be
evolution by one half-period and `A = P U(pi)`. On positive-frequency solutions
`A = (-i)^(n-1)` for every l. For n = 4, the spatial dimension of the BAM bulk, `A = i`.
This follows in one line and was checked with a finite-difference solver before this
protocol was written.

## Question

The handle of `bulk/finite_mouth.py` joins two antipodal caps of S^4 by a scalar-flat
neck. It is symmetric under P but is not conformally flat in the same way, so the
frequencies move. How far is A from a complex structure on it?

## Model

- Exterior: unit S^4 for a <= chi <= pi - a. Neck: r(s) = sqrt(s^2 + b^2), |s| <= S,
  with b = sin^2 a and S = sin a cos a. Unit lapse. No shell at the join.
- Field: scalar with coupling 3/16 to the spatial curvature: potential 9/4 outside and
  0 in the neck. S^3 harmonic k contributes k(k+2)/r^2.
- P reflects chi -> pi - chi and s -> -s and acts on harmonic k as (-1)^k. Reflection-even
  radial modes are Neumann at both the neck and the equator, odd modes Dirichlet at both.
- The unit-lapse neck needs null-energy violation. The handle is a supplied geometry.

For a mode with P-parity p and frequency omega, A has eigenvalue
`z = p exp(-i pi omega)`. Report the defect `|z - i|` and the sign of the norm
`Im z = -p sin(pi omega)`. A complex structure needs z = i. A positive symplectic
norm needs Im z > 0.

## Registered predictions

- **H1, fixed modes.** For k = 0 and radial index up to 6 the defect falls as a^4 when
  a -> 0. The mouths replace balls of volume of order a^4, and the neck conductance is
  of order b^2 = a^4. Pass: fitted exponent between 3.7 and 4.3 for each of these modes
  over a = 0.04, 0.06, 0.09, 0.135.
- **H2, where the norm fails.** For k = 0 the first mode with Im z <= 0 sits at a
  frequency set by the neck radius, omega_c = c / b with one constant c. Pass: c varies
  by less than a factor of 2 over a = 0.1, 0.15, 0.2, 0.3.
- **H3, higher harmonics are protected.** At a = 0.2, omega_c increases with k for
  k = 0, 1, 2, 3.

## Numerical gates

- G1: with the neck replaced by the missing cap of S^4, the same solver returns
  omega = l + 3/2 for k = 0..3 with relative error below 1e-6.
- G2: every reported frequency changes by less than 1e-6 relative when the resolution
  is doubled.
- G3: a second method (shooting) reproduces the first eight k = 0 frequencies at a = 0.2
  to 1e-6.

If a gate fails, the matching prediction is reported as unresolved. All outcomes are
reported, including failed predictions. No threshold is changed after the run.
