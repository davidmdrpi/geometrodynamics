# Does the breathing neck supply the restoring term and a slow mode?

Registered 22 December 2026 after [the phase-width review](https://github.com/davidmdrpi/geometrodynamics/pull/419#pullrequestreview-6467359163).
The pilot and review already tested pulse corrections at several angles and durations
including 0.10 at 1b, 2b and 4b. The #419 follow-up checked the time step at 4b.
Those data are prior information. No results at the settings below were used to set thresholds.

## Derived before the runs

Keep the scalar action and flux of #418. Freeze the exterior, the mouth radius R,
and the material coordinate x = s/S. Promote b to b+q(t), S² = R² − (b+q)².
Use unit lapse and zero shift in this chart. Assume fixed linear sources balance
the background and first variation. They contribute no Hessian. This restricted
metric family is an assumption. No gravitational or support Hessian is given.

Compute the direct stiffness C by twice differentiating the scalar potential
at fixed background including both shells. Relaxing the odd scalar lowers it
by P = hᵀK⁻¹h. Keep the time part of the spacetime curvature. With longitudinal
and angular log derivatives u and v per unit q and ξ = 3/16, completing the
scalar velocity square gives a **negative** residual inertia −L with
L = (3ξ/4) ∫ (u−v)² φ₀² dV. This sign is an algebraic prediction of the
restricted model. It rules out a positive kinetic form from this term alone.
It says nothing about a fully constrained Einstein system.

Add a diagnostic inertia 2L with zero extra stiffness, chosen only to clear
the positivity threshold. Diagonalize the full quadratic pencil in the odd
sector. For a mass-normalized eigenvector use the squared length of its
projection onto the mass-orthogonal complement of the pure field subspace
as the radius fraction. Also solve by Schur elimination for the added
inertia needed at frequency 1/2, the lower odd-compatible resonance of #418.

## Prospective predictions

Use both a = 0.085 and 0.115 with unit neck flux, k = 0. Assemble the full
finite element matrices of #418, order 12, mesh scale 4/b with no spectral
cut on the static or eigenmode calculation. Each condition must hold at both angles.

- R1. C/P lies between 1.5 and 3.0. The static term leaves a positive residual
  well above the cancellation implied by unit multiplier.
- R2. With added inertia 2L the lowest frequency lies within 1% of 5/2,
  but its radius fraction is below 1%. The sum over the first five modes
  is below 5%. A nearby field pole alone cannot identify a breathing mode.
- R3. To put a pole at 1/2 with zero added stiffness requires more than
  100 L of additional inertia.
- R4. Separately test the review's second-order Gaussian multiplier in the
  original switched detector at a = 0.115, cutoff 4/b, 80 steps per width.
  At each of (flux, 1.5b), (flux, 3b), (uniform, 3b), predict smaller X than
  both unit and frozen 1.106394 multipliers. Report the detector error E
  independently. Use the #418 frequencies, strengths and spacing. No fitting.

## Gates

- G1. At both angles C agrees with a centered second difference (step 0.0001b)
  to relative 1e-5. P agrees to relative 1e-5 with an independent static
  one-dimensional solution using the exterior boundary response.
- G2. Before adding inertia the discrete kinetic Schur complement agrees with
  −L within 1% of L. Mesh bisection changes C/P, required inertia divided by L
  and lowest frequency by less than 1% relative and each reported fraction by
  less than 0.0001 absolute. Check the target pole by an independent eigenvalue
  solve to relative 1e-5. Resolved mass and stiffness matrices must be positive
  definite for the two positive-inertia pencils.
- G3. Every R4 symplectic defect is below 1e-8. At 160 steps each X and E
  changes by less than 5% relative to 80 steps and each X ordering under test
  is unchanged.

Any failed gate means unresolved. Report each failed prediction. Neither
a fitted pulse multiplier nor the diagnostic added mass counts as a derived
material law. The switched detector is a separate experiment, with no
identification of its multiplier with C/P. This test cannot establish the
physical support stress, free throat frequency or quantum event probabilities.
