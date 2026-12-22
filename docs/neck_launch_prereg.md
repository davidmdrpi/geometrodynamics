# Protocol: can the returning wave supply the detector's second quadrature?

Registered 22 December 2026, before any detector calculation with these couplings on the handle.

## Question

A state released in the neck of the handle [returns after half a period](neck_detector.md). The
packets tested so far were chosen by hand and came back with the wrong phase. Is there a launch
profile that follows from the physics of the throat, and does the returning wave then give a
detector the quadrature that the [antipodal detector](antipodal_detector.md) needs?

## Derived beforehand, not predictions

**The detector can stay in the neck.** The antipodal map takes the neck to itself, s to −s. For a
coupling of definite parity P, reading the neck again after half a period is reading the antipode,
up to the sign P. The detector must then obey `exp(−iπ w_d) = iP`: w_d = 3/2 for even and 5/2 for odd
couplings, modulo 2. Nothing is carried from x to −x.

**The launch profile.** Let the throat radius breathe, b → b + q(t), at fixed mouth radius. The change
of the conformal scalar action in a background φ₀ is `q ⟨h, φ⟩` with `h = −(∂K/∂b) φ₀`. This fixes h
up to its size. Two backgrounds are used:

- *flux*: φ₀′ = 1/r³, a static scalar flux through the neck. h is odd. It stands in for BAM's trapped
  flux, which is electric; the scalar version is an assumption.
- *uniform*: φ₀ = 1. All necks of the family are scalar flat, so only the curvature shells at the two
  mouths act. h is even.

**Duration.** A contact has a Gaussian time profile of width τ. The detector then responds to the
filtered vector `v_j = h_j ω_j^(−1/2) exp(−(ω_j τ)²/2)`. A counterterm makes w_d the observed frequency.
On round S⁴, where the half-period rule is exact, the response error is roughly 0.9 w_d τ for small τ.

**Known phases.** The archived run of the previous test shows that at a = 0.1 odd modes keep the rule
to 0.05 up to ωb = 0.6, and even modes only to about 0.15 at ωb = 0.4.

## Setup

Three contacts at t = 0, π, 2π with the strengths of `three_contact_matrix`, Θ = π/4, all in the neck.
Sector k = 0, modes up to 4/b, a = 0.06, 0.08, 0.1. E is the response error and B the action balance
of [the detector page](antipodal_detector.md), both worst cases over all unit-norm field states.

## Registered predictions

- **L1.** Flux coupling, τ = 2b: E < 0.15 and B < 0.05 at all three a.
- **L2.** Flux does better than uniform: smaller E at all three a, τ = 2b.
- **L3.** Longer contacts do better: at a = 0.06, flux, E falls strictly along τ = b, 2b, 4b.
- **L4, controls at a = 0.1.** (i) The Gaussian of the previous test, `exp(−(s/b)²)`, as an
  instantaneous coupling with w_d = 3/2, has E > 0.3. (ii) The flux coupling with the wrong detector
  frequency, w_d = 3/2 at τ = 2b, has B > 0.5.

If L1 and L4 pass, the returning wave supplies the second quadrature for a coupling derived from the
breathing throat with flux. If L1 fails, this mechanism does not work at the stated accuracy.

## Numerical gates

- G1: h agrees with a finite-difference derivative of the action with respect to b to 1e-6, for a
  test field, at a = 0.06 and 0.1.
- G2: E and B for L1 and L2 at a = 0.1 change by less than 5% under each of: mesh bisection, cutoff
  4/b to 5/b, and half the time step.
- G3: all maps are symplectic to 1e-8.

A failed gate means unresolved. A failed prediction is reported as failed. Later additions are
labelled exploratory.

## Still supplied, whatever the outcome

The flux, the detector's frequency, the contact times and strengths, the conformal coupling, and the
handle itself. The system is linear, so discrete events, probabilities and ħ are not tested.
