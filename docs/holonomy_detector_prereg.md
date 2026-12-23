# Protocol: can the gauge holonomy of a rigid handle be the throat detector?

Registered 23 December 2026, before any detector calculation with these couplings on the handle.
The module and the probe are committed together with this page.

## Question

The breathing radius is a poor detector: its inertia has the wrong sign or is fixed by the supporting
matter, and its frequency needs tuning ([restoring action](neck_restoring.md),
[Gauss–Bonnet](egb_neck_breathing.md)). Freeze the metric instead. A gauge field on the handle has a
static mode that threads the loop. Can that mode read both quadratures of a charged field through
the returning wave, and can it use the nonspherical modes that graze the mouths and
[keep the half-period rule at high frequency](antipodal_geometry_selection.md)?

## Derived or computed beforehand, not predictions

**The mode.** A = θ(t) c ds/ρ³, with 1/c = ∮ds/ρ³, is closed and co-closed, and θ is its loop integral.
Its inertia is 2π²c > 0. The neck holds 99.5% of its norm at a = 0.1 and 95.1% at a = 0.3. It needs
a bundle whose charge does not flip around the handle. With the charge-conjugating (Alice) lift the
twisted H¹ of a one-handle space vanishes and there is no such mode.

**The coupling.** The charged field is a real background φ₀ plus an imaginary fluctuation χ. To second
order the covariant derivative gives θ⟨h, χ⟩ + θ²D/2 with

    ⟨h, χ⟩ = −c ∮ (φ₀ χ′ − χ φ₀′) ds,      D = c² ∮ φ₀²/ρ³ ds.

A neutral field does not couple, and a uniform background gives h = 0. The mode is spherical, so χ
has the same S³ harmonic k as φ₀. An even φ₀ couples only to modes odd across the neck.

**The counterterm.** D is the counterterm that was supplied by hand in [the launch test](neck_launch.md).
Here gauge invariance fixes it. The net static stiffness D − ⟨h, K⁻¹h⟩ is the response of the
static background to a twist. It was computed at a = 0.1 and 0.3 for several k by finite elements, by a
transfer matrix and, at a = 0.3 for k = 0 and 1, on a lattice. They agree. For sources at the mouths D is
19 times the softening at k = 0 and a = 0.3, and equals it to 3e-11 at k = 10.

**What has touched the handle so far.** Only static quantities at a = 0.1 and 0.3: the stiffness above, and a
check at k = 2 and 10 that the even modes of φ₀ add up to the static background. The probe was run on an
invented spectrum to test that it executes. No contact has been simulated on the handle.

**Frequency rule.** θ must obey exp(−iπ w_d) = iP. For odd modes of harmonic k this gives w_d = 5/2 for
even k and 3/2 for odd k, modulo 2. The handle does not supply this frequency.

## Setup

Sources at both mouths, s = ±S, hold φ₀ in harmonic k. Contacts at t = 0, π, 2π, with the
strengths of `three_contact_matrix` and Θ = π/4. The source has a Gaussian time profile of width

    τ = x sin a / (k + 1),

so that modes that can enter the neck, ω sin a > k + 1, have ωτ > x and are suppressed by the pulse. The
counterterm is the gauge-invariant value. E and B are the worst response error and action
mismatch of [the detector page](antipodal_detector.md). a = 0.2 and 0.3, k = 20, modes up to 5/τ.

Two treatments of φ₀:

- *held*: φ₀ follows the source instantly. This is an idealisation.
- *radiating*: φ₀ obeys its own wave equation, driven by the pulsed source. What it radiates keeps acting.

## Registered predictions

- **H1.** Held background, k = 20, x = 2: E < 0.2 and B < 0.2 at both a. Expected from a duration error
  of about 0.9 w_d τ ≈ 0.05 and phase defects of grazing modes up to about 0.13.
- **H2.** Held background with k = 0 at the same τ: E > 0.3 at both a. The pulse passes frequencies
  above 1/b, where spherical waves cross the neck.
- **H3.** Held background, k = 20, x = 0.5: E > 0.3 at both a. The contact now passes modes that enter.
- **H4.** Radiating background, k = 20, x = 2: E > 0.3 at both a. The even modes of φ₀ occupy the same
  frequency band as the odd modes of χ. A pulse slow enough for φ₀ to follow it is
  too slow to excite χ.

If H1 to H3 pass and H4 passes too, the holonomy can read grazing modes only if something outside
this model holds the background. If H4 fails, the mechanism works with a dynamical background.

## Numerical gates

- G1: net static stiffness against the transfer matrix, for a source at the neck centre, k = 0 and 1,
  both a: 1e-4.
- G2: E for H1 and H4 at a = 0.3 changes by less than 5% under each of mesh bisection, cutoff 5/τ to
  6/τ, and half the time step.
- G3: all maps symplectic to 1e-8.

A failed gate means unresolved. A failed prediction is reported as failed. Later additions are labelled
exploratory.

## Still supplied, whatever the outcome

The frequency of θ, the charged field, the sources and their timing, the untwisted bundle, the rigid
handle and the matter that holds it open. Grazing modes hardly enter the neck, so a success would be a
detector whose variable sits in the throat but which reads the field near the mouths. The system is
linear, so discrete events, probabilities and ħ are not tested.
