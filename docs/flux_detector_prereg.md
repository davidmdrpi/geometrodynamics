# Protocol: a neutral field and a flux that cannot radiate

Registered 23 December 2026, before any contact of this kind was simulated on the handle. The module and
the probe are committed together with this page.

## Question

[The last test](holonomy_detector.md) failed because the charged background that couples the gauge
holonomy to the field radiates. Can the holonomy instead read a *neutral* field through an electric
background or through the geometry? A useful background must stay quiet and still give a nonzero linear
coupling. The options were proposed in discussion after davidmdrpi/geometrodynamics#423.

## Derived beforehand, not predictions

**1. A static electric field alone does not couple.** Electrostatic fields are gradients and the holonomy
mode η is harmonic, so ∫η·∇Ā₀ = 0. The same orthogonality removes any cross term between the holonomy and
the longitudinal field in the energy, for any charge density.

**2. With Z(φ)F² the spherical Gauss law can be solved exactly.** The only electric variable is the
flux Φ = ρ³ Z E_s. Gauss's law gives ∂_sΦ = charge and Ampère's law ∂_tΦ = −current. The flux follows the
charges at once and has no waves. One constant Π, the flux round the loop, remains and is conjugate to θ:

    H = ½ ∮ (Π + Φ)² / (ρ³ Z(φ)) ds + H_φ .

To second order, with Z = 1 + gφ + …, the coupling is −gΠ ∮Φφ/ρ³ ds and the square is ½ζg²∮Φ²φ²/ρ³ ds.
ζ = 1 − Z″/(2g²) is 1 for linear Z and 0 for linear 1/Z. The function Z is supplied. The detector couples
through its momentum Π.

**3. The neutral geometric coupling is the same coupling.** gθ̇∫f η·∇φ equals −gθ̇∫φ η·∇f. With f = Ā₀
this is the coupling in 2, up to the sign of g. The squares differ: the geometric one is the projected
½⟨h, φ⟩², the Gauss law gives a local one that for ζ = 1 is never smaller.

**4. A static geometry alone cannot supply θ̇ f η·∇φ.** The term is linear in F_{0i} and has no other time
index, so it is odd under t → −t, which is a symmetry of every static metric. The volume form does not help. On a
spherical neck a reflection removes every term with one, and a non-orientable handle has none. The nearest term
that static geometry allows is F^{μν}∇_μf ∇_νφ with f a curvature scalar. It couples θ̇ to φ̇ instead of φ. Up
to a total derivative it is proportional to Maxwell's equation, so a field redefinition moves it into whatever
supplies the force on θ. The coupling tested here needs something odd under t → −t, and Ē is such a thing.
The geometric contact is therefore a control, not a candidate.

**5. Flat bundles.** For a one-handle space π₁ is free on one generator, so H¹(M; ad P) is the part of the
Lie algebra that the monodromy fixes. For a U(1) with the Alice monodromy it is zero. For the full SU(2) with
the same monodromy it is one-dimensional, and nothing obstructs it. If SU(2) is broken to the Alice
group, that direction belongs to a massive field.

**Known earlier.** Odd modes with k = 0 keep the half-period rule to 0.05 up to ωb = 0.6, and even modes
only to about 0.15 at ωb = 0.4. Leaving out the counterterm gave E = 0.56 for the
[breathing flux coupling](neck_launch.md).

**Computed on the handle.** Only static quantities at a = 0.08 and 0.12: the number and orthogonality of
the modes, the loop constant, the peak stiffness of the square and the peak softening for a contact of full
strength. The probe was run on an invented spectrum to test that it executes. No contact was simulated, and
no phase defect was computed beyond those published earlier.

## Setup

Sector k = 0, a = 0.08, 0.1, 0.12, modes up to 4/b. Three contacts at 0, π, 2π with the strengths of
`three_contact_matrix`.

- *Odd shells.* Charge −2 at the neck centre and +1 on each side, all of Gaussian thickness b/4. The outer
  shells move as X(t) = 2b exp(−t²/2τ²) with τ = 2b, at most 0.61 of the speed of light. h is odd, w_d = 5/2.
- *Even shells.* −1 and +1 move to opposite sides in the same way. h is even, w_d = 3/2.
- *Geometric.* f = b²/ρ², switched with exp(−t²/2τ²). h is odd, w_d = 5/2.

The target v is the unit vector that a single weak contact reads. It includes the turning of the detector
during the contact. Errors are relative: the worst action error divided by sin²Θ, the largest target response.
Weak means Θ = 10⁻³, full strength Θ = π/4.

Every run reports the same diagnostics: this error, the worst mismatch of detector gain and field loss, the ratio
‖B‖/‖A‖ of conjugate to direct response and the overlap of A with v, the frequency mixing Σ|β|² of the whole
map ([definition](phase_width.md)) and the energy budget below.

## Registered predictions

- **P1.** Weak odd shells: relative error below 0.15 at all three a.
- **P2.** Weak geometric contact: relative error below 0.15 at all three a.
- **P3.** Weak even shells do worse than odd shells at each a.
- **P4.** Full strength fails: relative error above 0.6 at each a for odd shells with ζ = 1, for odd shells with
  ζ = 0 and for the geometric contact. This is nearly certain. For ζ = 0 nothing compensates the softening of Π
  by the field, which at the peak of the pulse is 9 to 29 times the detector's own stiffness. For ζ = 1 and the
  geometric contact the energy stays positive, but the square acts on the field in the neck like a barrier
  of height (4.5/b)² to (12.5/b)², far above the waves being read.
- **P5.** Splitting the transfer does not help enough: with N = 1, 2, 4, …, 512 triples of contacts at angle
  Θ/N, odd shells, ζ = 1, a = 0.12, the relative error at the full Θ = π/4 stays above 0.3 for every N. On an
  invented spectrum that obeys the half-period rule exactly, splitting works: at N = 1, 8, 64, 512 the error
  is 1.0, 0.25, 0.023 and 0.003. On the handle the phase errors of the returning wave add up. I expect them to
  win, but this is the least certain prediction. The best N is reported with its action balance.
- **P6.** For a weak total angle, |A_j| and |B_j| follow the coherence formula below for every N, to 2% of ‖A‖.
- **P7.** At N = 512 the contacts no longer matter: the simulated relative error at Θ = π/4 agrees with the
  error from dephasing alone to 0.05.

P6 and P7 are close to derived. They test the calculation and the explanation, not the mechanism.

**The coherence formula** (proposed in discussion before registration). N triples repeat at T = 3π. At first order the
response of mode j is multiplied by

    C_N(δ) = (1/N) Σ_n e^(−inδ) = e^(−i(N−1)δ/2) sin(Nδ/2) / (N sin(δ/2)),   δ_j = (ω_j − w_d) T,

and the unwanted conjugate response by C_N at σ_j = (ω_j + w_d) T. For a perfect spectrum δ = 0 and σ = π modulo 2π.
Within one triple the same phases give a factor cos²(δ_j/6) or cos²(σ_j/6). *Dephasing alone* extends this to finite angle:
each triple is taken as an ideal exchange by Θ/N, and only the free phases are wrong. The N exchange maps and
free phases are multiplied in chronological order; no averaged coupling is exponentiated over N. Inside one
triple the averaged first-order vector is used, which leaves an error of order Θ²/N. Both use the spectrum and one
contact's vector, with nothing fitted. The whole curve over N is reported next to the simulation.

If P1, P4 and P5 pass, the background no longer spoils the reading, but the detector cannot take a finite
share of the action from the field with these contacts. The dephasing curve then says whether the spectrum or the
contacts are to blame. If P5 fails, a finite transfer is possible, and the action balance at that N says how
clean it is.

**How P5 and P7 are read together.** P5 fails, P7 passes: coherent finite transfer, explained by the spectrum. P5 holds, P7
passes: spectral dephasing limits this schedule. P5 holds, P7 fails: the contacts remain an unresolved obstacle.
Both fail: a transfer this explanation does not cover.

## Energy and the scalar background

**Work.** A spherical flux does not radiate, but the charges that carry it do work when they move. For the state
z = e^{iα}v of unit action, averaged over α, the probe records the change of the field's energy, the detector's gain
and their sum, which is the work done by the charges. It leaves out the shells' own electrostatic energy, which
does not depend on the state.

**Scalar background: externally balanced.** Φ² sources the scalar by g Φ²/(2ρ⁶). The source is even across the neck. By
parity it neither drives the odd modes directly nor, for odd shells, gives a net force on Π. Left alone it would excite even
scalar waves of size gΦ². They would change the coupling at third order in the flux, but the stiffness C of the
detector already at second order, the same order as the square. So they matter at full strength. Here an external
scalar source is assumed to cancel Φ² at all times. That is one more supplied ingredient, and the even sector is
not evolved.

## Numerical gates

- G1: the odd frequencies up to 0.5/b agree with `handle_spectrum` to 1e-7 relative.
- G2: the weak errors of odd shells and geometric contact at a = 0.12 change by less than 5% under each of
  mesh bisection, cutoff 4/b to 5/b, and half the time step. So do the two errors that decide P5 and P7: the smallest
  one on the curve over N and the one at N = 512.
- Full-strength runs use half the time step of the weak runs, because the square is stiff.
- G3: symplectic defect below 1e-8 relative to the square of the largest entry of the map.

A failed gate means unresolved. A failed prediction is reported as failed. Later additions are labelled
exploratory.

## Still supplied, whatever the outcome

The function Z, the charges and their motion, the frequency of θ, the rigid handle and a charge that keeps
its sign round the handle. So is the scalar source that balances Φ². The drive of θ by the
shell currents does not depend on the measured state and is left out. Only k = 0
is tested. The system is linear, so discrete events, probabilities and ħ are not tested.
