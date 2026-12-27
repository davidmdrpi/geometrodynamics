# A transverse reversal while the sphere keeps contracting

[Local protocol and amendments](vortex_focus_protocol.md) ·
[Solver](../geometrodynamics/bulk/neck_focus.py) ·
[Probe](../experiments/closure_ledger/vortex_focus_probe.py) ·
[Data](../experiments/closure_ledger/runs/20261226_vortex_focus_probe/probe.json) ·
[Tests](../tests/test_vortex_focus.py)

**Neither contracting launch bounces in the resolved local interval.**
The sphere passes its original radius b and b/4, then reaches b/4,194,304
under the local checks below. A different part of the geometry reverses.
The radial and small-circle scale at the axis changes from expansion to
contraction. The two launch phases, almost indistinguishable at the
[first turnover](vortex_opening.md), now separate.

A reduced model with a dynamical electric field predicts **where** this
happens. It also gives a strict no-bounce bound within that reduction.
The full field evolution supplies finite-radius numerical evidence only.
The old global constraint test ends at the handoff for this experiment.

![Measured transverse rate and continued contraction with electric model predictions](vortex_focus.svg)

Dots on the zero line mark measured reversals. Open circles use the
incoming state at four halvings, with no fit to the transition. The figure
uses the finer grids and the additional late refinement for phase zero.
The transverse scale is a local metric coefficient. The circle itself
has zero circumference on the regular axis.

## Measured crossings

The clock is tip proper time τ. R is the areal radius of the three-sphere,
so its derivative can exceed unity without superluminal motion.

| Observable | Phase 0 | Phase π/2 |
| --- | ---: | ---: |
| dR/dτ at 3b inward | −9,521 | −9,532 |
| dR/dτ at b | −36,433 | −36,551 |
| dR/dτ at b/4 | −198,108 | −199,254 |
| b⁴ times Kretschmann at b | 7.38 × 10¹⁹ | 7.48 × 10¹⁹ |
| b⁴ times Kretschmann at b/4 | 1.65 × 10²⁵ | 1.69 × 10²⁵ |
| Measured transverse reversal R/b | 2.80585 × 10⁻⁵ | 9.40553 × 10⁻⁶ |
| Reduced prediction R/b | 2.80583 × 10⁻⁵ | 9.40546 × 10⁻⁶ |
| dR/dτ at 2⁻¹⁹ b | −5.77 × 10¹⁴ | −3.72 × 10¹² |

The last two radii common to the initial verification sequences are
2⁻¹⁸ b and 2⁻¹⁹ b. The proper time between them is 3.30 × 10⁻²⁰ b and
2.38 × 10⁻¹⁸ b. Integrating the interval separately matters here. The
absolute coordinate timestamps have already rounded together.

## What changes the direction of transverse motion?

Write S = log N, w = log(W/W₀), r = log(R/R₀) in the conformal metric
of the previous study. At the regular axis S_t = w_t. The measured slope
a = S_t/r_t starts near −0.389 in both phases. Its sign is opposite
to that of transverse motion because r_t is negative.

Before the transition, dropping gradient and potential terms in the axis
Hamiltonian constraint gives

    a² + 6a + 3 ≈ [F (χ_t/r_t)² + κ (φ_t/r_t)²]/2.

Here χ is the sigma field, F its kinetic coefficient, φ the packet scalar
and κ the gravitational coupling. The first kinetic term dominates the
second by about five orders of magnitude at b/16. From the radius equation
r_tt ≈ −(w_t + 3r_t) r_t we get the speed exponent

    q = −d log |dR/dτ| / d log R ≈ 2 + 2a.

Taking the root near the measured branch gives q ≈ 1.2215 and 1.2233.
The incoming exponents alone give little indication of the later split.

### A test of the electric contribution

The first part of the protocol predates the local runs. Phase-zero
pilots motivated the magnetic and then electric tests. Each amendment
records the pilot information already seen. **Only phase π/2 was held
out for the electric prediction.** The registrations are local Git
commits, without an external time stamp.

Define Q² as the squared background three-form charge, h_c as the
scalar–form coupling, Π as the dual electric flux and

    c = h_c/(2Q) = √2
    E = √κ (Π − h_c φ)/(2Q)
    X = [N² H₀² exp(−6r)/(2 r_t²)] at R = b/16.

H₀² = 8Q²/b⁶ on the axis. The incoming E is 7.400 and 3.261, respectively.
Thus even a small scalar velocity need not mean small electric stress.
The combined flux source is the magnetic source multiplied by 1 + E².

Set u = w − w_in. Define d/dλ = exp(u + 3(r − r_in)) ∂t / |r_t,in|.
This absorbs the common first-derivative term in the circle, sphere and
scalar equations. Drop spatial derivatives, the scalar mass and the other
subleading sources and freeze Π. The scalar rate still evolves. Substituting
the two flux terms in the full equations gives

    u″ = −X exp(4u) (1 + E²)/2
    r″ = −u″
    E″ = −c² X exp(4u) E.

Use u = 0, u′ = −a_in, r′ = −1 and E′ from φ_t alone. The full
finite-difference run evolves Π and all other fields throughout.

The magnetic-only criterion requires its ratio to r_t² to exceed 0.1
and later fall below 0.001. In phase zero it peaks at only 0.047, so
there is no qualifying comparison. In phase π/2 it peaks at 0.201.
The magnetic-only prediction misses the outgoing harmonic rate ratio
by 36% and the slope by 132% at the qualifying crossing, 2⁻²¹ b.

The combined ratio peaks at 2.36 and 1.52. At the separately registered
electric comparison radius 2⁻¹⁹ b the held-out fine-grid slope is 0.740580
and the harmonic rate ratio is 0.351410. Across all four held-out runs
the electric prediction agrees within 0.003% for the reversal radius,
slope and rate ratio. This is agreement of two calculations sharing input
data. It does not establish that level of physical precision.

### Why the reduced sphere cannot bounce

The reduced equations conserve two quantities. Differentiate each and
the force terms cancel identically.

    B = −(u′ + r′) = 1 + a_in
    I = u′² + X exp(4u) (1 + E²)/4 + E′²/(4c²)

Since |u′| ≤ √I, the inward rate satisfies **−r′ ≥ B − √I**. The two
incoming states give lower bounds 0.22148 and 0.22331. Even complete
redistribution of the reduced electric and transverse energies cannot
stop contraction in this model.

In fact r − r_in = −Bλ − u, and dτ/dλ is proportional to
exp(−3Bλ − u). With |u| ≤ √I λ this is integrable to λ = ∞.
R tends to zero in finite proper time in the reduced solution. The
sphere contribution to the [axis curvature bound](vortex_opening.md)
then diverges. The argument assumes the reduction remains applicable.

As a check, evaluate B and I on full numerical samples from b/16,
including Π_t in E′. On the final fine traces the largest fractional
drifts are below 2 × 10⁻⁷ and 3 × 10⁻⁷, respectively. No bound on their
future drift follows. A useful next test is to derive and integrate the
omitted source terms in B′ and I′, then bound their remaining effect
against the margin B − √I. The model remains round, reflection even and
classical. These results do not decide nonradial stability, an event
horizon, or the origin of a quantum measurement law.

### What the exponents suggest about nonround changes

The slope a gives local Kasner exponents. The three sphere directions have
p = 1/(3+2a) and the two transverse directions have q = a/(3+2a). They sum to 1.

| | p (×3) | q (×2) | Largest pᵢ + pⱼ − pₖ |
| --- | ---: | ---: | ---: |
| Both phases at b/16 | 0.450 | −0.175 | 1.08 |
| Phase 0 at 2⁻²² b | 0.169 | 0.246 | 0.32 |
| Phase π/2 at 2⁻²² b | 0.222 | 0.167 | 0.28 |

Here i, j, k are distinct. For gravity with a scalar field,
[Fournodavlos, Rodnianski and Speck](https://arxiv.org/abs/2012.05888) prove that
Kasner singularities are stable without symmetry when this quantity is below 1.
The transverse reversal seems to take the neck from just outside that range to well
inside it. This is a guide and not a proof. The theorem does not cover the fluxes,
sigma field, vector mass or potential of this model. The combination above 1 is
absent in a round space, so only a nonround run could show whether it grows.

## Numerical checks and limits

Reconstruct each parent to the first inward step below 6b. Require
the previous cumulative, whole-space checks, including both integrated
constraints, to pass. Transfer the eight fields and velocities by evaluating
the parent polynomials. The continuation uses local, tenth-order centred
differences on a uniform grid in background proper distance ℓ, with even
reflection of the regular field variables at the axis. This changes the
spatial method but keeps the same equations and initial data.

Use RK4 in dσ = √D_tip dt with D = b⁻² + S_t² + w_t² + 3r_t².
Limit the initial coordinate step to 0.36 grid spacings divided by the
largest static lapse. Reintegrate a shortened step to each requested
crossing, integrating dτ = N_tip dt at the same stages. Bracket the
transverse reversal on adjacent steps. The small-circle metric coefficient
and radial lapse agree at the axis up to the monitored regularity error.

| Variant | Parent nodes, phases 0 and π/2 | Initial Δℓ | Max Δσ | Taper begins at ℓ | First refinement at R/b |
| --- | --- | ---: | ---: | ---: | ---: |
| Coarse | 80, 112 | 0.00050 | 0.0090 | 0.040 | 0.65 |
| Fine | 96, 128 | 0.00025 | 0.0045 | 0.040 | 0.65 |
| Buffer | 96, 128 | 0.00025 | 0.0045 | 0.048 | 0.65 |
| Zoom | 96, 128 | 0.00050 | 0.0090 | 0.040 | 0.45 |

The outer taper smoothly freezes the evolution over 0.016 in ℓ.
The inner check region ends at 0.010. Each refinement halves these
lengths, patch width and spacing, interpolating the central half onto the
new grid. Track the remaining causal budget from every taper using the
maximum static lapse as the radial speed. The boundary comparison checks
for numerical contamination as well. Below the background solver cutoff
ℓ = 3 × 10⁻⁶ the static coefficients use their leading regular behaviour.
Even fields retain their cutoff value and odd ones scale linearly with ℓ.
This approximation is shared across resolutions.

The initial refinement thresholds decrease by a factor 0.59 per level.
Phase zero first fails at 2⁻²⁰ b, where changing the zoom schedule shifts
K by about 12%. The JSON retains this failed sequence. A separate
exploratory repeat of all four phase-zero variants refines more often
after 18 levels, using 0.74 instead of 0.59. This reaches 36 subdivisions.
Phase π/2 passes with the initial schedule. On both final sequences the
largest differences over matched events are below 0.01% for rates and
interval times and 0.08% for K. These are sensitivity checks under the
listed variations, not rigorous error bounds.

**The constraint criterion changes at the handoff.** There is no global
energy integral on this patch. Every accepted step checks the local
Hamiltonian and momentum residuals divided by D both at cell centres and
on interleaved nodes, plus the axis mismatch and its rate divided by √D.
The largest is below 1.7 × 10⁻⁷ against a 10⁻⁵ limit. The earlier absolute
b²-scaled residuals already reach 1.7 × 10⁻⁵ by the 3b comparison and
about 0.020 by b/4. Eventually they reach order 10³⁸ as the individual
terms grow. Small relative defects cannot certify a global solution.
Agreement in the 3b speed and curvature anchors the overlap.

A [separate solver](vortex_opening.md#a-separate-solver) that evolves the whole space
from t = 0, with no handoff, gives −198,000 and −198,900 for dR/dτ at b/4, and
1.648 × 10²⁵ and 1.682 × 10²⁵ for b⁴K. These agree with the table to about 0.5%. It
does not reach the transverse reversal.

The JSON stores all crossings, intervals in units of b, cumulative
errors, prediction comparisons and contiguous passing sequences. CSVs
include samples between crossings. To regenerate from the repository
root, use the first command for the simulations. The other commands
test and plot the committed archive.

```bash
OPENBLAS_NUM_THREADS=1 python -m experiments.closure_ledger.vortex_focus_probe --out /tmp/vortex-focus
OPENBLAS_NUM_THREADS=1 python -m pytest -q tests/test_vortex_focus.py
python -m experiments.closure_ledger.plot_vortex_focus
```
