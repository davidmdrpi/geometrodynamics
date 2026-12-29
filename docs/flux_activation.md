# Equal energy can send a neck in opposite directions

**The static search did not find a second stable state.** It did produce
a dynamical test. Two smooth closed initial data sets can have identical
geometry, both supporting fluxes, pointwise energy, momentum, stresses,
and even the same initial metric acceleration. Their necks start moving
in opposite directions. The sign of the electric displacement relative
to the scalar rate decides the sign of the third proper-time derivative
of the log radius. The construction uses only the radial equations of
[#435](vortex_packet.md). No externally switched contact is needed.

**The opening is transient in the explicit example.** This is a
phase-sensitive gravitational response. Retention, a particle spectrum
and topology change remain open.

[Protocol and follow-up](flux_activation_protocol.md) ·
[Exact data](../geometrodynamics/bulk/flux_activation.py) ·
[Replay](../experiments/flux_activation/probe.py) ·
[Static and packet results](../experiments/flux_activation/results.json) ·
[Explicit example](../experiments/flux_activation/witness.json) ·
[Tests](../tests/test_flux_activation.py)

## Why the same stress can give different motion

Keep the two supporting fluxes separate from the massive packet field
Π. Take an initially stationary spatial geometry, unit lapse at the
point of interest, zero support velocities, φ = 0, spatially constant Π
and Π_t = 0. The only nonzero matter velocity is the scalar rate.
Write τ for proper time at the axis, V = log R, b for its starting
radius, h = 2√2 q and κ = 3/16. Let C be the residual of the
Hamiltonian **before** adding the packet, in proper units, and A the
corresponding sphere acceleration. The constraint and the sphere
equation give

    C = κ (φ_τ² + Π²/R⁶)/2,
    V_ττ(0) = A + κ Π²/(2b⁶).

The momentum density vanishes. At fixed C, a kinetic scalar and an
electric field have different radial stresses. Now fix even that
split, and reverse Π alone. The constraints and all initial stress
components in the reduced equations agree. The interaction contains
(Π−hφ)². Its time derivative can have either sign. In particular

    V_τττ(0) = −κ h Π φ_τ / b⁶.

All initial metric and support velocities vanish, including the
spatial derivatives of those velocities. Terms quadratic in rates
that start at zero have zero derivative. This leaves only the electric
square in the sphere equation. The time conversion uses S_t = 0 at
launch. Thus if A < 0 and the scalar kinetic budget is positive, one
can try κΠ²/(2b⁶) = −A. Then the cubic term decides the first motion.

The two choices are related by time reversal combined with simultaneous
field sign reversal. They are distinct classical initial data. Equal
stress on one slice does not specify its time derivative. Nothing here
violates uniqueness or supplies probabilistic branching.

## An explicit closed pair independent of the static solver

This additional example was constructed after the branch search. It
removes dependence of the sign effect on a small difference between
numerical equilibria. Use angular coordinate θ and proper distance ℓ,
with 0 ≤ ℓ ≤ πa. Take

    a = 1/16,  b = 1/5,  e = 1/200,  z = sin²(ℓ/a),  G = 1+e z,
    N = 1,  W = a sin(ℓ/a),  R = b G,  χ = π/2,  g = v sin(ℓ/a),
    B = Φ/a²,  q² = 0.00007,  M = 30.

The vortex carries phase θ. The supporting Maxwell curvature is
B W dℓ∧dθ. This B is uniform on the initial slice only. There are two
regular axes and a shallow radius minimum at each. This is a different
exterior from the packet equilibrium. The unit lapse is initial gauge.
Keep the same action parameters and periods within the following box,
which includes both numerical estimates of the #435 reference.

| Parameter | Allowed interval |
| --- | --- |
| Half period Φ = ∫₀ᴱ B W dℓ | [0.0658, 0.066] |
| Sigma coupling F | [2.97, 2.98] |
| Λ | [0, 0.024] |
| v² | (0, 0.000046] |

With U₀ = M²v²/8, the [#432 equations](two_flux_evolution.md)
including the vortex give

    L = 2e(2−3z)/(a² G) + 4e² z(1−z)/(a² G²),
    C = 1/a² − 3L + (3−3F/2)/R² − Λ − 2q²/R⁶
        − B²/2 − v²(2−z)/(2a²) − U₀(1−z)²,
    D = −A = B²/4 − 4e/a² − (F−2)/b² − (Λ+U₀)/2 − 2q²/b⁶.

Here L is R″/R + (W′/W)R′/R + (R′/R)², primes in ℓ.
Use G ≥ 1 and z(1−z) ≤ 1/4. The rational bounds in
`margins()` give C ≥ 58.904941 and 39 < D < 40 everywhere
in the parameter box. The data

    Π = ±b³ √(2D/κ),     φ_τ = √(2(C−D/G⁶)/κ)

therefore have a strictly positive radicand. They solve both constraints
pointwise. The scalar rate is smooth and even across the poles and
equator. The circle and vortex have the required regular odd behavior.
The magnetic forms extend in patches, and the electric data are even
as required in #435. The calculation is within the same classical
flux model, without an additional integral lattice assumption.

The initial tip acceleration vanishes exactly. The opposite cubic
coefficients follow from

    V_τττ(0) = ∓(2h/b³) √(D(C(0)−D)).

For the [illustrative parameters](../experiments/flux_activation/witness.py)
this derivative has magnitude 167.057. The strong response reflects
the high energy and small closed exterior chosen here. It is not the
size of the response on the original packet background.

| Sign of Π | Δ log R at t = 0.002 | At 0.01 | At 0.02 | ∂t log R at 0.02 |
| --- | ---: | ---: | ---: | ---: |
| − | +2.0032e−7 | +1.3903e−5 | +2.1059e−6 | −0.01044 |
| + | −2.4521e−7 | −4.1895e−5 | −4.4684e−4 | −0.07811 |

![For negative Π the log radius first grows then turns down. Positive Π gives immediate contraction.](flux_activation.svg)

Times after launch are conformal. The [undamped evolution](../experiments/flux_activation/launch.py)
uses 24 and 48 cosine modes with twice as many collocation points,
DOP853 and a separate, denser constraint grid. It includes the initial
Maxwell acceleration from the gradient of R³B. The signed third
derivative and the constraint construction are analytic. The finite-time
values are numerical. Both grids agree in the log tip to better than
10⁻¹² at these samples. The largest sampled constraint residual is
below 6·10⁻¹⁰. The initially expanding tip has already turned by 0.02.

## Which topological invariant survives the identification?

For the round closed cover X = S³ × S², let H₃ denote the supporting
three-form and F₂ the supporting Maxwell curvature. The normalized
periods on the factors are m and n. In this paragraph choose fixed
units for each form. The pairing on X is mn. In the [two-flux
equations](two_flux_evolution.md) both periods are fixed by construction.
The half period used in the solver is Φ, so the full Maxwell integral
is 4πΦ. Its constant P in B = P/(NR³) can vary even at fixed Φ.

Both [antipodal choices](../geometrodynamics/bulk/closed_shapes.py)
act by the antipode on S³ and an orientation reversal on S². Thus
H₃ is even and F₂ is odd on the cover. On the quotient Y the Maxwell
form takes values in the orientation line, and H₃∧F₂ is a twisted top
form. Its integral is **mn/2**, with the cover orientation fixed.
In a smooth spacetime slab with compatible orientation system and no
other boundary, dH₃ = dF₂ = 0 implies equality of the two boundary
integrals by Stokes. The result does not assume a metric. It requires
that the forms and their coefficient system actually extend.

There is a further distinction **if** the individual classes downstairs
are integral in the stated units. The free period lattice seen upstairs
depends on which action on the circle is chosen.

| Action while exchanging the axes | m on S³ | n on S² |
| --- | --- | --- |
| θ unchanged, reflection of S² | even | arbitrary integer |
| θ → θ+π, antipode on S² | arbitrary integer | even |

To verify the first row, fix an equatorial point of the reflection.
The copy of S³ at this point descends two-to-one onto RP³, forcing
even m. Projection to RP³ realizes m = 2. The section RP³ meets a
sphere fiber once, so its Poincaré dual with orientation coefficients
realizes n = 1. In the second row project to RP² instead. An equatorial
embedding S² into S³ commutes with antipodes, hence its graph gives
a section RP². The pullback of the orientation line to this section
is its orientation line. The S² projection of the graph upstairs has
degree one, so n is even. The twisted top class on RP² gives n = 2.
The normal bundle of the section is orientable, and its ordinary dual
gives m = 1 on the S³ fiber. This deals only with periods visible to
differential forms.

The classical action used here supplies no such pair of integral units.
The product also cannot count excited necks. The S³ fibers at the two
axes are homologous in the cover. A flux change through a cap requires
a failure of the smooth closed-form extension, or another boundary or
source. Merely writing a zero determinant of the metric does not
account for a lost flux.

## The fixed-flux static test

The original [equilibrium solver](../experiments/closure_ledger/second_flux_vortex_probe.py)
sets the equatorial radius to one and fits several couplings. The
[new continuation](../experiments/flux_activation/branch.py) starts
with case D of [the shape test](vortex_shapes.md), fixes dimensional
q, Λ, M and v, and solves for P, F and proper length at each b.
The equatorial radius can move. A second state of the same action
requires **both** Φ and F to return. All static integrals below run
from the first axis to the equator E, with lapse normalized to one at
the axis. Frequencies use the original equatorial clock.

### A lower bound on dormant size

The difference between the static time and circle Einstein equations
integrates to the support identity

    b³ = ∫ NW R³ [ B² + g²/W² ] dℓ ≥ P Φ.

Indeed, differentiate R³(N W′−W N′). Its derivative is the negative
of the integrand and the boundary values are b³ and zero. At a
minimum the regular axis expansion requires

    0 ≤ 2R″(0)/b = (2−F sin²χ₀)/b² − (Λ+U₀)/2 − 2q²/b⁶ + P²/(4b⁶).

For the nonnegative couplings in this model it follows that

    2q² ≤ 2b⁴ + b⁶/(4Φ²).

The right side increases strictly. With q² = 0.00007 and the measured
Φ ≈ 0.065872553, this requires **b ≥ 0.08706**, compared with b₀ = 0.1.
In this sector an arbitrarily small static version of this same neck
is impossible. The inequality is a necessary condition for a static
minimum. It does not constrain a moving tip in this way or rule out
other flux sectors.

### Why the two return tests nearly coincide

Vary a smooth family of equilibria with fixed q, Λ, M and v. Define

    I = ∫ NW R³ [ χ′² + 3 sin²χ/R² ] dℓ.
    (I/2) dF + P dΦ = 0.

For the second identity vary the compact static action. Use coordinates
on a fixed sphere so a changing proper length varies the metric.
The static on-shell action per unit time vanishes by the integrated
lapse constraint, with the spatial divergence integrating to zero.
All dynamical variations cancel by the equations. The explicit sigma
coefficient variation is −I dF/2. In varying the magnetic curvature
the coefficient of δ(BW) is −N R³ B = −P. The exact part integrates
to zero on the closed surface, and varying its period supplies −P dΦ.
The terms have the same angular and reflection factors. The argument
allows continuous classical magnetic variations before imposing any
hypothetical lattice. It predicts a common turning point and opposite
slopes on regular segments. Two distinct points at the same Φ can
still differ in F by the integral of −2P/I around the excursion.

On a step of 10⁻⁵ in b, central differences at 0.098, 0.1 and 0.102
agree with this ratio to relative error below 8·10⁻⁶ on both runs.
At b₀ the slope is about −0.0285032.

### What the scan found

| Point | b | Φ | F minus original | Largest measured radial growth below frequency 12 |
| --- | ---: | ---: | ---: | ---: |
| Reference | 0.10000000 | 0.065872553 | 0 | < 0.000020 |
| Minimum of Φ | 0.09941253 | 0.065857585 | +4.151e−7 | unresolved near zero |
| Equal period | 0.09885705 | 0.065872553 | +4.395e−8 | 0.02084 |
| Twice the radius | 0.20000000 | 0.117220816 | −0.008855 | outside the flux sector |

The registered grid ran from 0.092 through 0.200. The solve at 0.090
exhausted the mesh budget. An extra scan reached 0.0912 and failed at
0.0911. Its period was already above 0.10 at 0.0912. The gap between
that point and the analytic floor remains open. The sampled minimum
was refined inside [0.098, 0.100], exposing the additional crossing.
This is numerical continuation along one branch, with no completeness
claim between nodes or on disconnected branches.

At cutoffs 3·10⁻⁵ and 1.5·10⁻⁵ in units of b and tolerances 3·10⁻⁸
and 3·10⁻⁹, respectively, the return gaps in F were 4.39359·10⁻⁸
and 4.39538·10⁻⁸. The gap exceeds the change under refinement by
over three orders of magnitude, although it fits inside the loose
relative screening tolerance. The rerun of the original point shifts
F by less than 2·10⁻¹¹. At the return, the unused Einstein equation
times b² and the fractional support error are below 4·10⁻¹⁰.
For Φ and I the integration includes the leading small omitted disk.
The older support diagnostic omits that disk.

**No static candidate passed.** The equal-period neighbor is only
1.14% away, below the registered 10% separation. Moreover the growing
mode persists at 60, 76 and 96 intervals at both tolerances. This is
the spectrum of the auxiliary equilibrium with its own F. At the
minimum the finest spectrum shows a near-zero pair with one apparent
growth rate of 0.00138 that does not persist on the other grids.
We assign no stability verdict there. None of these tests establishes
nonlinear stability.

## How the near miss suggested the dynamical test

This part was added after seeing the positive coupling gap. Let the
equal-period solution have F* = F + δ, δ > 0. Take its geometry,
including the *unrescaled* equatorial radius and both magnetic fields.
Use the original action with coupling F. There is no time-dependent
switch. Now the missing terms on the initial slice are exactly

    C = δ [χ′² + 3 sin²χ/R²]/2,    A = −δ sin²χ₀/b² = −d.

Here C is in proper units, χ₀ is the tip angle and χ′ is in proper
distance. At the axis χ′ = 0, giving C(0) = 3d/2. The corrected data
at tip electric share f are therefore

    Π = ± b³ √(3 f d/κ),     φ_τ = √(2C/κ − Π²/R⁶).

They apply when the quantity under the last square root stays positive.
At the axis they predict

    V_ττ / d = −1 + 3 f / 2,
    b³ V_τττ / (h d) = ∓3 √(f(1−f)).

Thus **2/3 is the initial acceleration threshold for this family**.
It is not a capture threshold. At that share even the stress is
unchanged by the sign choice and the normalized third derivatives
are ±√2. The explicit construction above has a slightly different
threshold. Its constant C(0)/D need not equal 3/2.

For the fitted geometry the period difference from the refined target
is 2.7·10⁻¹³, d ≈ 9.37·10⁻⁹. Use the original detector mass, with
no adjustment to the neighbor. This test uses prepared electric and
scalar data, not the empty dressed detector of #435.

| Electric share at the tip | Predicted normalized acceleration | Observed at 144 modes |
| ---: | ---: | ---: |
| 0 | −1 | −1.000000 |
| 1/2 | −1/4 | −0.250000 |
| 2/3 | 0 | magnitude below 2·10⁻¹³ |
| 0.8 | +0.20 | +0.200000 |
| 0.9 | +0.35 | +0.350000 |

The original [packet RHS](../geometrodynamics/waves/vortex_packet.py)
checks both constraints and accelerations. A complex directional
derivative along the initial evolution checks the cubic term. At
f = 0.9 the normalized third derivative missed a 10⁻⁴ test tolerance
at 96 modes. Errors at 96, 144, 192 and 256 modes are 1.10·10⁻⁴,
3.01·10⁻⁶, 9.70·10⁻⁸ and 1.14·10⁻⁹ or less. The two extra grids
test that derivative only.

For positive Π and f = 0.9, the tip grows at first but has already
dropped below its launch size by t = 0.05. At t = 1 the f = 0
and 0.9 log changes are about −2.36·10⁻⁸ and −2.18·10⁻⁸.
At f = 2/3, t = 0.2, the two signs give +3.82·10⁻¹¹ and
−1.57·10⁻¹¹. The latter traces agree between 96 and 144 modes
within 10⁻¹⁸ at that time.

These tiny displacements are relative to a numerically fitted
equilibrium treated as exact in the perturbation equations. The
packet constraint cancellations do not include the equilibrium
solver's own error. Its dimensionless static constraint diagnostic
is 8.6·10⁻¹² at the tighter launch fit. Attempts to tighten the
collocation tolerance to 10⁻¹⁰ also exhausted the mesh budget.
The finite-time numbers alone would be poor evidence for the
sign law. The separate closed example supplies an analytic check
without an equilibrium fit.

## Reproduction and next question

The static protocol preceded the scan locally. The follow-up was
written after finding the nearby return and before running the mixed
packet test. The cubic calculation, explicit example and extra grids
are exploratory. The GitHub history includes a sync with #455.
Run from the repository root with one BLAS thread.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -m experiments.flux_activation.probe
python -m experiments.flux_activation.witness
MPLBACKEND=Agg python -m experiments.flux_activation.plot
python -m pytest -q tests/test_flux_activation.py
```

The next discriminating test is whether **incoming waves** can
prepare opposite signs of the local product (Π−hφ)φ_τ at a focus
without prescribing an electric displacement there. Match initial
fluxes and energy, keep the tip initially quiet, and measure the
phase-sensitive response after arrival and again after a full
return. A reversible sign change is sufficient for control of the
initial motion. Persistent localization needs an additional test.
