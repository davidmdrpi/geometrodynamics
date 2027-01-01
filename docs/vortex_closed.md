# Two closed collapsing spaces and a comparison with the original launches

[Protocol](vortex_closed_protocol.md) · [Replay](../experiments/closure_ledger/vortex_closed_probe.py) ·
[Closed data](../geometrodynamics/bulk/vortex_closed.py) · [Handoff](../geometrodynamics/bulk/vortex_handoff.py) ·
[Higher orders](../geometrodynamics/bulk/vortex_bridge.py) ·
[Archive](../experiments/closure_ledger/runs/20261227_vortex_closed_probe) ·
[Tests](../tests/test_vortex_closed.py)

**Both original packet launches numerically enter the region of continued
contraction in [#444](vortex_continuation.md).** Moving the radial series
transfer from 3b to b/2 gives the same
transverse reversal within 0.00155%. All eight uncorrected evolutions
pass the sampled tests. So do eight further evolutions after solving
the constraints at b/2.

**There is a separate exact construction.** Each #444 centre extends
to smooth constrained data on a closed two-axis space with the same
fluxes, winding and reflection rule. The extension preserves the entire
causal past of the limiting tip event on the initial slice. Both tips
therefore reach divergent curvature in finite proper time. This answers
the first question in the [review](https://github.com/davidmdrpi/geometrodynamics/pull/444#pullrequestreview-6525497501).

**The constructed exterior is contracting almost as fast as the tip.**
Its four-dimensional orbit volume W R³ has the same fractional coordinate
rate L/T as the tip limit throughout the exterior. This construction
is compatible with a crunch of the whole space. In the original
numerical launches the equator stayed near 7.3b as the tip went from
b to b/4. See the [slower extension and continuous enclosure](vortex_enclosure.md)
for a separate construction motivated by the
[#445 review](https://github.com/davidmdrpi/geometrodynamics/pull/445#discussion_r5070193816).

The constructed exterior is new. The identification with the original
closed-universe histories remains numerical. In particular, the proof
below controls all orders from five up through the reversal **given**
an analytic entry bound and continuous bounds on the axis and orders
one through four. A spatial fit and samples in time leave both issues
open for the continuum launches.

## 1. Following the original launches

Use the same [packet](vortex_packet.md), J/b³ = 0.01, negative
compensating velocity and phases 0 and π/2. We regenerated the
whole-space solutions from time zero at 80 and 96 nodes for phase
zero and 112 and 128 for π/2. These share the original model,
initial constraint solver and evolution to the inward 6b region.
The [patch](vortex_focus.md) then continues to b/2. The six incoming
diagnostics and the patch residuals are stored with each new slice.

The [#442 fit](vortex_regularity.md) started at 3b. Here the original
spatial solver continues through the region where the delay settles.
We use the first 12 or 24 cells on x² ≤ 0.4 U, with U initially
−1/r_t at the tip. The corresponding 3U disk would be too small for
this fit. We fit degrees four and six, impose elementary flatness on
the two constant coefficients, and keep the other coefficients
unchanged for the registered comparison. The maximum adjustment is
1.04 × 10⁻⁸. The largest absolute fit residual is 1.43 × 10⁻⁸.
All runs pass the parent constraint and buffer tests up to transfer.

We evolve directly in x²/(0.001 U) with U proportional to exp(w₀+3r₀).
This removes half the coefficient transport of the earlier x²/(9U²)
basis. At b/16 we normalize T = cU by v_r,₀ = −1. Multiply positions
of degree n by cⁿ, velocities by cⁿ⁺¹ and apply the #444 electric
normalization. The b/2 construction below uses this same clock,
including on replay after correction. The latter changes the b/16
normalization by less than 6 × 10⁻¹⁵. We sample the initial state,
the transverse reversal and eight crossings per halving for 18 halvings.

| Largest discrepancy or occupancy across both series degrees and both grid sizes, including corrected runs | Phase 0 | Phase π/2 |
| --- | ---: | ---: |
| Reversal R/b relative to #442 fine degree eight | 1.95 × 10⁻⁶ | 1.55 × 10⁻⁵ |
| First volume coefficient relative to #444 | 4.97 × 10⁻⁶ | 1.05 × 10⁻⁵ |
| Position gap through order four / individual ceiling | 0.000211 | 0.00000365 |
| Velocity gap through order four / individual ceiling | 0.00000206 | 0.00000642 |
| Maximum absolute axis position gap in log/field variables | 9.10 × 10⁻⁶ | 3.68 × 10⁻⁵ |
| Maximum absolute axis velocity gap | 1.08 × 10⁻⁶ | 9.56 × 10⁻⁶ |
| Relative clock gap | 5.45 × 10⁻⁶ | 2.92 × 10⁻⁵ |
| Largest sampled ratio to an intermediate bound | 0.975 | 0.953 |
| Largest late axis ratio | 0.993 | 0.991 |
| Largest late nonconstant ratio | 0.508 | 0.720 |

These are upper roundings of measured differences. The reference
coefficients are the decimal polynomial centres before the tiny #444
velocity corrections. Those corrections cost at most 1.6 × 10⁻⁹ in
the norm of that study. The two transfers share the same early
evolution. Moving the transfer tests the spatial method used from
3b to b/2 and the series basis used subsequently.

The constraints quoted here are the absolute sums of coefficients of
T²C and xTM through the orders with input support, in the integration
basis. Across the eight uncorrected runs they are below 7.21 × 10⁻⁹ at
transfer and entry. With correction they are below 1.12 × 10⁻¹⁶ at
transfer and 1.13 × 10⁻¹⁴ at entry. The largest relative change in the
reversal caused by correction is below 1.48 × 10⁻⁹. Up to eight late
raw coefficients are below the solver absolute tolerance of 10⁻⁵⁰.
Neither the agreement nor these residuals are error enclosures.

## 2. A sufficient estimate through the reversal

Use the #444 notation for the absolute fields, with z = x²/(0.016 T)
instead of y = x²/(0.001 T). The following is an initial tail criterion
and a finite list of conditions on lower histories. It does not use
the sign of the transverse rate. The constants were chosen after
inspecting the trajectories. Use the same parameters, with N ≤ 1 and
vacuum amplitude squared ≤ 0.00005. Write D = −v_w,₀−3v_r,₀,
U = (TN/R³)² here, J = Π−hφ and P = U(4Q²+κJ²).

Require these axis bounds over the interval from b/2 to 2⁻¹⁹ b.

    T ≤ 0.00008, D ≥ 1.08, v_w − 3v_r ≥ 0
    |v_w| ≤ 0.35D, |v_r| ≤ 0.41D, |vχ| ≤ 0.71D, |vφ| ≤ 1.06D
    |v_A| ≤ 0.15, |v_G| ≤ 0.02, |vΠ| ≤ 0.00006
    |A| ≤ 0.6, |G| ≤ 0.25, |φ| ≤ 7, |J| ≤ 0.3
    U ≤ 230, U |J| ≤ 24, P ≤ 0.65, (T/R³)² ≤ 1200
    (T/R³)² T/0.016 ≤ 0.01, T/N² ≤ 1.3, (TN/R)² ≤ 10⁻⁵.

Use position and velocity ceilings aᵢ/n³ and bᵢ/n² for zⁿ in the
#444 order (s,w,r,χ,A,G,φ,Π), with its electric convention.

    a = 10⁻⁴ (90,45,45,45,45,45,70,16)
    b = 10⁻⁴ (90,45,45,45,45,45,70, 1)

Assume these ceilings for all positive n at b/2 and for n = 1 to 4
throughout. Then they hold for every n ≥ 5 throughout. At the far
end every such order satisfies the #444 entry ceilings automatically
because its coefficient in y is divided by 16ⁿ. The tight case is the
electric velocity, 0.0001/16⁵ < 10⁻¹⁰. The final axis and first four
orders must also pass the separate late test.

**Proof.** Use the [#443 coefficient products](vortex_tail.md) with
constants 8 and 24 for the n² and n³ norms. In physical coefficient
units an exponential with unit constant and n³ variation u costs

    E(u) = u [1 + 12u/(1−8u)].

Indeed after the quadratic term the ratio in the factorial majorant
is at most 24u/3. Keep P and the scalar pull in the n³ norm. Write
e = E(2a_s+6a_r), j = T_max aΠ + 0.024 aφ. Their variations cost at most

    0.65e + (1+24e)κ(48j+24·230 j²),
    0.024[24e + (1+24e)230j].

For the other spatial products use the n² norm. In the code the second
component of a Cap is in units of δ as in #443. The derivative 2∂z
costs 2aᵢ both at zero and in variation. Multiplication by z sends
(c,b) to (0,max(c,4b)) in physical units. Thus the regular magnetic
derivative 2A+2z A_z has cap (1.2,4a_A) and the winding derivative
G+2z G_z has cap (0.25,3a_G). The vector, curvature, scalar and vortex
terms in [bridge_margins](../geometrodynamics/bulk/vortex_bridge.py)
follow the full #443 products with these caps. The electric gauge term
has prefactor 0.016 T/N². Bare second derivatives cost at most
4(T/0.016)n aᵢ after multiplication by n².

Divide the velocity comparison by D. For the common volume product
cancel its axis part, leaving damping n. Its cost is at most
(|vᵢ,₀|/D + 8bᵢ/D)(b_w+3b_r). The A equation has damping at least
n−0.7, even on the expanding leg. The electric velocity has damping
at least n. For s retain damping n+1 and bound the simplified time
polynomial of #444, with the coefficient of the sphere variation
bounded by 3(0.35+2·0.41). All the remaining costs are constant,
decreasing in n, or linear in n with slope 4(T/0.016)aᵢ/D < bᵢ.
The worst face is therefore at n = 5. The minimum rational velocity
slack exceeds 0.000296. The position slack (n−eᵢ)Daᵢ−nbᵢ is
at least 0.0018, with eᵢ = 1 only for Π. The uniform finite-cutoff
and analytic uniqueness arguments of #443 now apply.

A simpler sufficient condition for the initial tail of an actual
launch would be analytic continuation to |z| ≤ 20 with every
normalized series bounded there by ten. Cauchy's estimate gives
10/20ⁿ for each coefficient, smaller than both ceilings from n = 5.
The fit measures only real positive arguments. It supplies no bound
on that complex circle.

## 3. Constrained data at b/2

This is an additional control after the registered uncorrected runs.
Freeze each polynomial as decimal data with R = 0.05 exactly and the
first three position constants stored as N, W/x and R. Apply the
[constraint map of #444](vortex_continuation.md) to correct the two
velocities v_s and vχ. Use the norm Σ |fₙ|6ⁿ in z. Set Z = w+3r,
L = v_w+3v_r, d = 2z∂z. The exact equations for the changes hₛ, k are

    hₛ = (−M₀ + F(dχ)k)/(1+dZ)
    k  = (C₀ + L hₛ − F k²/2)/(F vχ)

with C₀ = T²C and M₀ = xTM evaluated on the centre.
[The certificate](../geometrodynamics/bulk/vortex_handoff.py) evaluates
their main polynomials by exact rational convolutions. It retains all
metric, sigma and scalar derivative terms. In particular the spatial
part of C₀ from those derivatives is T/(0.016 z) times

    −d²Z − dw − (dw)² − 6(dr)² − 3 dw dr + ds(1+dZ)
    − [F(dχ)² + κ(dφ)²]/2.

Here are bounds justifying the extra 10⁻⁶ in each residual. The
certificate checks all position variations below 0.01, Euler derivatives
below 0.02, T < 0.00008, 0.0075 < N < 0.009 on axis and R = 0.05
there. Thus the absolute series norms satisfy

    ||T² exp(2s−6r)|| < 0.00004,   ||T² exp(−6r)|| < 0.45,
    ||T exp(−2w)|| < 1.46,        ||J|| < 0.30.

The wall in C₀ costs below 3.5 × 10⁻⁷. The vector terms use
||vΠ|| < 0.00006 and ||d qΠ|| < 0.02 with the electric normalization,
so in C₀ they cost less than 10⁻⁸ and in M₀ below 3 × 10⁻⁸.
The magnetic derivative has norm below 0.0141 and ||v_A|| < 0.0001.
Thus its two gauge energies together cost below 2 × 10⁻⁸ and the
momentum term below 2.1 × 10⁻⁷. With ||G|| < 0.04, ||dG|| < 0.02
and ||v_G|| < 0.011 the winding, gradient and kinetic terms cost
less than 10⁻⁸ in either constraint. Curvature, vacuum, mass and
the 10⁻¹² uncertainty in F together cost below 10⁻⁸. These estimates
use the #444 parameter ranges with the smaller vacuum amplitude above.

The first trial radius of 10⁻⁵ for the correction did not certify
every fit. On the enlarged ball ||k|| ≤ 5 × 10⁻⁵ the map contracts
with Lipschitz bound below 0.057. The image satisfies ||k|| < 1.27 × 10⁻⁵
and ||hₛ|| < 9.1 × 10⁻⁶. Each coefficient correction is bounded by
the ball radius divided by 6ⁿ. The exact check through n = 7 covers
the rest since n²/6ⁿ is decreasing. This supplies the initial series
bounds for eight constructed constrained profiles at b/2. We replayed
the retained coefficients using the complete constraints. Neither
their fitted free profiles nor their later low histories are validated
representations of the continuum launches.

## 4. Closing each late centre on a compact space

Here we return to the **two exact #444 late centres**, independently
of the b/2 computations. Use a northern chart 0 ≤ x ≤ 2, constant
clock scale T equal to its entry value and the original Maxwell
half-flux Φ per radian. The construction works for |Φ| ≤ 1. Numerical
checks use the original integral ∫ B W dℓ ≈ 0.06587. The conserved
three-form charge, couplings and unit winding are unchanged. This is
a Cauchy slice. It need not satisfy the static equilibrium equations.

For a step on [a,b] put u = (x−a)/(b−a), H(u) = exp(−1/u) for
u > 0 and zero otherwise. Use H(u)/(H(u)+H(1−u)). All joins are
smooth. In [the implementation](../geometrodynamics/bulk/vortex_closed.py)
the regular logarithm w is log(W/x), while the potential and vortex
magnitude in the constraint evaluator are the physical Aθ and g.
All velocities in this section include the factor T.

1. **Core and collar, 0 to 2T.** Keep the free #444 polynomials
   unchanged to x = T. Over [T,2T] blend the regular positions into
   their axis constants, except for Aθ/x² which goes to zero and
   r which goes to r₀ + 10⁻¹⁵. Blend the two radius velocities
   into their axis values. Blend all free matter velocities to zero.
   The lapse and sigma velocities will be solved, including in the
   core. The tiny positive offset keeps the sphere larger outside
   the tip. Both actual r₁ are positive and exceed 0.00002, so the
   axis is a strict local minimum.
2. **Equalize expansion rates, 2T to 3T.** Keep positions fixed
   in regular variables. Interpolate the circle and sphere rates to
   the common value u = (v_w,₀ + 3v_r,₀)/4 with the same step.
   Their volume rate L stays constant.
3. **Rotate the matter rates, 3T to 4T.** Take v_s = v_w = v_r = u.
   With χ and φ both spatially constant, rotate the kinetic vector
   (√F vχ, √κ vφ) through a quarter turn, starting on its positive
   first axis. The Hamiltonian constraint fixes the length. Only vφ
   persists after 4T.
4. **Exterior.** Keep s, φ and Π constant. Over x = 1/4 to 1 use
   one step to interpolate log W from log(Nx) to log N, r to zero,
   χ to π/2, Aθ to Φ, and g from xG₀ to G₀. Continue to the equator
   at x = 2 with these constant physical positions. Keep the three
   metric rates equal and let the Hamiltonian determine positive vφ.
5. **Reflection.** Reflect the metric, g, φ and Π evenly, χ about π/2
   and Aθ about Φ. The southern regular gauge subtracts 2Φ from
   the reflected potential. Thus the flux over the cover per radian
   is 2Φ. This uses the same classical flux convention and antipodal
   rule as [the packet model](two_flux_evolution.md). The equatorial
   odd velocities vanish on a neighbourhood. At each axis W vanishes
   with derivative of magnitude N, Aθ vanishes quadratically in its
   regular gauge, and g vanishes linearly. This gives the smooth
   closed cover with spatial topology S² × S³.

### Solving the constraints throughout the join

Write d = x∂ₓ. In the core and first two collars, set v_s and
vχ temporarily to zero. The momentum residual xTM then determines

    v_s = a + b vχ,   a = −xTM|₀/(1+dZ),   b = F dχ/(1+dZ).

With v_s = a and vχ = 0 let E denote the Hamiltonian residual T²C.
Take the positive root

    vχ = Lb/F + √[(Lb/F)² + 2E/F].

This branch agrees with the #444 solution on the core by positivity
and uniqueness of the positive root. The root varies smoothly even
where the free data become constant. From 2T to 3T the momentum
equation gives v_s = v_w because dL = 0 and all matter momentum
products vanish. After 3T the isotropic rates solve the momentum
constraint identically, including where the volume gradient vanishes.
Indeed the three spatial metric terms cancel, ds = 0 and no matter
field has both a gradient and velocity. The required kinetic length
is √(2E), now evaluated with the common metric rate and zero matter
velocities.

The following conservative bounds ensure E > 0 without relying on
a sample minimum.

* On x ≤ 2T, y = x²/(0.001T) ≤ 4 × 10⁻¹⁶. In each uncut regular
  polynomial the variation, first and second Euler derivatives are
  below 0.01y by the #444 ceilings. For a unit step the first two
  ordinary derivatives are below 10 and 400 in absolute value. This
  follows from H ≤ 1, |H′| ≤ 1, |H″| ≤ 8 and a denominator at least
  exp(−2), by differentiating the quotient. In the collar x/T ≤ 2.
  Thus the first two Euler derivatives of the blended logarithms are
  below 10⁻¹¹ including the offset. For x < T the factor (T/x)²
  cancels against y in the spatial terms. In particular 1+dZ > 0.99.
* The free geometry rates obey −v_w, −v_r in [0.245,0.365].
  In the first collar the nonconstant parts change them by less
  than 10⁻¹⁵. In xTM, |dL|, |ds|, |dw|, |dr|, |dχ| and |dφ| are
  below 10⁻¹¹. For Π the physical derivative has the extra T,
  and vΠ = T Π_t here. Use T²/R⁶ ≤ 225 on axis. The gauge and
  winding momentum products have at least x² and the magnetic
  denominator after regularization costs at most 10⁴ since the
  two axis lapses exceed 0.012. These bounds give |a−v_w| < 10⁻⁷.
  The geometry kinetic term is therefore bounded below by
  10·0.245² − 10⁻⁶, using v_w² + 6v_w v_r + 3v_r².
* On this interval the scalar kinetic cost is at most κ·1.34²/2.
  The wall costs less than 0.002 using the paired bounds on U and J
  in #444. The remaining terms together cost less than 0.001.
  For example |Aθ,x| ≤ 30x and |g_x| ≤ 2 by the regular collar
  formulas, so their gradient energies carry T² even at the tip.
  The remaining electric derivative terms use the same T²/R⁶
  cancellation as in the momentum equation. The estimates continue
  to 3T, where the free matter velocities are zero. Thus E > 0.4.
* From 3T on the geometry kinetic term is 10u² ≥ 10(1.10/4)².
  The wall decreases or stays fixed because R is nondecreasing
  and J is constant. Where W = Nx, the singular terms of the
  circle curvature cancel. For x ≥ 1/4 the physical W is at least
  N/4, the first two spatial derivatives of log W, r, χ, Aθ and g
  are bounded by 10⁵ using the step bounds, and all gradient and
  curvature costs carry T². The sphere curvature uses R ≥ 1.9 × 10⁻⁷.
  The largest extra potential factor, 10⁷(g²−vev²)², also carries
  T². These costs sum to less than 0.001. The rotation and the
  exterior have positive reserve throughout.

As checks, 1,203 samples per northern half gave minimum reserves
above 0.768 and 0.820 respectively. The maximum absolute values of
T²C and xTM were below 3.34 × 10⁻¹⁶ and 7.11 × 10⁻¹⁵.

From 2T to the equator, L/T is constant at approximately −1.1086/T
and −1.3145/T respectively. Only the tiny core and inner collar
variations are exceptions. A kinetic approximation would put the
exterior on roughly the same T/D coordinate timescale as the tip.
This is an initial-rate comparison. The [later lifetime calculation](vortex_visibility.md) now bounds
the equator using the homogeneous region.

### What is inherited

In conformal coordinates radial null speed is one. From #444 the
remaining axis coordinate time is at most T/1.05 < T. Every past
cone from a regular point of this axis before the limiting event
therefore meets only the unchanged core. Local uniqueness in that
domain gives the same tip history, finite tip proper time and
divergent curvature. The same argument applies by reflection at
the other axis. It requires no assumption of a smooth global time
slice reaching that event elsewhere. It does not locate an event
horizon or say which singularity occurs first in the exterior.

## What would establish the original-launch claim?

For each exact closed launch one still needs a controlled solution
from launch to b/2, with an analytic bound at transfer, then an
enclosure of the axis and first four orders through the reversal and
into #444. The estimates above remove the need to track an infinite
set of independent higher-order histories. The [follow-up](vortex_enclosure.md) encloses those finite histories
starting with the new constrained b/2 data and allowing the force
from degree five. It still requires a validated early handoff to
apply to the original launches.

## Reproduction

The archive includes all four b/2 transfers. The second command
regenerates them starting with the original closed launches.

```bash
export OPENBLAS_NUM_THREADS=1
python -m experiments.closure_ledger.vortex_closed_probe --out /tmp/closed
python -m experiments.closure_ledger.vortex_closed_probe --from-launch --out /tmp/closed-full
python -m pytest -q tests/test_vortex_closed.py
```
