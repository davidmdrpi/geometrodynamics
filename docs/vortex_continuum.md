# A continuum launch interval for both quadratures

**The radius at the axis initially increases in both exact Fourier
launches.** On the closed slice, the analytic solution exists and obeys
the constraints through conformal time 1/256. The error in log radius
relative to the explicit predictor below stays below 0.0000057.
The later inward crossing of R = b/2 is still numerical. This calculation
does not establish collapse from launch.

[Protocol](vortex_continuum_protocol.md) ·
[Verifier](../experiments/vortex_continuum/certificate.py) ·
[Bounds for all eight fields](../experiments/vortex_continuum/bounds.json) ·
[Tests](../tests/test_vortex_continuum.py)

| From t = 0 through 1/256 | Phase 0 | Phase π/2 |
|---|---:|---:|
| Upper bound on maximum acceleration image / allowance | 0.99875 | 0.99980 |
| Lower bound on ∂t log R at axis | 0.000367 | 0.000197 |
| Lower bound on ∂t log(W/x) at axis | 0.001033 | 0.000500 |
| Lower bound on log[R(end,0)/R(0,0)] | 0.00000430 | 0.00000407 |
| Uniform absolute log R error vs explicit predictor | 0.00000545 | 0.00000568 |

The result concerns the specified [#447 data](vortex_launch.md), including
the constrained correction and negative compensator branch. At x = 0,
W itself stays zero. The second rate measures the regular circle factor,
equal there to the lapse. These early signs say nothing about how long
the expansion lasts.

## What is compared

Use the fixed coordinate x with dx = dℓ/N of the bare Fourier reference.
The absolute fields are

    q = (S, w, r, χ, A, G, φ, Π)
      = (log lapse, log(W/x), log R, χ, Aθ/x², g/x, φ, Π).

Take the launch prescription with ψ = u = 0 and λ = −0.0061,
keeping the same free fields, magnetic integral and packet. Extend
these data affinely in time. This explicit comparison function need
not obey the constraints. Only the true solution uses the #447 fixed
point. The archive gives both the error against this comparison
(explicit_q_error, explicit_v_error) and the smaller error against the
tangent using the exact constrained positions and rates (affine_error,
velocity_error). All are absolute, uniform in x and time. No smoothing,
viscosity, spatial projection or numerical time stepping enters the proof.

## A mixed derivative estimate

At time zero let the size of a field f be

    sup_x Σ_{n≥0} ρⁿ/n! max_{0≤j≤n} c^(−j) |∂x^(n−j) ∂t^j f(x,0)|.

Use ρ = 41/2048, c = 5, τ = ρ/c. These are proof parameters. The
wave speed in x is one. The same size with j restricted to zero gives
the initial spatial norm. The supremum is **outside** the sum. Leibniz
and the binomial identity make the norm submultiplicative, also when
restricting j to a finite initial range. It dominates the sum of
absolute Taylor terms on |Δx| + c|t| ≤ ρ.

For each component denote the spatial norms of the initial rate and
its x derivative by v and d. Suppose H bounds the mixed norm of q_tt.
For Δq = q − q(0,·) the needed bounds are

    Δq       ≤ τ v + τ² H/2           q_t ≤ v + τ H
    ∂x Δq    ≤ τ d + τ H/c
    ∂x² Δq   ≤ d/c + H/c².

These hold coefficient by coefficient before summing with the indicated
order shifts. For instance at total order n in ∂x² Δq, j = 1 uses
the n-th spatial derivative of the initial rate's x derivative.
Every j ≥ 2 uses a derivative of q_tt of total order n with two fewer
time derivatives. For ∂x Δq that total order drops to n−1, giving a
factor ρ/n. For Δq it drops by two. Thus one can induct on the number
of time derivatives, keeping **all** spatial orders at each step.

For even f the two apparently singular operations become

    f_x/x = ∫₀¹ f_xx(sx) ds
    [f(x)−f(0)]/x² = ∫₀¹ (1−s) f_xx(sx) ds.

Their respective bounds are 1 and 1/2 times the second derivative
norm, since the spatial increments under the integral shrink
by s. In particular no inverse grid spacing occurs.

### Constructing the spatial norms

The driver first rechecks the #447 contraction. It uses |ψ/N| ≤
3.5 × 10⁻⁶, |z| ≤ 2 × 10⁻⁶ for z = (ψ/N)′, |u| ≤ 4 × 10⁻⁵ and
0.006 < −λ < 0.0062 on the real slice. Primes denote x derivatives.
The [initial norm calculation](../experiments/vortex_continuum/launch.hpp)
uses 512 proper-distance cells of width h. In each cell expand about
the left end on the disk of radius D = h + 1.25ρ. A bound on the sum
of absolute coefficients at D applies throughout the cell for any
increment of norm at most D−h. The test h + ρ‖N‖ < D closes the
composition with ℓ(x) by the power series equation ℓ′ = N(ℓ).
Induct on the spatial order since integration gains one order.
The same bound works for ℓ(sx) with s in [0,1].

[Jet arithmetic](../experiments/vortex_continuum/jets.hpp) retains
orders 0 to 16 and an absolute sum for the rest. The trigonometric
input tail starts at order 17 and uses successive ratio at most
kωD/18. For exp p with polynomial p, use n yₙ = Σ j pⱼ yₙ₋ⱼ.
Sum over n ≥ 17, isolating the unknown tail with denominator
17 − Σ j|pⱼ|. For sine and cosine use the same recurrence on the
pair with the maximum of their coefficient magnitudes. The input tail
of norm b adds at most the larger full polynomial-output norm times
exp(b)−1. The constant-angle calculation reduces by eight, expands
through degree 24 and doubles three times. The error on the reduced
interval of radius 1/2 is below 10⁻²⁵. The vortex quotient uses

    (1−exp(−2a))/sin²θ = 2 (a/sin²θ) exprel(−2a),
    exprel(z) = (exp(z)−1)/z,

where a is the Fourier log circle row. Expand a/sin²θ using
(sin(jθ)/sin θ)² = j + 2 Σ_{i=1}^{j−1} (j−i) cos(2iθ).
For exprel use degree 18 on a norm ball of radius 1/2 with total
error below 10⁻²³, then double four times. For the odd frequencies of
the χ row use cot θ sin((2j+1)θ) = cos((2j+1)θ) +
2 Σ_{i=0}^{j−1} cos((2i+1)θ). The other cotangents use #447.

Write Q = W/x for the bare background. Use Q = ∫₀¹ W′(sx) ds
and the analogous identity for G. The first two derivatives gain
factors 1/2 and 1/3. For log Q use a + log sinc(ωℓ) − log(x/ℓ),
with sinc y = sin y/y. Bound the proper derivatives under the averages
of cos(sωℓ) and 1/N(sℓ), respectively. The real lower bounds 2/π
and 1/1.01, diminished by the derivative norm times the increment,
control the reciprocals by geometric series. The magnetic potential
is A = ∫₀¹ s (βQ/R³)(sx) ds, β the free magnetic constant.

Use the exact #447 Y, A (kinetic coefficient), M₀ and f in

    z′ + z/x = (Y + λ² A)/(4N) − (w′+3r′+(log N)′)z = B,
    u′ = ((log N)′+ψ′)u + M₀/4 + ψ′ f_s − (exp(−2ψ)−1) NBmag W fz/4.

Here w,r are bare and Bmag is the magnetic field. Since
z′ = B − ∫₀¹ s B(sx) ds, the z′ estimate costs 3/2. The verifier
checks strict upper solutions for the spatial norms of z′ and u′,
using the real bounds for the constants and integration for higher
orders. For example ‖z‖ ≤ 2 × 10⁻⁶ + ρ‖z′‖. This closes by induction
on spatial order. It preserves both the linear defect and C₀.

### Wave and constraint closure

Use the [absolute equations](../geometrodynamics/bulk/vortex_regularity.py)
in fixed x, before transport and clock scaling. In the notation of
Disk.rhs take unit T and radius, z = x², Df = f_x/x, and use the
unmodified S equation. The [wave bound](../experiments/vortex_continuum/wave.hpp)
evaluates the six bare accelerations as in [#450](vortex_background.md)
before taking absolute values. The magnetic one is zero. For each
product with reference norm a and change b keep the reference and
change separately. For factors (a,b) and (d,e) the change costs
(a+b)e + bd. Exponentials use exp(change norm)−1 times the
reference norm. The two packet equations are bounded directly.

For example e^(−w)(2A+xA_x) starts at exp(−ψ)β/R³ with bare R.
The winding pole uses E = exp(2(S−w)). Its initial value E₀ is
independent of ψ. For x < 1/8 use the integral identities above
on S−w and on its time increment. Bound the exponential multiplier
in the difference by exp of the argument norm, using elementary
flatness at zero. For x ≥ 1/8 use E₀/x² = (N/W)² directly on
every proper cell that can meet this region, with the reciprocal
sine bounded by its constant minus the nonconstant absolute sum.

The recursion respects elementary flatness. Away from the axis
the formal Einstein residuals satisfy the [weighted Bianchi identities](vortex_background.md)

    (PM)_t = (PC)_x,   (PC)_t = (PM)_x,   P = WR³.

Both start at zero. Given q through time order j+1 the constraints
through order j are therefore zero, using the wave equations through
j−1. With S = w at zero through order j+1 the vortex quotient is
regular through order j. Evaluating the two metric equations at
zero gives S_tt − w_tt = C there, by parity and equality of the
axis values and rates. Thus the next order also agrees. The identities
used away from zero extend coefficientwise by continuity. Equatorial
reflection of the physical variables commutes with the equations,
including reflection of Aθ about its prescribed equatorial value.
This extends the solution over the other half in its own polar chart.

The search for H is untrusted. Acceptance requires that every component
of the interval upper image be strictly below H. Starting with no
acceleration coefficients and adding one time order at a time gives
the mixed bound above. The series then converges absolutely in each
open diamond, with termwise derivatives on smaller diamonds. Its
coefficients are derivatives of analytic functions on the real slice,
so the local sums agree on overlaps by their time Taylor series.
This constructs the unique analytic solution there. The computation
uses the [#446 arithmetic assumptions](vortex_enclosure.md).

## Errors and the boundary of the result

A second calculation with ρ = 2⁻²⁰ and c = 2³² gives H₀, a sharper
bound on the constant acceleration term only. At time t ≤ 1/256
the remaining acceleration costs at most (t/τ)H. Integrating once
and twice bounds the rate change and the error from the tangent by

    t H₀ + t² H/(2τ),     t² H₀/2 + t³ H/(6τ).

For the explicit predictor add 3.6 × 10⁻⁶ for the three log positions.
The rate correction on the first six components is bounded by v/64
plus 0.0062 × 0.00004 on the first three. The code builds v with
speed 0.0064, so 1/64 covers the 0.0001 speed error. The packet
correction is at most 0.000015 v. At the axis the initial lower
rate for each of w,r is 0.006 (−f(0) − 0.00004), using the exact sum
of its Fourier velocity coefficients for f(0).

At the endpoint the remaining spatial radius is 1/2048. On the disk
|x| ≤ 1/8192 the absolute sum from x¹⁰ onward costs at most 4⁻¹⁰
times the larger-disk norm. For positions first subtract the constant
launch value and use ρ‖q_x(0)‖ + τ v + τ² H/2. For rates use v + τ H.
The bounds are below 2.9 × 10⁻⁷ and 3.2 × 10⁻⁸ respectively across
all fields. These are tails at the **early** endpoint only.

**The single step to 1/32 failed.** Even the A equation alone requires
c > 2 in this majorant because its image contains 4H_A/c². Thus
ρ > 1/16 would be needed. The first proper cell selected by the
far test starts at ℓ ≤ 0.125/1.84, whereas D would exceed 0.078.
Its disk would include the sine zero. The reciprocal test must fail.
This obstruction belongs to this choice of estimates. More generally,
restarting with just the guaranteed diamond consumes cΔt of spatial
radius each time. Subdivision alone gives no long-time control.

Reaching the numerical crossings near t = 38 still needs a bound
that carries spatial regularity over many traversals. A concrete test
is to transport the principal wave part along real characteristics
and bound the residual in an analytic strip with a separately
controlled axis chart. The test must show that the **remaining**
spatial radius suffices at the crossing, enclose the low coordinates
and verify the late tail and crossing direction. No application of
the reversal boxes to the actual launches follows here.

## Reproduction

From the repository root with Python and a C++20 compiler, run

```bash
python -m experiments.vortex_continuum.certificate
python -m pytest -q tests/test_vortex_continuum.py
```

The protocol preceded the interval runs. The short diamond, the split
at 1/8, the extra estimate on the constant coefficient and the initial
expansion test are exploratory. The checks rerun both #447 contractions.
The archived decimal summaries are for display. Acceptance uses binary
interval endpoints and exact rational comparisons.
