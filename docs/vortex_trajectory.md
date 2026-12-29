# Constrained packet evolution through t = 1/2

**Both continuum launches reach 1/2.** For the finer long-window
calculation the axis expands through t = 0.338 and its radius at
7/16 is still larger than at launch, in both phases. At 1/2 the
whole-slice log-radius error against the explicit affine comparison
is below 0.00288. That excludes an early halving but leaves the sign
of the rate and the net change at 1/2 unresolved. The inward crossing
near t = 38 and the connection to the local collapse proof remain open.

[Protocol](vortex_trajectory_protocol.md) ·
[Computed bounds](../experiments/vortex_trajectory/bounds.json) ·
[Tests](../tests/test_vortex_trajectory.py) ·
[Previous quadratic calculation](vortex_forcing.md)

## Results

Each entry below takes the worse of the two phases and rounds
outward. The errors are uniform from launch through the stated time
against log R₀(x) − 0.0061 t f_r(x). A longer window retains signs
for twice as many successive transfers before taking absolute values.
The first and third rows are the registered comparisons. The other
two use the additional longer windows of #454.

| Cells / window | Positive axis rate through | Coverage | Error at 1/4 | 5/16 | 3/8 | 1/2 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 1024 / 80 | 0.278 | 0.48321 | 0.000074 | 0.000201 | 0.000949 | failed |
| 1024 / 160 | 0.305 | 0.5 | 0.000065 | 0.000124 | 0.000370 | 0.01047 |
| 1536 / 120 | 0.298 | 0.5 | 0.000066 | 0.000138 | 0.000493 | 0.02209 |
| 1536 / 240 | 0.338 | 0.5 | 0.000060 | 0.000094 | 0.000204 | 0.00288 |

At 1536 / 240 the two phases separately give the following bounds.
The rate uses a time interval. The gain compares two instants.

| Phase | Axis log rate through 5/16 | Axis log gain at 7/16 | Error about computed trajectory through 1/2 | Explicit affine error through 1/2 |
| --- | ---: | ---: | ---: | ---: |
| 0 | ≥ 0.000733 | ≥ 0.000096 | ≤ 0.002659 | ≤ 0.002706 |
| π/2 | ≥ 0.000685 | ≥ 0.000066 | ≤ 0.002768 | ≤ 0.002874 |

At 3/8 both long windows independently give log gain above 0.00025
in both phases. Even the 1536 / 120 enclosure excludes halving
through 1/2 since the explicit axis comparator increases and the
initial correction is below 0.000003. The formal loss of coverage at
1024 / 80 occurs at the exponential range guard in the bootstrap.
There is no evidence here of a physical singularity at that time.

### What changed

The 1536 / 120 phase π/2 bound at 1/4 was 0.007297 in #454. It is now
below 0.000066. The trial Hamiltonian and normalized momentum defects
are below 1.43·10⁻⁹ and 4.12·10⁻¹⁰, respectively, including interpolation.
The speed error is below 1.21·10⁻⁶. The largest of the eight uniform
evolution defects is below 1.43·10⁻⁸. These are upper bounds. The
reduction measures improvement of the comparison method.

An exploratory proper-distance fit gave sampled defects of order
10⁻³ on the complex line. The conformal polynomial worked much
better. An initial interval trial applying the full residual
interpolation factors also to the reference amplitudes and bounding
s,w by separate Q,Z,r norms stopped near 0.344 on 1536 / 120.
Preserving the signed metric combinations and using the actual time
degree for the amplitude estimates reached 1/2 on that same mesh.
The exploratory runs determined implementation choices. Only the
final checks below support the claims.

## What the comparison solves

Take exactly the two [#447 launches](vortex_launch.md), including the
small static errors. I use the analytic continuation and regularity
argument of [#452](vortex_strip.md) on |Im x| ≤ ρ = 3/128, and the
signed two-direction edge operators of [#453](vortex_signed.md).
As in those proofs this is a radial continuum statement for the frozen
Fourier inputs, subject to the stated binary64 arithmetic assumptions.

The [#454 review](https://github.com/davidmdrpi/geometrodynamics/pull/454#pullrequestreview-6541759815)
found that the launch correction and forced response nearly cancel in
s−w at the axis only when the packet evolves correctly. To retain that
cancellation I integrate a single signed eight-field trajectory including
the nonlinear packet, its gravity and the constrained launch. I impose
Q = Z on axis in the polynomial. This can change the equations.
The verifier charges **all** the resulting residual, including the
constant mode used to enforce that identity. The comparison solution
need not itself solve either constraint.

Write Q = s+3r, Z = w+3r and use r, c, z = δA/W², f = δg/W, φ, Π
as the other six rows. The [proposal](../experiments/vortex_trajectory/propose.py)
uses 168 cosine modes in θ = πx/(2X) with the equatorial parities of
#447. X is the conformal length. The time polynomials use degrees
0 to 104 in cos τ = 4t−1. Their coefficients come from integrating
an acceleration fit twice. All their decimals are untrusted inputs.
The trial launch ψ₀, u₀ uses the same spatial basis with both values
set to zero at the equator. The [reader](../experiments/vortex_trajectory/grid.hpp)
recomputes those constants and the Q constant in every time mode.
The angle and Maxwell rows use odd cosine frequencies. The circle W
in all transforms is the fixed background circle.

## Enclosing the continuum residual

[check.hpp](../experiments/vortex_trajectory/check.hpp) tests the two
constraints, the 15 initial characteristic and position discrepancies,
and the [eight accelerating equations](../experiments/vortex_trajectory/residual.hpp).
Use the expanded Hamiltonian, with coefficient N²(−2V+2H+B²) multiplying
ψ₀ and derivative term −4ψ₀″−4(D−a)ψ₀′. The coefficient δ from #447
belongs with the divergence operator and would count a lapse term twice
here. The momentum residual is normalized as the first-order equation
for u. For Maxwell and the vortex multiply the evolution defects by W
to obtain the physical null loads. Use both signs for all initial data.
For Z, multiply the initial null discrepancy by W before estimating
between samples, then pay the #452 boundary bound on 1/|W|. The term
W′δZ/W alone can have a pole. The corresponding vortex quantity
j = Wf already has a zero.

The verifier evaluates the boundary x+iρ at 3585 spatial points from
0 to X and 513 times equally spaced in τ from 0 to π. Reflection,
conjugation and exchange of directions supply the entire two circles.
Use the #453 inverse chart and #451 Taylor algebra with degree 32 for
these samples, retaining the original degree 16 for edge transport.
For dot products of at most 168 terms, the midpoint product and sum
errors are at most 4·10⁻¹⁴ times the absolute product sum, plus a
negligible underflow allowance. Each input radius includes 2·10⁻¹³
of its midpoint magnitude. The sum of radius products and cross terms
is inflated by 1+10⁻¹¹ plus 10⁻²⁰⁰. Time derivatives use the finite
cosine sum for Uₖ₋₁ in Tₖ′ = k Uₖ₋₁. For the small complex exponential
the omitted tail is at most 2(1/8)¹¹/11! < 10⁻¹⁷.

### Larger contours

Here are details for reproducing the generous analytic bounds used
in [propagate.cpp](../experiments/vortex_trajectory/propagate.cpp).

* On |Im ℓ| ≤ d = 0.066 the absolute exponential Fourier sums for
  log N, log(ωW/sin ωℓ), log R, χ−π/2, g/sin ωℓ are bounded by
  2, 4, 3, 2, 1 respectively, and every other input by 100.
  For log N the real variation from the real line is at most
  0.234 |Im ℓ|/d by convexity of cosh−1, and the imaginary part is
  below 0.46 by the sinh sum. Thus Re N > 1/4. Following dℓ/dx=N
  vertically cannot reach height d before conformal height
  d(1−0.234/2)/1.01 > 7/128, using exp(−v) ≥ 1−v and #447.
  The imaginary part of ℓ grows at least one quarter as fast as
  that of x. Hence W has no other zeros in this strip. On either
  boundary at height ρ or 7/128, |1/W| ≤ exp(4)/(ρ/4) < 10⁴.
* On the larger spatial boundary at real time, and separately at
  height ρ with |Im τ| = 0.296875, the proposal's exponential sums
  are ≤ 0.1 in each row except f, where the cap is 2. Launch
  profiles are below 0.001. For these sums x derivatives cost at
  most 305 per derivative and t derivatives at most 4·104² each
  by the same finite U sum. Input ℓ derivatives cost at most 240
  each. Thus |N| < 1.3, |1/N| < 3, |W| < 64, |W′| < 10⁵,
  |W″| < 10⁹, |W′/W| < 10⁹ and |R⁻⁶| < 7·10⁷.
  With these bounds the largest polar products W(W′/W)²f and
  W″f are below 2·10²⁰, |j| < 128, |j′| < 3·10⁵,
  |W(∂x z+2W′z/W)| < 3·10⁴, and |N²/W²| < 2·10⁸.
  Substitution in the displayed code gives 10²⁸ as a common
  upper bound for defects and initial discrepancies. For position,
  rate and first spatial derivative samples on the spatial contour
  10¹⁰ suffices. At the real axes the apparent poles are removable
  by parity, Q−Z vanishing to second order, W′²=N² there, and
  the extra W for the initial Z discrepancy. These identities
  hold for complex time too.
* For a periodic analytic function bounded by B at distance d₁
  above and below the sample line the discarded Fourier sum beyond
  degree L is at most 2B exp(−d₁(L+1))/(1−exp(−d₁)), by shifting the
  coefficient integrals. For space use d₁ = 0.89/32 and L = 3840,
  and for time d₁ = 0.296875 and L = 360. Both tails are below
  10⁻¹⁵. For the amplitudes use L = 2200 in space with tail 10⁻¹⁴
  and exact degree 104 in time.
* If the sample maximum is m, the mesh spacing Δ and the tail ε,
  the full bound is (m+ε)/(1−L²Δ²/8)+ε. Indeed, the linear
  interpolation remainder of the retained polynomial is bounded by
  Δ²/8 times its second derivative norm, at most L² times the
  polynomial norm. For the latter inequality one can differentiate
  by shifts (2j−1)π/(2L), j = 1,…,2L, with weights
  (−1)^(j+1)/(4L sin²(shift/2)). Summing the geometric series on
  modes −L,…,L verifies the identity, and applying to sin(Lx)
  at zero gives absolute weight sum L. Apply twice. Extend in time
  at fixed spatial samples first, then in space at each real time.
  The maximum principle supplies interior bounds for regular fields.

## From constraint residuals to launch error

Write H₀ and M₀ for the resulting positive trial defects. Put
Zₑ = sup |((ψ−ψ₀)/N)′| on the strip. All differences below are
between the exact #447 solution continued as in #452 and the trial.
The [replay](../experiments/vortex_trajectory/certificate.py) repeats
the real contraction and checks the strip constants before propagation.

Integrating from the equator along the real line and then vertically
gives |Δψ| ≤ 1.8 Zₑ and |Δψ′| ≤ 6.3 Zₑ. Indeed |N| ≤ 1.001,
|a| ≤ 2.86 and 1/|N| ≤ 1.84 exp(2.86ρ) < 1.98. The momentum
integrating factor bounds |Δu| by U = 3.6(M₀+14 Zₑ). Here 3.6
covers the path length and integrating factor ratio. The source
coefficient is bounded by (0.811+10⁻⁵)6.3 +
1.001·5.81·0.141·11.03·1.8/2 < 14.

In the divergence form of #447, |ΔA| ≤ 20 U+4.5 Zₑ and
|ΔY| ≤ 0.02 Zₑ. For the former use 4(f_s+f_w+3f_r)+20u and
exp(−2ψ)(Wfz)². For the latter the four contributions are bounded
in units of Zₑ by

    4.5·10⁻⁶ · 1.8
    12 · 3.3·10⁻⁵ · 6.3
    1.001 (4·0.023 + 8·90 + 2·34) · 3·10⁻⁶ · 1.8
    8 · 1.001 · 0.0007 · 1.8.

The last line uses the absolute packet cost majorants of #452.
Put G = H₀ + 0.02 Zₑ + 4·10⁻⁵(20 U+4.5 Zₑ). The exact A has
real weighted mean ≥ 0.112, I(|A|) ≤ 0.251 and strip norm ≤ 3.2
by the #447 prefix bounds and the checked ψ,u caps. Integrating
the divergence to the equator gives |Δ(λ²)| ≤ G/0.112 since
both endpoint fluxes vanish. Both speeds are negative with magnitude
at least 0.006, hence |Δλ| ≤ G/0.001344.

On a vertical segment from the real line the ratio |PN| at an earlier
point to that at a later point is ≤ 1.75. The regular exponential
cost is exp((2.86+3.04+3·3.76)ρ). For the sine factor the real
argument changes by at most tan(2.86ρ) < 0.07 times the imaginary
increment. Use |sin(a+ib)|² = sin²a+sinh²b and monotonicity of sinh
to bound the ratio by 1.07. The real prefix integral followed by the
vertical integral therefore gives

    Zₑ ≤ (1.75/4)[0.7+0.251/0.112+0.024·2(1+3.2/0.112)] G < 2 G.

Solving the scalar inequality allows 2.3(H₀+0.00288 M₀).
The code checks strict inclusion and adds the trial-to-polynomial
mismatch separately. Thus a small trial residual alone cannot certify
a launch.

## Signed propagation and physical readout

Let P denote the polynomial and fₛₗₒw the six slow profiles of #447
in evolution variables, with both packet entries zero. Compare the
exact solution to

    P + (λ−λ₀) t fₛₗₒw.

This removes the uncertain slow velocity from the initial error. What
remains from the metric velocity is at most 0.0062 U + |Δλ| |u₀|
in each physical row. Keep the 4 in Q and Z, the extra W′/W term
for Z, and both exponential corrections for the velocity packet.
The affine adjustment costs t |Δλ| times the static first-variation
residual of [the slow profiles](../experiments/vortex_strip/slow.hpp).
It is included also in every nonlinear difference.

Use the [#453 nonlinear bound](../experiments/vortex_signed/remainder.hpp)
as a power series B with nonnegative coefficients. Let A bound the
polynomial amplitudes and D the affine adjustment plus unknown error.
The nonlinear difference costs B(A+D)−B(A). This subtraction is
valid coefficient by coefficient. Expand each product and remove
precisely the terms with no error factor, using the same A in both
evaluations. For example the magnetic square is a product of opposite
null fields, and exp(v)−1−v is majorized coefficientwise by v² exp(v)/2.
Subtracting two unrelated upper bounds would be invalid. Use the
lower interval endpoint for the subtrahend. The background and pure
P terms have already been charged in the verified PDE residual.
For s, w and s−w take coefficient sums **after** combining Q,Z,r,
weighted by cosh(0.91 kρ). For the other reference inputs use the
interpolated amplitudes. The reference Z and j gradients are ordinary
spatial derivatives. The extra |W′/W| cost to recover those gradients
from the weighted null pairs is needed on the unknown error only.

Use one #453 history with this load and both characteristic families.
All input bounds hold uniformly along the two boundary lines.
The last diamonds straddle t = 1/2. Extend the linear error equation
with zero forcing after that time. Its signed response then has full
edges, and the same cell inequalities apply since the nonlinear and
residual bounds are needed only up to the cutoff. Causality leaves
the earlier solution unchanged. The top-level replay always recomputes
the samples and sends them with the identical polynomial to the second
stage. Running that stage with an arbitrary text stream proves nothing.

The reported reference error adds back t |Δλ| sup |f_r|. For the
explicit comparator log R₀−0.0061 t f_r, include the initial offset,
the initial trial velocity mismatch including u₀ and λ₀+0.0061, and
the velocity variation times t. Bound the latter variation by twice
the absolute sum of the nonconstant time coefficients of ∂t r over
all spatial modes. At the axis first sum spatial modes with sign.
The constant velocity coefficient less the absolute sum of higher
ones gives a lower bound a on the polynomial rate at all times.
Subtract the rate error for monotonicity. Separately, the log gain
since the corrected launch at time t is at least a t minus the
reference error and the initial position error. Thus growth relative
to launch can remain certified after loss of instantaneous sign.

## Replay and next test

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -m experiments.vortex_trajectory.certificate
python -m pytest -q tests/test_vortex_trajectory.py tests/test_vortex_forcing.py
```

Use the #453 arithmetic assumptions and a C++20 compiler. The full
replay takes several CPU minutes. The proposal can differ with the
numerical libraries. Each replay validates its own proposal, and
the archived scalars are for comparison only. The tests compare
both constraints and all accelerations against the original real
equations on deliberately off-shell data and check the archived
claims. The #454 quadratic test now also scales the reference by
1/4096 and checks both sides of the quadratic limit.

The next test should determine whether the remaining growth is mostly
in the estimated speed error or the transport of the residual. Split
those two linear histories with the **same** nonlinear bootstrap, and
bound the speed by integrating the signed trial Hamiltonian with its
real weight before taking a norm. Test net growth at 1/2 before
attempting longer trajectories. Restarting with independent uniform
error bars would discard the cancellations that helped here.
