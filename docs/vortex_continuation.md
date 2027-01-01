# A contracting analytic solution at each of two late vortex states

[Protocol](vortex_continuation_protocol.md) · [Exact inequalities](../geometrodynamics/bulk/vortex_continuation.py) ·
[Construction](../experiments/closure_ledger/vortex_continuation_probe.py) ·
[Decimal data and results](../experiments/closure_ledger/runs/20261227_vortex_continuation_probe/probe.json) ·
[Tests and constraint identities](../tests/test_vortex_continuation.py)

**For two newly constructed local data sets the round equations admit
an analytic radial solution all the way to zero axis radius in finite
proper time.** Both constraints hold. Neither radius rate reverses
after entry. The result uses only data at the initial slice. In
particular, no assumption about the subsequent contraction rate or
the histories of the first four coefficients is needed.

The centres are the fine [#442](vortex_regularity.md) series at the
inward crossing of R = 2⁻¹⁹ b. We keep four nonconstant orders,
round the free data, and solve the two constraints on an entire disk
by correcting two velocities. The infinite corrections are bounded
below. These are new local solutions. The calculation does **not**
prove that the earlier closed-space launches reach these data, or
even the entry class. The distinction matters because the original
handoff is a finite fit. No conclusion about nonspherical perturbations
or the global causal structure follows.

| Quantity | Centre from phase 0 | Centre from phase π/2 |
| --- | ---: | ---: |
| Upper bound on lapse velocity correction | 1.20 × 10⁻¹⁰ | 1.20 × 10⁻¹⁰ |
| Upper bound on sigma velocity correction | 1.59 × 10⁻⁹ | 1.40 × 10⁻⁹ |
| Upper bound on drift of either log radius velocity | 4.92 × 10⁻⁷ | 0.00288 |
| Limiting delay σ in the #442 coordinates | 0.181655 to 0.181664 | 0.1681 to 0.1985 |
| Pole distance of the limiting rate in x²/T | 9.9304 to 9.9309 | 7.700 to 9.009 |

The first two rows use the sum of absolute coefficients weighted by
4ⁿ. The last two rows are an extension motivated by the
[#442 review](https://github.com/davidmdrpi/geometrodynamics/pull/442#discussion_r5069663361).
The pole is a property of the limiting formula. We prove convergence
of the evolution on |y| < 1 only.

[A later deduction](vortex_tip.md) gives the limiting fourth-power
curvature coefficient and the frequency shift of a late radial ray
at its first marginally trapped orbit for these two entries.

## 1. An initial-data criterion

Use the full [round equations](../geometrodynamics/bulk/vortex_regularity.py)
and the [#443 normalization](vortex_tail.md). In brief,

    f = (s,w,r,χ,A,G,φ,Π) = (log N,log(W/x),log R,χ,Aθ/x²,g/x,φ,Π)
    ρ = 0.001,    y = x²/(ρT),    d/dξ = T d/dt on histories
    L = v_w + 3v_r,    D = −L₀,    T′ = −DT,    T ∝ exp(w₀+3r₀).

Use q and v for the coefficients of f and T f_t, with f_t taken at
fixed x. Divide the nonconstant Π coefficients and **all** electric
velocity coefficients by T. Thus qΠ,₀ = Π(0) and vΠ,₀ = Π_t(0).
Set J = Π − hφ, U = (TN/R³)² on axis, and

    B = 10⁻⁶ (600,100,100,180,80,80,350,200),   l = 0.00022.

Keep the parameter bounds of #443 with |h| ≤ 0.024 and 4Q² ≤ 0.00029.
At entry require regularity, elementary flatness, the constraints, and
the following bounds. Unindexed values in the first group are on axis.

    0 < T ≤ 10⁻¹⁹,   0 < N ≤ 0.2,   0 < T/R³ ≤ 15,   T/N² ≤ 10⁻¹²
    (U, |J|) ≤ (0.00015, 0.14) or (7, 0.002) componentwise
    0.245 ≤ −v_w, −v_r ≤ 0.365,   D ≥ 1.10
    |A|, |G|, |φ| ≤ 7,   |vχ| ≤ 0.75,   |vφ| ≤ 1.34
    |v_A| ≤ 0.03,   |v_G| ≤ 0.01,   |vΠ| ≤ 10⁻¹¹

    |qᵢₙ| < Bᵢ/n³,   |vᵢₙ| < Bᵢ/n²  (n ≥ 1)
    |vΠ,ₙ| < 10⁻¹⁰/n²,   |Lₙ| < l/n²  (n ≥ 1)
    |qΠ,₁| ≤ 0.0001,   |L₁| ≤ 0.00016.

Both the analytic entry data and the velocity data are represented
by their series. The electric normalization is essential here.

## 2. Simultaneous continuation

For a first exit, allow −v_w and −v_r between 0.24 and 0.37, D ≥ 1.05,
and axis bounds (0.76, 0.04, 0.02, 1.4) for the absolute velocities
of (χ,A,G,φ). Allow the nonconstant coefficient ceilings above and
replace the two special order-one bounds by their general ceilings.
For all electric velocities, including the constant, allow
10⁻¹⁰ exp(−ξ/4)/max(1,n²). We prove strict improvements at every
possible exit. The starting rates are the only sign inputs.

Write H = exp(0.08ξ). The temporary bounds give

    T ≤ 10⁻¹⁹ exp(−1.05ξ),   T/R³ ≤ 15 exp(−0.24ξ),
    T/N² ≤ 10⁻¹² exp(−0.31ξ),   |A|, |G|, |φ| ≤ 100 H,
    U ≤ U⋆ exp(−0.96ξ),    |J| ≤ |J⋆| + 0.034 ξ.

Indeed (log U)′ = 4v_w on the axis. Also J′ = T vΠ − h vφ.
A star denotes entry. The velocity equations for w,r,χ,G,φ have the
common product −L vᵢ. Their other large terms in this order are

    −P/2,    P/2,    0,    0,    S,
    P = T² exp(2s−6r)(4Q² + κJ²),   S = h T² exp(2s−6r)J.

Here P and S are series. For the lapse the time polynomial is
3v_r(v_w+v_r) − (F vχ²+κ vφ²)/2 and the large potential is −P.
For A and Π the time terms are +(v_w−3v_r)v_A and −(v_w−3v_r)vΠ.
At n = 0 impose s₀ = w₀ and v_s,₀ = v_w,₀ as in #442.

### Bounds on the sources

The remaining accelerations, before the clock damping, are at most

    ε (n+1) exp(−ξ/4)/max(1,n²),     ε = 10⁻¹².                 (1)

Here are details for checking the conservative arithmetic in
`small_terms`. Use the norm max(|a₀|, sup n²|aₙ|). Products cost at
most 10 by the convolution bound of #443. Multiplication by y costs
at most 4. Each ∂ = 2∂ᵧ of a position has norm ≤ d = 2 max Bᵢ.
The volume derivative costs 4d. A normalized exponential of a position
combination of variation z in the n³ norm has variation ≤ z/(1−24z).
All normalized exponentials and unit phase factors here have norm ≤ 1.
The dropped winding quotient uses z ≤ 4 max Bᵢ. A bare second derivative
costs at most 4(T/ρ)(n+1) max Bᵢ/max(1,n²).

After extracting exp(−ξ/4), use 201H and 101H for 2A+y∂A and
G+y∂G before applying their decaying prefactors. For the electric
gauge energy use ρT/N² ≤ 10⁻¹⁵ exp(−0.31ξ). For the massive vector
use (T/R³)²/m² times vΠ² and (T/ρ)y(∂qΠ)². The curvature factor
(TN/R)² is below 10⁻²⁴ exp(−ξ/4) by (T/R)³ = T²(T/R³).
The remaining lapse and mass terms have at least one T and at most
two uncompensated factors H, with |J| ≤ H. The code adds the
individual norms, including the terms substituted into the lapse.
The largest total before rounding to ε is below 4 × 10⁻¹⁵.

For P and S retain the n³ variation. The exponent variation is
z = 2B_s + 6B_r, giving e = z/(1−24z), and the J variation costs
f = 0.024 Bφ + 10⁻¹⁹ BΠ. For the axis envelopes U and j = |J⋆| + 0.034ξ
put p = U(0.00029 + κj²), a = 0.024 U j. Then

    n³|Pₙ| ≤ e p + (1+24e) κ U (2jf+24f²)
    n³|Sₙ| ≤ e a + (1+24e) 0.024 U f.

For the supremum replace exp(−cξ) times 1, ξ, ξ² by 1, 1/(2c), 1/c²,
respectively, c = 0.96. For integrals use 1/c, 1/c², 2/c³.
The routine `potentials` evaluates both. Across both cases the integrals
of p and a are below 0.00575 and 0.00655. The integral of the first
variation bound is below 0.000012. The pointwise variations of P and
S are each below 0.000008.

### Closing the axis and the neutral coefficients

For ordinary velocities subtract (n+1)D vᵢₙ from the acceleration.
For Π subtract nD vΠ,ₙ. On the axis the common time product cancels
the ordinary clock damping. Thus w and r rates change by at most
∫p/2 + 4ε < 0.004, D changes by less than 0.016, and the scalar
rate changes by at most ∫a + 4ε. The χ and G changes cost 4ε each.
The A velocity has damping −2v_w ≥ 0.48. The electric velocity has
damping v_w−3v_r ≥ 0.35, enough for the decaying ceiling by (1).

**The first volume coefficient is neutral.** Add the w equation to
three times the r equation. For n ≥ 1 the result is

    Lₙ′ = −(n−1)D Lₙ − Σ₀<ⱼ<ₙ Lⱼ Lₙ₋ⱼ + Pₙ + Eₙ,

where E costs four copies of (1). Therefore |L₁| stays below
0.00016 + 0.000012 + 32ε, strictly inside l. For n ≥ 2 multiply
by n². The inner sum costs 8l². Together with the potential and
4ε(n+1) this is less than (n−1)D l. This cancellation controls the
common time product in every other equation.

The first electric position is also neutral. Its derivative is
vΠ,₁, whose integral costs at most 4 × 10⁻¹⁰. At n ≥ 2 electric
position damping is (n−1)D. Ordinary positions have damping nD.
Both dominate their velocity inputs. For electric velocities of
positive order the coefficient variation of v_w−3v_r costs 0.0004.
After multiplying by n² exp(ξ/4), the extra product costs at most
9·0.0004·10⁻¹⁰ against damping (nD+0.35−0.25)·10⁻¹⁰.

For the remaining velocity faces, multiply by n². In the common
product the constant part of L cancels one D, leaving damping nD.
The cost is |vᵢ,₀|l + 8Bᵢl plus the potential and (1). For A use
0.0004 in place of l and damping nD+0.48. For the lapse the cost
from the time polynomial is bounded by

    3[0.37·0.0004 + 8 B_r(B_w+B_r)]
    + (3/2)[2·0.76 Bχ + 8 Bχ²] + (κ/2)[2·1.4 Bφ + 8 Bφ²].

Its damping is (n+1)D. All comparisons have their worst ratio at
n = 1, or n = 2 for the higher volume and electric position faces.
The [rational margins](../geometrodynamics/bulk/vortex_continuation.py)
are strictly positive, including the metric and scalar velocity
slacks of more than 0.000019 and 0.000051, respectively. This proves
the simultaneous bound, without assuming future low histories.

## 3. From coefficients to a solution

Cut off above any M ≥ 4, evaluating products before dividing by y
as in #443. Use the w acceleration for s₀. The bounds above apply
uniformly to this ordinary differential system. On any bounded ξ
interval T, N and R have positive lower bounds from the velocity
bounds. Hence every finite system continues. For each fixed n its
time derivative uses orders through n+1 only and is uniformly bounded
on this interval. Diagonal compactness gives an infinite solution on
every finite interval with the prescribed initial coefficients.
The series and their required derivatives converge locally uniformly
in |y| < 1, so the limit solves the radial equations with the stated
axis prescription. This construction does not assume analytic
continuation of a pre-existing solution. The uniqueness estimate
of [#443](vortex_tail.md#passing-to-infinitely-many-orders) applies
with the constant coefficients and T added to the norm on compact
intervals. The additional axis operations are evaluation and extraction
of the first coefficient, bounded at any fixed positive inner radius.

**Constraint propagation.** Use unscaled Hamiltonian C and momentum M
in (t,x), and V = WR³. For x > 0 the absolute equations imply

    (VC)_t = (VM)_x,     (VM)_t = (VC)_x.

The symbolic test differentiates the full constraints and substitutes
all eight accelerations. There is a subtlety here. The construction
replaces the constant lapse acceleration, even before knowing C = 0.
At x = 0 the raw lapse acceleration minus the circle acceleration
equals C(t,0), by substitution and elementary flatness. So the
constructed s_tt differs from the raw equation by −C(t,0) at every
x. This adds −C(t,0)V_t and −C(t,0)V_x to the two right sides,
respectively. These terms follow directly from the s_t coefficients
in C and M. The constraints contain no s_tx.

To see uniqueness, extend by axis parity and differentiate the two
transport equations for V(C±M) once in x. Their source is a bounded
multiple of C(t,0) on compact subintervals. Since V_x(t,0) > 0,
C(t,0) = (VC)_x(t,0)/V_x(t,0). On a shrinking characteristic diamond
the supremum of the two differentiated quantities is therefore bounded
by a constant times its time integral from zero initial values. It
vanishes. Both products vanish at the axis. Analyticity in x extends
the identities across each disk, and overlapping diamonds continue
the argument. Thus both constraints and the original lapse equation
hold in the limit. Finite cutoffs need not preserve the constraints.

**Physical consequence.** Along the axis, N ≤ N⋆ exp(−0.24ξ),
R ≤ R⋆ exp(−0.24ξ), and T ≤ T⋆ exp(−1.05ξ). The remaining tip
proper time is at most N⋆T⋆/1.29. The regular domain contains the
past light cone of the limiting axis point since the remaining
coordinate time is at most T/1.05, much less than √(ρT).
The [axis curvature inequality](vortex_opening.md) gives
K_tip ≥ 12[1+(dR/dτ)²]²/R⁴. Thus curvature diverges in finite
proper time. This is a local result for the round model.

## 4. Constructing the initial analytic tail

We now supply data satisfying the infinite entry requirements, including
the constraints. Numerical evolution selects centres only. The decimal
strings in the [archive](../experiments/closure_ledger/runs/20261227_vortex_continuation_probe/probe.json)
define exact rational data. Replaying the floating calculation on
another platform can choose slightly different centres. The tests
verify the archived strings independently.

Start with the two fine degree-eight, step-0.05 fits from 3b. At
the nineteenth halving use the clock normalized at b/16 and convert
to y. Keep degrees zero through four and round to 14 significant
digits. The first three position constants encode N, W/x and R
before taking logs, with R = 0.1/2¹⁹ exactly. For the centre set the
higher coefficients to zero. Use Q² = 0.00007, κ = 3/16 and allow
F and h to differ by at most 10⁻¹² from 2.976083726075489 and
0.023664319132398467 respectively. This includes h = 2√2 Q for
positive Q. Other parameters use the ranges in section 1.

Use the norm ||f|| = Σ |fₙ|4ⁿ, a complete algebra with product
constant one. Set Z = w+3r and d = x∂ₓ = 2y∂ᵧ. Let C₀ and M₀ here
denote the **whole** centre residuals T²C and xTM. Use hₛ and k for
corrections to v_s and vχ, keeping all other profiles fixed. The
exact constraint equations become

    hₛ = (−M₀ + F(dχ)k)/(1+dZ)
    k  = (C₀ + L hₛ − F k²/2)/(F vχ).

The momentum constant vanishes, so hₛ(0) = 0. The centre checks
give ||dZ|| ≤ 0.01, ||dχ|| ≤ 0.001, ||L|| ≤ 1.4 and
F(vχ,₀−||vχ−vχ,₀||) ≥ 2. Both inverses thus converge by geometric
series. Substitute the first equation in the second. On ||k|| ≤ 10⁻⁸,
the Lipschitz bound is

    [||L||·3||dχ||/(1−||dZ||)+3·10⁻⁸]/2 < 0.0011

for the two actual centres. The image bounds are the first rows
of the table. The contraction gives exact analytic corrections of
all orders. Each nth correction is at most its norm divided by 4ⁿ.
The certificate checks every entry inequality through n = 5, using
the full correction bound. Beyond that, n²/4ⁿ decreases and the free
polynomials have ended. This proves the initial tail without
extrapolating a fitted coefficient ratio.

As a separate floating-point check, the tests iterate the map in
the unabridged #442 equations through degree twelve. Both corrected
residuals in the weighted norm are below 10⁻¹⁴ in those coefficients.
The analytic bound uses the rational construction above.

### Checking the residuals

The code convolves finite rational polynomials without dropping any
product coefficient. It keeps the following parts of the residuals,

    C_main = v_s L + 3v_r(v_r+v_w) − (P + F vχ² + κ vφ²)/2
    M_main = v_s−v_w − dL + (ds)L + (dZ)v_s − (dw)v_w
             − 3(dr)v_r − F(dχ)vχ − κ(dφ)vφ.

Here P uses U times the degree-four Taylor polynomial of the
exponential in z = 2(s−s₀)−6(r−r₀), and the full electric square.
Each main residual norm is increased by 10⁻¹⁰. The following bounds
justify that allowance.

* ||z|| ≤ 0.01 gives exponential error ≤ 0.01⁵/[120(1−0.01)] < 10⁻¹².
  With U ≤ 7 and ||J|| ≤ 0.15 at the centre, this costs below 10⁻¹²
  in C. The h uncertainty changes J by less than 8·10⁻¹² and P/2 by
  less than 2·10⁻¹². The F uncertainty in either main residual costs
  less than 10⁻¹².
* The checked degree-four position bounds give variation norm below
  0.006, ||dq|| < 0.013 and ||d²q|| < 0.07 for each normalized
  position. The operators T²∂ₓₓ, T²∂ₓ/x and T²∂ₓf ∂ₓg use
  (T/ρ)/y times d²−d, d and (df)(dg) respectively. Dropping y
  costs 1/4 on a series with zero constant. Thus all ordinary spatial
  terms together cost less than 10⁻¹⁴. The inverse radius term in
  the electric energy uses (T/R³)² exp(−6(r−r₀))/m² with norm
  below 60 and the same scaled derivatives of qΠ. The electric
  velocity norm is below 2·10⁻⁹. Its energy and the electric
  gradient cost less than 10⁻¹⁴ combined.
* In M the certificate checks ||vΠ|| ≤ 10⁻¹¹ and ||dqΠ|| ≤ 0.001
  at the centres. Thus the electric term costs at most
  κ·60·0.001·10⁻¹¹ < 2·10⁻¹³.
* Gauge factors are at most 2·10⁻³¹ for the magnetic square
  and 2·10⁻¹⁵ before multiplication by y for the electric terms.
  With ||A||, ||G|| < 8, ||v_A||, ||v_G|| < 0.05 the gauge and
  vortex contributions in either constraint are below 10⁻¹³.
  Curvature and sigma use (TN/R)² ≤ 10⁻²⁴, with unit phase
  exponential norm below 2. Vacuum and scalar mass carry T².
  All three groups together cost less than 10⁻¹⁸.

### Why the original launches are still open

Even constraints and exact knowledge of the first four orders cannot
determine the tail. For instance, add 10⁻⁵ y⁵ to v_G at either centre.
This violates the fifth velocity ceiling. It enters the constraints
only from order six through the kinetic term and momentum term, each
carrying ρT y. The added norm is 0.01024, so the same constraint map
still contracts with the 0.05 velocity allowance. Its corrections
through degree four are unchanged. On x ≤ 3T the change is below
10⁻⁸⁰. This example violates a sufficient bound. It makes no prediction
of a bounce.

The [earlier-entry suggestion](https://github.com/davidmdrpi/geometrodynamics/pull/443#discussion_r5069817137)
is a useful route to the missing connection. Its sampled boxes from
b/2 are not interval enclosures. This proof starts after reversal and
uses the sign of v_w there. Extending it backwards by assuming that
same sign through the reversal would be invalid.

## 5. Why a common delay appears

This last deduction goes beyond the protocol. All axis rates have
limits by the integrable sources and the damping of v_A and vΠ.
Write D∞ for the limiting contraction and λ for the limit of L₁,
which exists by its integrable equation. With a = λ/D∞,

    Lₙ → −D∞ (−a)ⁿ,     vᵢₙ → vᵢ,∞ (−a)ⁿ,
    qᵢₙ → vᵢ,∞ (−a)ⁿ/(n D∞)     (n ≥ 1, ordinary fields).

Here vᵢ,∞ denotes the limiting axis rate. To prove the first formula
use induction in the volume equation. For n ≥ 2 the inner sum tends to
(n−1)D∞²(−a)ⁿ and the damping tends to (n−1)D∞. A linear equation
with positive limiting damping and convergent input tends to the ratio
of those limits, by variation of constants. For the common time
product the n remaining terms after cancellation give nD∞ vᵢ,∞(−a)ⁿ.
The gauge velocities tend to zero by the same induction. In the lapse
equation the limiting time polynomial at order zero equals D∞ v_w,∞
by the axis constraint. Its order n gains the factor (n+1)(−a)ⁿ,
cancelling the corresponding damping. Ordinary positions then follow
from their velocity equations. The scaled electric slope can have a
separate finite limit and its higher positions decay.

The uniform bounds permit summation on compact subsets of |y| < 1.
The ordinary rate profiles therefore tend to vᵢ,∞/(1+a y) and the
position differences to −(vᵢ,∞/D∞) log(1+a y). At the axis this gives
the delay σ = 2λ/(ρD∞²) in T f_xx + σ T f_t → 0. For the bounds
in the table, |D∞−D⋆| ≤ ∫p + 16ε and |λ−L₁⋆| ≤ ∫n³|Pₙ|_bound + 32ε.
Both lower limits are positive. The distance to the pole of the
limiting nonzero rate as a function of x²/T is ρD∞/λ.
This derives the leading delay in the fixed gauge. It does not
make the delay a coordinate-independent observable.

## Reproduction

The tests consume the archived exact decimals. The probe also
regenerates the two centres from the #442 handoff slices.

```bash
python -m pytest -q tests/test_vortex_continuation.py
OPENBLAS_NUM_THREADS=1 python -m experiments.closure_ledger.vortex_continuation_probe --out /tmp/continuation
python scripts/check_probe_verdicts.py --only vortex_continuation_probe
```
