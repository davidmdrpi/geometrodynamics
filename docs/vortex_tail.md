# A bound on the discarded radial orders

[Protocol](vortex_tail_protocol.md) · [Rational bounds](../geometrodynamics/bulk/vortex_tail.py) ·
[Equations](../geometrodynamics/bulk/vortex_regularity.py) ·
[Replay](../experiments/closure_ledger/vortex_tail_probe.py) ·
[Results](../experiments/closure_ledger/runs/20261227_vortex_tail_probe/probe.json) ·
[Tests](../tests/test_vortex_tail.py)

**The high orders stay inside a shrinking coefficient bound if they
start there and the axis and first four orders stay in the boxes below.**
For the degree-eight truncation in [#442](vortex_regularity.md) this
limits the instantaneous feedback to **1.013 × 10⁻¹⁸** in weighted
scaled acceleration. Only the ninth position coefficient enters directly.

This is a conditional estimate for the full round equations. It starts
at the inward crossing of 2⁻¹⁹ b. We do not know the infinite initial
tail there. Nor do we have an enclosure of the low trajectory between
crossings or an error bound on its evolution from 3b. The numerical
checks below share the earlier handoffs.

## Variables and hypotheses

Use the #442 clock T proportional to exp(w₀ + 3r₀), normalized at b/16.
A prime denotes T times the conformal time derivative on coefficient
histories. Set

    ρ = 0.001,    y = x²/(ρT),    δ = 1/4000,
    f = (s, w, r, χ, A, G, φ, Π),    bᵢ = (3, 1, 1, 1, 1, 1, 2, 1).

Here s = log N, w = log(W/x), r = log R, A = Aθ/x² and G = g/x.
The weights bᵢ are independent of the throat radius b. For n ≥ 1 take
the yⁿ coefficients of f, T f_t and T² f_tt, each differentiated at
fixed x before expansion. Divide all three electric entries by T.
Call these q, v and F. At n = 0 leave Π₀ unchanged and take vΠ,₀ = Π_t(0).
Write e = 1 for the electric entry and zero otherwise. Then exactly

    D = −T_t = −(v_w,₀ + 3v_r,₀),      T′ = −DT,
    qᵢₙ′ = vᵢₙ − (n−e)D qᵢₙ,
    vᵢₙ′ = Fᵢₙ − (n+1−e)D vᵢₙ.

On the normalized #442 disk x ≤ 3T the new variable satisfies
y ≤ 9T/ρ. We bound coefficients in
the larger y disk. This change in the radius of analyticity is a
substantial hypothesis.

**Coefficient box.** Require, initially for every n ≥ 1,

    |qᵢₙ| ≤ 2 bᵢ δ/n³,      |vᵢₙ| ≤ bᵢ δ/n².                 (1)

Assume (1) continues for n = 1 through 8 for the registered estimate.
The refinement below reduces this to n = 1 through 4. Assume a regular
axis with s₀ = w₀ and the following bounds at each time. H may be any
common number ≥ 1 at that time. Only axis values occur here.

    0 < T ≤ 10⁻¹⁹ H⁻⁹,    D ≥ 0.99,    N ≤ 0.2 H⁻²,
    T/R³ ≤ 15,             T exp(−2w) ≤ 10⁻¹² H⁻²,
    |A|, |G|, |φ| ≤ 100 H,              |Π − h_c φ| ≤ 0.4 H,
    |v_s|, |v_w|, |v_r| ≤ 0.41,         |vχ|, |v_A|, |v_G| ≤ 1,
    |vφ| ≤ 2,             |Π_t| ≤ 0.001.                     (2)

Use κ = 3/16, 4 ≤ m² ≤ 9, 0 ≤ μ ≤ 3, |Q| ≤ 0.009, |h_c| ≤ 0.036,
|Fσ| ≤ 3 for the wound coupling, |Λ| ≤ 1, vacuum amplitude squared
≤ 1 and quartic coefficient between 0 and 10⁷. The probe checks these
parameters. A continuum interpretation requires an actual solution
represented by its regular analytic germ, locally uniformly in time.
The constraints and elementary flatness still have to hold for that
solution. The following coefficient bounds use just its evolution equations.

## Why the high coefficients cannot leave

Represent a majorant by (c,a) if the constant is bounded by c and all
other coefficients by aδ/nᵖ. In products, replace (c,a)(d,b) by

    (cd, cb + da + Kₚ δ ab),    K₂ = 8,    K₃ = 24.

For p = 2, summing [n/(j(n−j))]² over 0 < j < n gives
2 Σ j⁻² + (4/n) Σ j⁻¹ < 8. For p = 3, split at n/2 and use
2·8 Σ j⁻³ < 24. The exponential of a p = 3 series with variation a
and constant exponential bounded by L has cap (L, La/(1−24δa)).
Expand about the constant and bound each reciprocal factorial by one.
All denominators used here are positive. This also bounds sine and
cosine via the complex exponential. A p = 3 cap works at p = 2, with
its variation divided by k if only orders n ≥ k are needed at output.

The following rules specify how the [rational calculation](../geometrodynamics/bulk/vortex_tail.py)
covers the singular-looking terms in the solver.

* At p = 2, y multiplication sends (c,a) to (0,max(c/δ,4a)).
  Write ∂ = 2∂ᵧ. The positions in (1) give ∂qᵢ the cap (4δbᵢ,4bᵢ).
  The operations T² f_x/x and T² f_x g_x become (T/ρ)∂f and
  (T/ρ)y ∂f ∂g. In the Π equation its extra factor T cancels.
  The regular vortex quotient (exp(2s−2w)−1)/y costs (δa,a)
  using the p = 3 exponential variation a. This includes the nonlinear
  term at order n+1 even at a finite cutoff.
* With J = Π − h_c φ, keep the two terms
  T² exp(2s−6r)(4Q² + κJ²) and h_c T² exp(2s−6r)J at p = 3.
  The exponential including T² has cap from L = 9 H⁻⁴ and a = 24.
  J/H has cap (0.4, 2·10⁻¹⁹ + 4·0.036).
  For the vector stress use T² exp(−6r)/m² times
  (vΠ² − (T/ρ)y(∂qΠ)²), with constant prefactor ≤ 225/4.
  Its variation comes from −6r. The electric mass term after division
  is −m² T exp(2s)J.
* For curvature use (T/R)³ = T²(T/R³), so T² exp(2s−2r) ≤ 10⁻²⁴.
  A, G and φ in the caps are divided by H. Each factor is paid for
  by its prefactor in (2). In particular, magnetic and electric gauge
  stresses use T² exp(−2w)(2A+y∂A)² and ρT exp(−2w)y v_A².
  The scalar vortex potential contains ρT y G², the winding contains
  T² exp(2s−2w)G², and each remaining spatial product with one
  growing axis value has at least T/ρ. Thus the code can drop all
  residual negative powers of H.
* Substitute the w and r accelerations in the s source before taking
  absolute values. Its time terms become
  3v_r(v_w+v_r) − (Fσ vχ² + κ vφ²)/2. The first potential above
  enters with sign minus and the vector stress with coefficient κ/4.
  The functions named for the remainders in the code include all
  other metric source terms. No force has been linearized.
* The bare T² f_xx at order n costs at most
  (T/ρ) 2(n+1)(2n+1)·2bᵢδ/(n+1)³ ≤ 8(T/ρ)n bᵢδ/n².
  Handle this term separately because it loses one power of n.

For k = 9, the remaining |Fᵢₙ| divided by bᵢδ/n² is bounded as follows.
Entries are rounded up. The tests compare exact fractions.

| s | w | r | χ | A | G | φ | Π |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 3.191 | 3.759 | 3.737 | 5.649 | 5.649 | 5.649 | 5.853 | 1.653 |

On each position face the inward speed divided by n times the face
radius is at least 0.99(1−1/k)−1/2 = 0.38. On the velocity faces the
corresponding lower bound is 0.99−5.853/k−8·10⁻¹⁶ > 0.339.
Thus there is a strict inward derivative uniformly in truncation order.

**Refinement after registration.** Repeat with k = 5. For the first
six fields keep the extra D in the damping (n+1)D. For φ the axis
part of −(v_w+3v_r)vφ contributes exactly D vφ,ₙ. Cancel it against
that extra D and remove its allowance 1.64 from the scalar cap.
Π has damping nD already. If the resulting eight costs after these
subtractions are cᵢ, the velocity margin is at least
0.99 − max cᵢ/5 − 8·10⁻¹⁶ > 0.058. The position margin is 0.292.
The same test at k = 4 is inconclusive. This is why only four
nonconstant orders need continuous independent bounds.

### Passing to infinitely many orders

Prescribe the continuous lower histories from the solution. Truncate
above M with zero input coefficients there, retaining nonlinear products
before any division by y. The face test gives a first-exit proof for
k through M on every compact time interval satisfying the hypotheses.
For fixed n, derivatives depend only on orders through n+1 and are
uniformly bounded there. Diagonal compactness therefore gives a solution
of the high equations with the original high initial data. Its series
and derivatives converge locally uniformly for |y| < 1.

To identify it with an existing analytic solution one needs uniqueness,
since there need not be a first escaping index in an infinite system.
On a compact time interval take radii 0 < a ≤ u < v ≤ b below both
uniform radii of analyticity. Use the difference norm

    E(u) = Σₙ₌ₖ^∞ (n |Δqₙ| + |Δvₙ|) uⁿ

with sums of component absolute values. The RHS difference in this norm
is ≤ C E(v)/(v−u). Indeed multiplication is bounded in the absolute
series norm, exponentials are Lipschitz on bounded sets there, and
dropping a constant and dividing by y costs at most 1/a. One derivative
of Δq is already paid for. The largest remaining multipliers are
n²Δqₙ₊₁, n²Δqₙ and nΔvₙ, covered by n uⁿ ≤ vⁿ⁺¹/(v−u).
All undifferenced factors and their required derivatives are bounded
on b by analyticity on a larger disk. With equal initial data iterate
the integral inequality j times at evenly spaced radii from a to b.
The bound is sup E(b) times (C Δξ j/(b−a))ʲ/j!, tending to zero for
short enough elapsed harmonic time Δξ. Patch these intervals. This
argument gives uniqueness for analytic germs with the prescribed lower
histories. It does not bound external smooth data invisible to the germ.

## What reaches degree eight?

Hold orders zero through eight fixed and set all higher inputs to zero.
Subtract this acceleration from the full one. The only difference in
the retained equations is at degree eight. Every undifferentiated
product uses at most degree eight. A product y ∂f ∂g also uses at most
degree eight since both differentiated factors began at positive order.
The bare second derivatives, linear radial derivatives, products with
nonzero axis factors, and the vortex quotient give the following
difference. Write m = 9 here only, and use field letters on the right
for the entries of q₉.

    ΔF₈ = (T/ρ) times
      s     2m(2m−1)s − 6m r
      w     2m[(2m+1)w + 3r]
      r     4m²r
      χ     4m²χ
      A     4m(m+1)A + 4m A₀(3r−w)
      G     4m(m+1)G + 2m G₀(w+3r) − 2G₀(s−w)
      φ     4m²φ
      Π     4m²Π

In particular the last term of the G row survives even though s₀ = w₀.
The tests inject each of the eight columns separately into the full
solver with other higher orders and velocities present.

The maximum weighted row sum is bounded by 14760 H from the A row.
Therefore with ξ measured from entry,

    maxᵢ |ΔFᵢ,₈|/bᵢ ≤ (14760/ρ)(2δ/729) T H
                     ≤ 1.013 × 10⁻¹⁸ exp(−0.88 ξ).

Indeed TH ≤ (10⁻¹⁹)^(1/9) T^(8/9) and T ≤ 10⁻¹⁹ exp(−0.99 ξ).
The time integral of this defect is **below 1.152 × 10⁻¹⁸**. An
integrated trajectory error also involves the amplification by the
retained dynamics and the error in their initial values. Neither is
included in this number.

On 0 ≤ x ≤ 3T, y ≤ 9 × 10⁻¹⁶. The omitted field and scaled velocity
series divided by their weights are bounded by

    (2δ/729) y⁹/(1−y) < 3 × 10⁻¹⁴²,
    (δ/81)   y⁹/(1−y) < 1.3 × 10⁻¹⁴¹,

respectively, with the same electric normalization. These are spatial
remainders of the exact series at one time. The much larger figure for
feedback refers to a coefficient in y, before evaluating on this disk.

## Connection to the inward estimate

In the [#437 parameter and entry boxes](vortex_bounds.md) the first
coefficient alone gives T|w_xx|, T|r_xx| ≤ 4δ/ρ = 1 for the full
logarithms, T|φ_xx| ≤ 2 and **T|Π_xx| ≤ T**. Thus T HΠ ≤ T.
The static metric subtractions cost at most 10⁴ T each as in #442.
The support terms cost at most 7·10⁻¹²·100² + 2·10⁻¹⁹·100² by (2).
With α/c < 28 and α h_c/c = √κ in #437, this gives T L < 16.
This route supplies both spatial estimates directly under stronger
regularity hypotheses than the characteristic argument.

There is an important logical limitation. Already (2) forces
−v_r ≥ (0.99−0.41)/3. Using this as an independent proof of continued
contraction would be circular. The useful result is that a future
simultaneous continuation argument can treat orders five and above
by the face test. It must still establish the entry tail and close the
axis and four low orders without presupposing the desired motion.

## Numerical checks

The protocol was committed locally after inspecting #442 and before
the degree-ten and degree-twelve extensions. These runs start from
the original 3b slices. All six registered runs pass at the four inward
crossings from 2⁻¹⁹ b through 2⁻²² b, using H = 1 pointwise.
Occupancy means the largest absolute coefficient divided by its
individual ceiling in (1). Relative changes use the finer run as
denominator. Values below are rounded up.

| Maximum or comparison | Phase 0 | Phase π/2 |
| --- | ---: | ---: |
| Occupancy of orders 1–8 | 0.299 | 0.359 |
| Occupancy of orders 9–12 | 2.56 × 10⁻³¹ | 1.29 × 10⁻³⁰ |
| Weighted degree-eight forcing from order nine | 1.68 × 10⁻⁵² | 1.06 × 10⁻⁵⁰ |
| Relative change in peak ninth occupancy, degree 10 to 12 | 4.62 × 10⁻⁸ | 5.72 × 10⁻⁸ |
| Relative change in peak tail occupancy, step 0.05 to 0.025 | 1.77 × 10⁻⁸ | 2.94 × 10⁻⁹ |
| Extra basis check, relative change in peak tail occupancy | 1.45 × 10⁻¹⁰ | 3.38 × 10⁻¹⁰ |

**Precision limit.** At the late crossings every sampled order above
eight in the integration basis lies below the absolute tolerance 10⁻⁵⁰.
Both degree-twelve electric entries rounded to zero at the final
phase-zero crossing for both step caps. After observing this, we
repeated the finer degree-twelve run for both phases with coefficients
multiplied by 64^(2n) throughout integration. This changes the basis from
z = x²/(9U²) to z/64², with U the integration clock before normalization.
The fit and data are unchanged. The two formerly zero entries in the
normalized y basis were about −1.14 × 10⁻⁷⁰ and −1.35 × 10⁻⁶⁹.
Even the enlarged raw coefficients lie below tolerance. These checks
test consistency only. The rational bound uses none of these values.

[The continuation argument](vortex_continuation.md) closes the low
orders and constructs constrained data at this crossing. Establishing
entry from the original launches remains open.

## Reproduction

From the repository root, using the committed handoffs,

```bash
OPENBLAS_NUM_THREADS=1 python -m experiments.closure_ledger.vortex_tail_probe --out /tmp/vortex-tail
python -m pytest -q tests/test_vortex_{tail,regularity,bounds,characteristic}.py
python scripts/check_probe_verdicts.py --only vortex_tail_probe vortex_regularity_probe
```
