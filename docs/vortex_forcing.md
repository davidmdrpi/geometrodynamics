# Signed quadratic forcing of the constrained launches

**Resolving the quadratic source in space roughly halves the phase π/2
nonlinear error allowance at t = 1/4 on both registered meshes.** The
axis log rate stays positive through 1/16 for both launches. The
registered comparisons still miss 5/16. With twice the response
window both meshes reach 0.3 and the fine mesh reaches 5/16.
The inward b/2 crossings near t = 38 remain numerical.

[Protocol](vortex_forcing_protocol.md) · [Previous signed transport](vortex_signed.md) ·
[Source](../experiments/vortex_forcing/quadratic.hpp) ·
[Particular solution](../experiments/vortex_forcing/particular.hpp) ·
[Verifier](../experiments/vortex_forcing/verify.cpp) ·
[Archive](../experiments/vortex_forcing/bounds.json) ·
[Tests](../tests/test_vortex_forcing.py)

## Matched results

Both arms use the original #447 launch, the strip of half-width 3/128,
the signed two-direction operator and averaged position copies. In the
uniform arm the entire nonlinear source is bounded in modulus as in
#453. In the resolved arm the part quadratic in the known predictor
drives a signed particular solution. The new cost includes the defect
of that solution and all other nonlinear terms.

| Mesh / steps in window | Phase | Linear | Uniform nonlinear | Resolved nonlinear | Resolved explicit log R error |
|---|---:|---:|---:|---:|---:|
| 1024 / 80 | 0 | 0.006392 | 0.006183 | 0.004046 | 0.010462 |
| 1024 / 80 | π/2 | 0.006499 | 0.014823 | 0.007720 | 0.014244 |
| 1536 / 120 | 0 | 0.003735 | 0.002787 | 0.001639 | 0.005398 |
| 1536 / 120 | π/2 | 0.003799 | 0.006987 | 0.003474 | 0.007297 |

All entries bound errors through 1/4. The two budgets use the actual
constrained speed. The explicit comparison also pays for the speed
interval relative to −0.0061. These are upper bounds. A reduction
measures the improvement of the estimate, with no inference about the
size of physical backreaction. At 1/16 the smaller resolved lower
bounds on the axis log rate across the meshes exceed 0.000298 and
0.000219 respectively. The next rate check at 1/8 loses the sign.

The uniform comparison isolates a change suggested in the
[#453 review](https://github.com/davidmdrpi/geometrodynamics/pull/453#pullrequestreview-6540832086).
The original #453 phase π/2 log radius bound on 1536 cells was 0.01360.
Averaging alone gives 0.01081. Resolving the quadratic source then
gives 0.007297. The reduction from averaging thus matters separately.

## Longer windows and the first missed checkpoint

These comparisons double the number of steps before a response restart
on each mesh, keeping every other setting fixed. The window lengths
were suggested in review. The registered times include 5/16, 3/8 and
1/2. The times 1/15, 9/32 and 0.3 were added after seeing coverage.

| Mesh / window | Phase | Uniform through¹ | Resolved through¹ | Resolved log R error through 0.3 | Through 5/16 |
|---|---:|---:|---:|---:|---:|
| 1024 / 80 | 0 | 0.28173 | 0.28685 | — | — |
| 1024 / 80 | π/2 | 0.27319 | 0.28173 | — | — |
| 1536 / 120 | 0 | 0.30507 | 0.30962 | 0.03962 | — |
| 1536 / 120 | π/2 | 0.29368 | 0.30393 | 0.07671 | — |
| 1024 / 160 | 0 | 0.30393 | 0.31076 | 0.02750 | — |
| 1024 / 160 | π/2 | 0.29027 | 0.30051 | 0.07241 | — |
| 1536 / 240 | 0 | 0.33580 | 0.34263 | 0.00888 | 0.01374 |
| 1536 / 240 | π/2 | 0.31759 | 0.33011 | 0.01834 | 0.03180 |

¹ Last covered time rounded down. The next diamond fails the strict
box iteration for the final resolved phase-0 mesh. All other stops
reach the range limit of the interval exponential. Neither condition
identifies a physical event.

Both arms on the fine long-window run cover 5/16. The gain from
signed forcing there is a tighter bound, from 0.01907 to 0.01374
for phase 0 and from 0.06707 to 0.03180 for phase π/2. The resolved
position and rate tails from order ten on |x| ≤ 3/1024 are below
1.15 × 10⁻⁹ and 6.93 × 10⁻⁸ for both phases. These estimates exclude
halving by 5/16 since the explicit predictor grows on axis and the
log errors are below log 2. No run reaches 3/8 or 1/2.

At the additional early checks both resolved meshes with either
window give positive axis log rate through 1/15 (above 0.000014).
The original windows give log R errors below 0.084 through 9/32.

## What is propagated

Retain the notation Y = P + U + V of [#453](vortex_signed.md).
On each displaced line the exact solution has identical position
copies. Feed their average into the eight reaction rows of L, leaving
the seven position transport rows unchanged. This gives the same
physical solution by uniqueness. A difference between copies can
no longer enter the large potential-curvature term in the vortex
reaction. Both arms use this same extension, including for U.

Write G₂ for the homogeneous quadratic part of G at the static
reference and S = G₂(P). Construct a piecewise affine array A,
starting at zero, to approximate the particular solution driven by S.
The signed equation for the residual V − A is

    D(V − A) = L(V − A) + [G(P + U + V) − S] + [L A + S − D A].

Only the last two brackets need new bounds. In particular the
constraint correction at launch remains in U. The signed operator,
powers on arbitrary incoming profiles and arithmetic padding of
#453 apply unchanged to both U and V − A. At each cell add |A| to
the latter box before evaluating nonlinear products, and again when
reporting the cumulative bound on V. Only the two error histories
enter the path sums. Use the #452 analytic matching argument for the
total physical solution, never for the piecewise array.

### Computing S on a whole diamond

In the first six fields of the predictor the perturbations are linear
in time with coefficient λ times the slow profile. The two packet
positions are constant in phase 0 and linear in phase π/2. Hence S is
a polynomial of degree at most two in time. Its coefficients use the
full spatial rectangles from the #453 conformal charts, with
−0.0062 ≤ λ ≤ −0.006. For a slow Maxwell profile z and a slow vortex
profile f in the regular variables, use

    e = λ W z,     m = λ t (2W′z + Wz′),     j = λ t W f.

Retain the signs of time and space derivatives in the null products.
For example the magnetic term at degree two is
2B²w² − 4Bwm + m² − e². The quadratic winding contribution is
Ω[2g²(s−w)² + 4g(s−w)j + j²]. The packet contributes both derivatives
and the square of Π − hφ. The code evaluates the resulting eight
polynomials over the whole cell time interval, with opposite lines
related by conjugation.

The test extracts the second-order coefficient independently by
scaling the predictor in the original second-order equations by
twelve roots of unity, then projecting onto the second harmonic.
This floating-point check covers both phases, four sites and three
times. It is a diagnostic. The proof uses the polynomial formulas
and interval enclosures.

### What can be subtracted

A bound on a difference generally cannot be obtained by subtracting
two upper bounds. Here the full majorant is an explicit sum with
nonnegative Taylor coefficients. Introduce a formal multiplier ε
on P and retain a separate nonnegative variable for every error.
In that sum delete precisely the terms of degree two in ε with no
error factors. All surviving terms still majorize their corresponding
products in G(P + U + V) − S. For opposite null products expand both
factors first so the mixed terms are included.

For example the magnetic majorant in #453 is

    B² rem(2w) + 2B m₀ growth(2w) + exp(2w) m₀²,

where the letters now denote nonnegative allowances and m₀ bounds
the Maxwell pair. Its degree-two predictor terms are
2B²wₚ² + 4B wₚ mₚ + mₚ². The function `pure` extracts the analogous
terms from every row using exactly the same constants and upper time.
Subtract the **lower endpoint** of this expression from the upper
endpoint of the full evaluation. This operation only removes terms
from the majorant. The signed polynomial S itself was computed
separately. The initial half diamonds retain the full majorant with
A = 0.

### Bounding the particular solution defect

In scaled diamond coordinates let a and b be the incoming and
proposed outgoing constant values of each row. Between the two
edges interpolate in that row's characteristic direction. A is
continuous in its own transport direction across the shared edges.
Jumps transverse to that direction are allowed. In the integral
equations the traces are sufficient almost everywhere, and the final
estimate extends to the continuous physical solution by continuity.

Write δ for the step, M for the signed center of δL, and Δ for its
componentwise deviation over the cell. Form a midpoint proposal and
treat the stored outgoing binary64 numbers as arbitrary candidates.
Set d = b − a, μ = (a+b)/2 and H = max(|a|,|b|) componentwise.
A bound on the scaled defect throughout the diamond is

    |M μ + δ S − d| + Δ H + |M| |d|/2.

Indeed each row stays within |d|/2 of its midpoint even when rows
interpolate in different directions. Evaluate the first term as a
complex rectangle before taking its norm. The other terms include
all variations of the reaction and the particular solution. The
checker limits H below 10³⁰. At most thirty discarded matrix radii
of size at most 10⁻¹⁰⁰ per row cost less than the 10⁻⁶⁵ padding.
The actual traces, including reflections, enter the next cell.
No accuracy assumption on the midpoint update is needed.

## Where the linear allowance comes from

An exploratory [separate linear calculation](../experiments/vortex_forcing/budget.cpp)
with 1024 cells and an 80-step window switches off one of the two inputs
to U at a time. It keeps the same operator, arithmetic and cell checks.
The [linear archive](../experiments/vortex_forcing/budget.json) reports
bounds for log R and its rate. Each run constructs its own strict boxes,
so no exact additivity of the rounded allowances is assumed.

| Linear input only | Phase | Through 1/8 | Through 1/4 | Through 1/2 |
|---|---:|---:|---:|---:|
| Initial discrepancy | 0 | 0.000161 | 0.006390 | 7.462 |
| Initial discrepancy | π/2 | 0.000164 | 0.006498 | 7.586 |
| Affine and static residuals | 0 | 3.23 × 10⁻⁸ | 1.362 × 10⁻⁶ | 0.001643 |
| Affine and static residuals | π/2 | 3.23 × 10⁻⁸ | 1.362 × 10⁻⁶ | 0.001643 |

At 1/4 the initial discrepancy allowance is over 4,500 times the
residual allowance in both cases. This ratio compares **upper
estimates** at one mesh and window. The initial discrepancy includes
the actual constraint correction and the cost of discarding its
profile. There is no observed physical amplification factor here.
The 1/2 column concerns an auxiliary linear system only.

The next test should carry an approximate signed constrained launch
on the displaced lines, including the common displacement, its
gradient and the velocity correction. Use the constraint contraction
to bound the distance to that profile. Then propagate only that
distance as uncertain launch data, paying for all subsequent nonlinear
terms and the defect of the signed comparison. Comparing at the
same windows would distinguish that gain from longer path summation.
Any later change of strip width or switch to the incoming neck chart
still needs its own matching estimates.

## Review checks on the grid solver

The [#450 review](https://github.com/davidmdrpi/geometrodynamics/pull/450)
identified a separate error in the optional grid projection. The
iteration now uses the same background energy correction as the
energy diagnostic when rescaling the support velocities. The initial
normalization uses the kinetic part alone. For the 96-node Fourier
control the scaled Hamiltonian residual drops from 1.27 × 10⁻¹² to
5.74 × 10⁻¹⁹ or less in the local run. Both 96 and 128 nodes are
tested. A request to omit a constraint source while supplying the
alternative mode launch now raises an error. The continuum calculations
use the #447 Fourier data directly and never call this grid projection.

## Replay

Use the C++20 and binary64 assumptions of #453. The local protocol
commit preceded the forcing trials. The second pair of windows and
the linear diagnostic were added in response to the results. The
256-cell case is a short exact replay test, outside the refinement pair.

```bash
python -m experiments.vortex_forcing.certificate > /tmp/forcing.json
diff -u experiments/vortex_forcing/bounds.json /tmp/forcing.json
python -m experiments.vortex_forcing.budget > /tmp/linear.json
diff -u experiments/vortex_forcing/budget.json /tmp/linear.json
python -m pytest -q tests/test_vortex_{forcing,signed,background}.py
```
