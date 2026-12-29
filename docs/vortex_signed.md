# Signed characteristic response for the constrained launches

**Both continuum enclosures reach t = 1/4 on both meshes.** Taking
absolute values before adding paths misses 1/4 in all four matched
controls. The axis expands through 1/16 for phase 0 and 1/24 for
phase π/2. Neither method reaches 1/2. The inward b/2 crossings near
t = 38 remain numerical.

[Protocol](vortex_signed_protocol.md) · [Previous strip bound](vortex_strip.md) ·
[Linear operator](../experiments/vortex_signed/lines.hpp) ·
[Nonlinear terms](../experiments/vortex_signed/remainder.hpp) ·
[Response](../experiments/vortex_signed/response.hpp) ·
[Verifier](../experiments/vortex_signed/verify.cpp) ·
[Bounds](../experiments/vortex_signed/bounds.json) ·
[Tests](../tests/test_vortex_signed.py)

## What changed

The old estimate paid for the magnitude of each reaction as soon as
it acted. Here a disturbance can enter the other characteristic family
and return. Contributions that carry the same input to the same output
can cancel. The calculation keeps their complex coefficients until
they have been added. It also propagates two separate error budgets,
one for the initial mismatch and linear forcing, the other for the
nonlinear response.

Both use the original [#447 data](vortex_launch.md) and the #452 strip
of half-width 3/128. All bounds are cumulative from launch. The log R
error uses the explicit affine predictor with speed −0.0061.

| Cells from axis to equator | Phase | Error through 1/8 | Error through 1/4 | Signed coverage¹ | Absolute coverage¹ |
|---:|---:|---:|---:|---:|---:|
| 1024 | 0 | 0.000237 | 0.01607 | 0.27490 | 0.23563 |
| 1024 | π/2 | 0.000326 | 0.02727 | 0.26636 | 0.23051 |
| 1536 | 0 | 0.000175 | 0.00836 | 0.29596 | 0.24815 |
| 1536 | π/2 | 0.000244 | 0.01360 | 0.28571 | 0.24132 |

¹ Last certified time rounded down. The next step exceeds the
exponential range of the interval arithmetic in every case. A failing
upper bound gives no evidence for a dynamical singularity. Refinement
is a consistency check. Each mesh carries its own continuum estimate.

At 1/8 the previous bound at this width was below 0.012. Only part
of the improvement comes from retaining signs. Even the new absolute
controls give errors below 0.000681 there. Those controls take moduli
of the same local second-order transfer before summing paths. They
share the spatially varying coefficients and the cell error analysis.

| Contribution to the strip bound through 1/4 | Linear | Nonlinear |
|---|---:|---:|
| 1024, phase 0 | 0.00778 | 0.00827 |
| 1024, phase π/2 | 0.00791 | 0.01935 |
| 1536, phase 0 | 0.00468 | 0.00366 |
| 1536, phase π/2 | 0.00476 | 0.00882 |

The two columns refer to the actual constrained speed. The explicit
comparison also pays for the speed interval. Phase π/2 has a larger
nonlinear allowance on both meshes. These numbers cannot establish
the magnitude or sign of physical backreaction.

On both meshes the axis log rate is above 0.000055 through 1/16 for
phase 0 and above 0.00055 through 1/24 for phase π/2. The next tested
rate bounds lose their sign. The 1/24 check is exploratory. At 1/4
the position and rate tails from order ten on the disk of radius
3/1024 are below 1.3 × 10⁻⁹ and 8.2 × 10⁻⁸. The uniform log R error
is far below log 2, while the predictor grows at the axis, excluding
halving up to this time.

## Splitting the equations

Use the [#452 transport equations and strip continuation argument](vortex_strip.md).
On each line, let Y be the perturbation of the static Fourier background,
including the packet. Write its equations in the form

    D Y = L(x) Y + d(x) + G(x,Y).

Here D transports each row, d retains the static residual, L is the
complete first variation at zero and G starts at second order.
With P the affine predictor using the true launch speed, solve

    D U = L U + (L P + d − D P),       U(0) = Y(0) − P(0),
    D V = L V + G(x,P + U + V),        V(0) = 0.

Thus Y = P + U + V. Only the propagator of L is signed. The inputs and
inhomogeneous terms are bounded in modulus. The two separate solutions
on a line need not satisfy elementary flatness individually. Apply the
Fourier matching argument, polar divisions and maximum principle of
#452 to the **total** solution and its regular difference from P.
The archive uses the same eight polar fields, rate conversion, initial
contraction check and Cauchy tail calculation as #452.

For σ = ±1 take D = ∂t − σ∂x and
pσ = f_t + σ(f_x + a f), with a = W′/W for Z and j, zero otherwise.
Maxwell uses e + σm. Order the eight rows as Q, Z, r, c, Maxwell, j,
φ, Π. Append seven positions in each direction, omitting Maxwell.
The two copies allow transport at only two speeds, since
D f = p₋σ + σ a f. The true solution with identical position copies
satisfies this enlarged system. Uniqueness suffices even though
the interval calculation allows independent errors in the copies.

[apply_line](../experiments/vortex_signed/lines.hpp) implements L
by recovering f_x + a f from the half difference and time derivatives
from the half sum. In particular the winding variation includes both
2Ωg²(Q−Z) and 2Ωg j. The vortex force includes −2Ωg(Q−Z) and both
derivatives of the scalar potential. The packet mixing uses an
enclosure of √0.00056 checked by squaring. The larger 0.024 from
#452 is used only for magnitude estimates.

[residuals](../experiments/vortex_signed/remainder.hpp) uses the
#452 affine residual for the first forcing. For the second, bound
all products on P + U + V. Opposite null products control derivative
quadratics. An exponential with argument bounded by z costs
z² exp(z)/2 after constant and linear subtraction. For example the
winding remainder divided by Ω is bounded by

    rem(2δ) |g|² + (exp(2δ)−1)(2|g||j| + |j|²) + |j|²,

where δ bounds |Q−Z|. All other potential, angle, magnetic and packet
products are expanded in the same way. The predictor's own quadratic
terms remain in the second forcing even at zero error.

## Enclosing the coefficients

Write X for the conformal distance to the equator and h = X/N for
the characteristic step. Integrate 1/lapse over 1024 proper cells
with the degree-16 [#451 jets](vortex_continuum.md), including the
absolute tail divided by at least 18 for the primitive. For inversion
use proper disks of radius d = 5/128. In scaled coordinates let J
be the primitive with derivative a = 1/lapse and J(0) = 0.
For target w the checker requires |w| < a₀ − Σₖ₊ |aₖ|, where the
sum runs over positive orders. The map z ↦ z + (w−J(z))/a₀ contracts
the unit disk into itself along the entire segment from 0 to w.
The residual divided by that same positive margin encloses the inverse
at a proposed center. This selects the branch continued from real x.

For a horizontal change of size H ≤ h, require room for H sup|lapse|
in proper distance. Enclose the linear displacement and pad it by
H² sup|lapse|² sup|∂ℓ log lapse|/2. Evaluate jets on that rectangle
after scaling by d. A geometric remainder encloses 1/W. Bound both
the full horizontal segment and its inner half. Reflection across the
axis or equator conjugates the complex coefficients and swaps directions.
The odd fields are j,e at the axis and c,e at the equator. All grid
centers are at half steps in x. This permits taking output suprema
over the first quadrant of the periodic extension.

## A cell estimate for arbitrary edge profiles

Tile with diamonds |x−xᵢ| + |t−nh| ≤ h, alternating the spatial
parity of centers on successive levels. The implementation bounds
both parities. At launch use the upper triangles with data on t = 0.
At level n the diamonds complete coverage up to nh. Loads are bounded
through (n+1)h to cover their upper halves.

For either history use unit coordinates r,s along the two rays
(t increases by h per unit). In this paragraph u,v denote the two
direction vectors. Write the **center** system, scaled by h, as

    ∂r u = A u + B v + f,     ∂s v = C u + D v + g,
    u(0,s) = a(s),            v(r,0) = b(r).

The true matrix varies. In nonnegative bounds sum the two input
direction blocks in modulus and maximize over output directions
componentwise. Let J bound the full scaled matrix, Δ its difference
from the chosen center, and G the scaled load. Each whole-cell
box Y must strictly dominate

    incoming + J Y + G.

Solve this inequality jointly for both histories with the nonlinear
load evaluated on their sum plus the predictor. A first exit is
impossible by integration from the incoming edges. On the launch
triangles this same inequality with the initial norm suffices. Carry
their resulting boxes as the first edge bounds.

For the full diamonds keep the following signed transfer T for the
outgoing u edge, and exchange the two roles for v.

    (T input)ᵤ(s) = (I+A+A²/2) a(s) + (B+AB/2+BD/2) mean(b).

To see the cost, insert the first Picard iterate into the constant
center reaction. Besides A²a(s)/2 the second-order terms are

    AB ∫₀¹ (1−r)b(r) dr + BC ∫₀ˢ a(q) dq + s BD mean(b).

The error from retaining the indicated means is bounded by
(|AB|/4 + |BC| + |BD|/2)Y, using ∫₀¹ |1/2−r| dr = 1/4.
Call this matrix, including the rounding of T, S. No derivative of
an edge profile enters this calculation.

Let Δavg be half the full deviation plus half the smaller of the
inner and full deviations. Each full ray spends at least half its
length inside the middle half of the segment. Put H equal to the
direction maximum of |A|/2 + |B| and |D|/2 + |C|. The difference
from the incoming profile at fractional distance r is bounded by
r(JY+G). After subtracting the first center iterate without loads,
the remaining difference costs at most

    r [(Δ + J²)Y + (I+J)G].

Integrating this through the center reaction costs the factor H,
since the same-direction distance averages 1/2 and the opposite
distance is at most 1. The direct variable-coefficient and load
terms cost Δavg Y + G. Hence the full outgoing defect is at most

    E Y + F G,
    E = Δavg + S + H(Δ + J²) + 10⁻¹¹ |T|,
    F = I + H(I+J).

The last term of E pays for matrix products below. Maximize E,F in
seven spatial regions with boundaries at 1,2,4,8,16,32 times X/128.
This avoids charging every path the near-axis coefficient error.

## Adding paths before bounding them

An incoming edge for direction σ comes from the preceding diamond
at i+σ. Use edge coordinates increasing in time on both families.
A path with no turn transports a whole arbitrary profile. Any turn
takes its mean once and carries a constant thereafter. For fixed
input site and direction, output site and direction, and lag, the
no-turn path, if present, has extreme displacement and is unique.
Thus all contributions to one matrix entry act by the same profile
operator. They can be added with signs even for unresolved oscillations.

Starting with the identity, extend the path matrices on the input
side by one local transfer and shift. Write Kⱼ for the computed
matrices before taking moduli, with spatial offsets understood.
At step n use k = min(n, window) and expand backwards. In exact
arithmetic the expression to bound is

    Kₖ edge[n−k] + Σⱼ₌₀…ₖ₋₁ Kⱼ defect[n−j].

For each lag sum |Kⱼ| by input field and region. Multiply by that
region's E,F before maximizing over destinations. The stored K,E,F
in [response.hpp](../experiments/vortex_signed/response.hpp) are
these nonnegative bounds. Apply them to the history of edge, box
and load bounds separately for U and V. This sliding expansion
keeps all older errors in the starting edge. For the absolute control
use the positive comparison with |T| from the first multiplication.

### Arithmetic checks

Use [#446 endpoint arithmetic](vortex_enclosure.md) with binary64,
round to nearest, gradual underflow, correctly rounded square root,
no contraction or fast math. The signed matrix products are ordinary
floating point **candidates**. Telescoping with the actual candidates
adds a term at each lag bounded by

    |Kⱼ₊₁ − Kⱼ T| |incoming|.

Each entry uses at most 30 complex products with at most two real
products per component per summand. The usual product-of-rounding-
factors bound with unit roundoff 2⁻⁵³ gives a componentwise modulus
error below 10⁻¹¹ |Kⱼ| |T| plus absolute underflow. The coefficient
1 in K₀ is exact. Since incoming ≤ Y, the last term of E pays
this cost at the correct source location. This argument only needs
one multiplication's residual at a time. It also applies to the
positive control with the upward modulus used there.

There are at most 1024 direction and offset terms per field, then
at most 105 nonnegative regional contributions. The 1 + 10⁻¹¹
inflation covers norm evaluation, sums, products and final rounding.
The checker caps the row sums and local weights below 10⁴⁰.
Skipped weights below 10⁻⁸⁰ therefore cost less than 10⁻³⁷ per
entry, covered by 10⁻³². Even if a squared modulus underflows,
the absolute norm error per term is below 10⁻¹⁵³, covered by
10⁻¹¹⁰ in the row sums and 10⁻³² after weighting. Direct underflow
in a complex multiply or addition costs less than 10⁻³⁰⁰ per dot
product. With endpoint magnitudes below 10¹⁰⁰ and at most 512 lags
the history padding of 10⁻⁴⁸ more than covers it.

## Reproduction and limits

The local protocol commit preceded the trials. Mesh sizes, window
lengths and local defect improvements were exploratory. A first-order
transfer on the π/2 launch gave coverage near 0.146, 0.212 and 0.255
at 512, 1024 and 2048 cells. Intermediate regional estimates also
missed 1/4 on the coarser grids. The archive uses the second iterate,
inner segments and separate histories on both meshes, with windows
of 80 and 120 steps respectively so the physical duration is the same.

From the root, run the full replay including the two real launch checks.

```bash
python -m experiments.vortex_signed.certificate > /tmp/signed.json
diff -u experiments/vortex_signed/bounds.json /tmp/signed.json
python -m pytest -q tests/test_vortex_signed.py
```

The tests compare the signed first variation against the original
second-order equations, enumerate exact paths on a small coupled
example, replay a small mesh and check the archived targets.
The next useful test is to evaluate the quadratic forcing of the
**known** packet and slow predictor as a spatially resolved signed
source. Currently even that part is replaced by a uniform magnitude
before propagation. Bound only the difference on the error boxes and
repeat both phase controls through 1/2. A later transfer to the
incoming local solution would still require continuous coverage
and the incoming clock and tail tests.
