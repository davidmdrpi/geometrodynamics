# From an expanding circle to a contracting tip on a closed space

[Protocol](vortex_enclosure_protocol.md) · [Replay](../experiments/vortex_enclosure/run.py) ·
[Equations](../experiments/vortex_enclosure/fields.hpp) ·
[Verifier](../experiments/vortex_enclosure/verify.cpp) ·
[Results](../experiments/vortex_enclosure/results.json) ·
[Tests](../tests/test_vortex_enclosure.py)

**For eight constructed round initial profiles at R = b/2, the sphere
contracts, the transverse scale W/x expands and reverses exactly once,
and the tip reaches divergent curvature in finite proper time.** This is
a computer-assisted argument. It combines the analytic initial constraint
correction and high-order estimate of [#445](vortex_closed.md), continuous
interval bounds below, and the [#444 continuation theorem](vortex_continuation.md).
All eight cores have smooth closed extensions. No later history is
prescribed.

**The original whole-space launches still have an early gap.** The
initial profiles here are decimal fits followed by an exact constraint
solve. The comparison with the packet evolution from time zero is
numerical. Even a very small residual at real grid points cannot certify
the analytic tail. The new exterior is freely constructed. No claim is
made about nonspherical evolution, horizons, or regularity everywhere
else up to the tip event.

## What the bounds say

We used the [archived inputs](../experiments/closure_ledger/runs/20261227_vortex_closed_probe/probe.json)
at two grids and two degrees per phase. Each profile passes individually.
As a further test we let the low coefficients vary **independently**
over their combined intervals per phase, with extra padding. These
larger boxes pass too. Here are outward summaries for the larger boxes,
taking both time meshes together. The clock ξ starts at the fitted slice.

| Quantity | Phase 0 | Phase π/2 |
| --- | ---: | ---: |
| R/b at reversal | [2.80520, 2.80606] × 10⁻⁵ | [9.40406, 9.40705] × 10⁻⁶ |
| ξ at entry | 19.6875 | 15.234375 |
| R/b at entry | [1.89987, 1.90024] × 10⁻⁶ | [1.90647, 1.90702] × 10⁻⁶ |
| T at entry | [6.4126, 6.4177] × 10⁻²¹ | [9.6947, 9.7060] × 10⁻²⁰ |
| D at entry | [1.10862, 1.10868] | [1.31438, 1.31457] |
| J at entry | [0.13733, 0.13735] | [−0.001767, −0.001751] |
| First volume coefficient in y | [1.1155, 1.1173] × 10⁻⁴ | [1.5811, 1.5840] × 10⁻⁴ |
| Largest intermediate test ratio, upper bound | 0.97420 | 0.95299 |
| Largest low-order entry ratio, upper bound | 0.99224 | 0.99077 |

Ratios use magnitude over ceiling or floor over lower bound. The
π/2 entry is time sensitive because J is moving through a narrow
interval. In preliminary checks a search for the first acceptable
instant below R = 2 × 10⁻⁷ worked. Requiring the first coarse endpoint
below R/b = 2⁻¹⁹ instead missed the π/2 window at ξ = 15.25. We used
the passing finer time 15.234375 as a common stop on both meshes.
The theorem only requires simultaneous entry. The table includes the
stronger radius check. The schedules and additional box tests were
chosen during development. The protocol was committed locally before
the interval runs. These are sufficient inequalities, not blind
predictions.

## Inputs for a future launch calculation

Use exactly the [#445 variables and ceilings](vortex_closed.md#2-a-sufficient-estimate-through-the-reversal).
Fix b = 0.1, Q² = 0.00007, κ = 3/16, scalar mass squared 2.25.
The six parameter intervals in `run.PARAMS` include the packet constants
(F, h, vector mass squared, Λ, quartic coefficient, vacuum amplitude
squared). In particular h = 2√(2Q²). Each decimal fit passes the
rational initial-data check. Allow the velocity corrections to v_s and
vχ independently up to 10⁻⁵/6ⁿ and 2 × 10⁻⁵/6ⁿ respectively, using
zero correction for v_s on axis. The contraction map bounds its fixed
point by its image even when the ball used to prove contraction is larger.

Use z = x²/(0.016 T). Store the eight positions and eight velocities at
n = 0,…,4. Use log increments from N₀, W/x = N₀ and R₀ on axis. Replace
the sphere velocity slot by v_w + v_r at zero and L = v_w + 3v_r at
positive orders. Use the #444 electric convention, with qΠ,₀ = Π,
qΠ,ₙ = Πₙ/T at n > 0, and vΠ = Π_t throughout.

For the larger test, take the coordinatewise interval hull after this
change. Pad T₀ and N₀ by 10⁻⁷ times their upper endpoints on each side.
Keep R₀ = 0.05 and the three initial log increments fixed. Pad every
other slot on both sides by 10⁻⁸/6ⁿ. The precise rational prescription
is in `box` and `hull`. To use this criterion an independent calculation
must supply regular constrained data, these low bounds and the #445
bounds for **every** n ≥ 5. The hull is a sufficient target for that
calculation. It is not an error estimate for the fit. The closed
extension below uses only the eight specified profiles.

## How the time argument closes

A prime denotes T d/dt on histories. Write Y′ = F(Y) − d(Y)Y + G,
componentwise, where G is direct feedback from order five. The code
uses T = T₀ exp(Δw + 3Δr) and N = N₀ exp(Δw) on axis. This avoids
reconstructing small quantities from absolute logarithms. The common
volume product cancels one clock term. The wall cancels in the axis
sum v_w + v_r. At positive orders the volume equation reads

    Lₙ′ = −(n−1)D Lₙ − ∑₀<ⱼ<ₙ Lⱼ Lₙ₋ⱼ + Pₙ + spatial and matter terms.

In particular the first coefficient is neutral. Keeping the cancellation
inside the equation matters when bounding errors. The other diagonal
terms are those of #444, including nD − 2v_w,₀ for A velocity and
nD + v_w,₀ − 3v_r,₀ for electric velocity. We allow independent sine
and cosine values in [−1,1] on axis, then compute their radial derivatives
by the coupled recurrences. One can freeze both values at the evaluation
time in each pointwise residual estimate.

Only degree four accelerations see G. With m = 5, use arbitrary
(s,w,r,c,a,g,p,j) in the #445 order-m position intervals, allowing
both signs at every instant. Before changing the volume slot the eight
additions, in units T/0.016, are

    2m((2m−1)s−3r),   2m((2m+1)w+3r),   4m²r,   4m²c,
    4m((m+1)a + A₀(3r−w)),
    4m(m+1)g + 2G₀(m(w+3r)−s+w),   4m²p,   4m²j.

These follow by differentiating zᵐ in the radial equations, including
the division by z in the vortex force. All products with the retained
orders, including the nonlinear part of that divided exponential,
remain in F. The verifier uses the full tube for A₀ and G₀.

On a step of length h let u ∈ [0,1] be normalized time. An untrusted
degree-eight Taylor polynomial p supplies a centre. Bound its residual
F(p) − d(p)p − p′ over the entire step. For e = Y−p, the remaining
forcing besides −d(Y)e is

    residual + F(Y)−F(p) − (d(Y)−d(p))p + G.

Evaluate differences by product identities and the mean value bound for
exp. Take a trial componentwise tube |e| ≤ a. If forcing there is bounded
by M, initial error by b and damping below by λ, a scalar comparison gives

    |e(t)| ≤ exp(−λt)b + M ∫₀ᵗ exp(−λs) ds
    |e(h)| ≤ B = exp(−λh)b + h max(1, exp(−λh)) M.

The first envelope is monotone since its derivative has the sign of
M−λb. Require max(b,B) < a in every component. The accepted tube covers
all intermediate times. Only p(1) ± B is passed to the next step.
The verifier checks the complete #445 intermediate inequalities on
each tube, including negative sphere velocity. Whenever the transverse
velocity interval contains zero its derivative is strictly negative.
Opposite endpoint signs give precisely one zero. At the stop, convert
positive orders to y by dividing by 16ⁿ and check every low #444 entry
inequality, including the two neutral first orders.

For the simultaneous argument take any radial cutoff ≥ 5 with the next
coefficient zero. Until a first exit the tail estimate gives the stated G,
so the low tube cannot exit. The strict low bounds in turn keep the
high faces inward by #445. Iterate over the finite mesh. The high
coefficients at the final time meet #444 by the rational conversion
margins. As in [#443](vortex_tail.md), uniform coefficient bounds give
compactness at each order and convergence along a diagonal subsequence on
smaller disks. Each fixed equation involves only one further position.
Pass to the limit there, then apply local uniqueness and propagation of
the constraints to the infinite solution. The cutoffs need not themselves
solve the constraints. #444 now supplies continued contraction and
curvature divergence.

### Arithmetic assumptions and replay

[Arithmetic](../experiments/vortex_enclosure/arithmetic.hpp) uses IEEE
binary64, round to nearest, ordinary correctly rounded basic operations
and decimal round trips, with contraction and fast math disabled. Each
operation is widened on both sides by a relative 2⁻⁵¹ plus 10⁻²⁹⁰,
covering rounding of the result and allowance, including underflow.
The Python driver checks input endpoints against exact fractions.
The verifier rejects excessive magnitudes. The trusted exponential
uses degree 14 at x/1024, |x| ≤ 128, with absolute remainder below
2(1/8)¹⁵/15! < 10⁻²⁴, followed by ten interval squarings.

For time arithmetic the last coefficient includes the remainder times
u⁸. Products bound all powers above eight by absolute sums. For exp
freeze the last input coefficient at each evaluation point. Use the
ordinary exponential recurrence through degree eight. For the resulting
polynomial r the residual r′−x′r starts at degree eight. Its coefficient
sum is bounded by ∑ⱼ j|xⱼ| ∑ₖ≥₉₋ⱼ |rₖ| for j = 1,…,8. Integrating gives
a remainder at most twice that sum times u⁹/9 since ∑ⱼ≥₁ |xⱼ| < 1/2.
Put it into the last slot. This argument uses no derivative of an
interval remainder.

Run with Python and g++ supporting C++20. The two maximum step lengths
are 1/32 and 1/64, divided by 64 near reversal and clipped at the stop.
The tests independently transform the earlier Disk equations, excite
the fifth positions, compare reversal brackets, check rejection of an
invalid tube and check both closed constructions.

```bash
python -m experiments.vortex_enclosure.run > /tmp/enclosure.json
python -m pytest -q tests/test_vortex_enclosure.py tests/test_vortex_closed.py
```

## A closed space with slower contraction away from the tip

The [review of #445](https://github.com/davidmdrpi/geometrodynamics/pull/445#discussion_r5070193816)
pointed out that equalizing the metric rates left essentially the same
fractional volume contraction everywhere. Here we implement the suggested
x⁻¹ᐟ² rate and x¹ᐟ⁴ sphere scaling with smooth ends. We apply it both to
the two earlier late centres and, separately, to the **eight b/2 cores**.
These are different initial-value problems. We do not identify the
exterior on a later slice of one with the initial exterior of another.

| Initial core | Equatorial / tip magnitude of L/T |
| --- | ---: |
| Original #445 extension | 1 |
| Modified late centre, phase 0 | < 1.83 × 10⁻⁹ |
| Modified late centre, phase π/2 | < 7.06 × 10⁻⁹ |
| Modified b/2 cores | 0.194 to 0.196 |

This compares initial coordinate rates of W R³ at fixed x, with the
regular limit at each tip. Even a tiny ratio leaves an absolute rate
of order T⁻¹ᐟ² in the late examples. It establishes neither a static
exterior nor its survival time.

Use the same [northern chart, steps, constraint roots, rotation and
reflection](vortex_closed.md#4-closing-each-late-centre-on-a-compact-space),
with |Φ| ≤ 0.07 covering the original half-flux. Use all free coefficients
of each fit at b/2. The function
[closed_core](../experiments/vortex_enclosure/run.py) simply changes
basis to y for the spatial evaluation. The two dependent velocities
are solved pointwise as in #445. The new option is
[extend(..., slow=True)](../geometrodynamics/bulk/vortex_closed.py).

### The earlier core can be joined

Write d = x∂ₓ. At b/2, 0.000074 < T < 0.000075, 0.0078 < N < 0.008
on axis, R = 0.05, 2.60 < D < 2.62 and |v_w| < 0.39 there. Keep the
free data to T and use the #445 collar to 2T. Here z < 0.02.
The exact rational checks bound ∑ⱼ≥₁ j²|aⱼ| 0.02ʲ⁻¹ by the following
rows in units of 10⁻⁴, using the normalized electric convention.

    q     6   6   15   12   1   1   1   14
    v    16  16   40   30   1   1   1    1

For a row bound c in physical units the variation and first two Euler
derivatives cost cz, 2cz, 4cz. After multiplication by the collar
cutoff these become cz, 22cz, 1704cz since the step derivatives cost
20 and 1620. Apply this to differences from the flat endpoint.
The r offset costs at most an additional 1620 × 10⁻¹⁵ in the second
derivative. The r slope exceeds 0.0014 and the positive offset preserves
the strict minimum. The same estimates apply inside x < T without
cutoff derivatives.

In the momentum solve v_s = a + b vχ, the denominator 1+dw+3dr
exceeds 0.997. To bound a−v_w, the numerator consists of dL, −L ds,
3dr(v_r−v_w) and matter momentum with vχ set to zero. The first
three cost less than 0.0061, 0.0007, 0.0029 respectively. The matter
terms together cost below 0.0001. In detail, |dAθ| ≤ 0.16x²,
|v_Aθ| ≤ 0.0001x², |dg| < 0.04x, |v_g| < 0.011x,
|dφ| < 0.00005, |vφ| < 0.01, |dΠ| ≤ 0.031 T z,
|TΠ_t| < 0.00006 T. Thus |a−v_w| < 0.011.

With v_s = v_w the kinetic contribution is

    (L² + 4L v_w − 2v_w²)/3.

For −L in [2.599,2.621] and v_w between −0.656 and 0.391
this exceeds 0.77 by concavity in v_w. These bounds include the
equalization from 2T to 3T with L constant. The change to a costs
below 0.03. In the Hamiltonian the second derivatives cost below
0.042 using (T/x)² z = T/0.016. The first derivative terms together
cost below 0.001 by the same cancellation. The matter and potential
costs at vχ = 0 sum to less than 0.001 using the bounds above,
|dχ| ≤ 0.0264 z, |J| < 0.30, R ≥ 0.05 and N < 0.009.
In particular the electric gradient and kinetic terms carry T²/R⁶
before the derivative bounds in z. Hence E > 0.69. The positive
constraint root matches the analytic core since there vχ is positive
by the initial correction bound. Rotation after 3T has the same
positive reserve. For the two late centres the inner argument is
unchanged from #445.

### Taper and outer join

Let S be the unit flat step of #445. Define f = 0 to x = 64T and

    df = S(log(x/(64T))/log 2) S(log((1/4)/x)/log 2).

By symmetry each transition has half the area of its log interval,
so f ends at log(1/(512T)) at x = 1/4. Between these endpoints set

    u = (L₀/4) exp(−f/2),   v_w = v_r = u,   r = r_flat + f/4,
    v_s = u + 4 du/(1+3dr).

Here w and s are constant, dL = 4 du and there is no matter momentum.
This solves the momentum constraint exactly. The Hamiltonian kinetic
term is

    10u² + 16u du/(1+3dr) ≥ (10−8/1.75)u²,

since 0 ≤ df ≤ 1. The new spatial cost is bounded by
(3|d²r|+6|dr|²)(T/x)² with |d²r| < 4. As u² ≥ 0.275²(64T/x)
this costs less than 0.041u². The wall at the start is below 0.002
and falls as exp(−3f/2), so costs less than 0.027u² throughout.

At 1/4 freeze u and use the old exterior interpolation, now starting
from the raised r, still negative in all cases. The ordinary metric
rates are equal again. Momentum needs no division by a spatial
gradient on this last join. The wall can only decrease. The ratio of
rates at the equator is exactly √(512T).

For clarity, on the taper and outer join the other costs together are
bounded by 10⁶ T² for the early cores and 10¹⁶ T² for the late cores.
Where W = Nx the apparent circle singularity cancels, g = xG₀ and
Aθ = 0. On [1/4,2], W ≥ N/4, |∂ₓAθ| < 1, |∂ₓχ| < 300, |∂ₓg| < 4.
The first two derivatives of log W and r are bounded by 300 and
2 × 10⁴ using the step bounds. For example the magnetic cost is at
most T²/(2W²), the sigma gradient at most 1.5 × 300² T², and the
sphere curvature and sigma potential together at most 8(TN/R)².
Use |g| ≤ 0.25, |φ| ≤ 7 and the respective radius floors 0.05 and
1.9 × 10⁻⁷. Use the two different initial rates here. For the early cores,
|L₀|/4 > 0.65 and 10⁶T² < 0.65² · 512T ≤ u² since T < 0.000075.
For the late cores, |L₀|/4 ≥ 0.275 and 10¹⁶T² < 0.275² · 512T ≤ u²
since T ≤ 10⁻¹⁹. The positive vφ root therefore persists. The
flat endpoints allow smooth reflection with unchanged flux and winding.

Finally, radial null speed is one. Throughout the enclosure D ≥ 1.08
and subsequently D ≥ 1.05 by #444. The remaining coordinate time
from any slice is below T/1.05, inside its analytic disk and, at the
initial slice, inside the unchanged core. Local uniqueness gives the
same development at both reflected tips. This argument requires no
assumption that the entire exterior remains regular up to that time.
