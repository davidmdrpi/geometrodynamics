# What could erase the inward margin?

[Protocol](vortex_bounds_protocol.md) · [Full source terms](../geometrodynamics/bulk/vortex_bounds.py) ·
[Probe](../experiments/closure_ledger/vortex_bounds_probe.py) ·
[Results](../experiments/closure_ledger/runs/20261226_vortex_bounds_probe/probe.json) ·
[Tests](../tests/test_vortex_bounds.py)

**On the computed interval the omitted forces cost about 0.0001% of the
inward margin on the fine grid. Counting numerical discrepancies, the
worst of the eight runs reaches 0.0847%, nearly all of it numerical.**
We can also bound the unobserved remainder of a smooth round evolution
**if two spatial derivative estimates hold**. Under the hypotheses below
the future cost is less than 0.00006 in absolute units, against at least
0.20 of margin. The future estimates are open. This calculation does
not establish a singularity of the full system.

The [previous test](vortex_focus.md) found two invariants of a local
reduction. Small changes between endpoints could hide large opposing
forces. Here we derive the exact local balance laws for the eight-field
equations, integrate an upper estimate using absolute values, and isolate
which spatial terms still need control.

## What the eight replays say

From b/16 through 2⁻²² b we observe every accepted step in the four
final variants of each phase. Phase zero uses the additional late
refinement described in the previous study. The same crossing tests
pass. The protocol was committed locally before extracting the spatial
derivatives. Replays reused the four verified incoming states of #436
near 6b. The reproduction command rebuilds these states from the launches. The signed endpoint
drifts were already known.

| From b/16 to 2⁻²² b | Phase 0 | Phase π/2 |
| --- | ---: | ---: |
| Initial inward margin, fine grid | 0.221478 | 0.223310 |
| Absolute source estimate, fine grid | 2.338 × 10⁻⁷ | 2.361 × 10⁻⁷ |
| Including numerical terms, fine grid | 2.711 × 10⁻⁷ | 2.502 × 10⁻⁷ |
| Largest total over the four variants | 2.815 × 10⁻⁷ | 1.891 × 10⁻⁴ |
| Largest total / initial margin | 0.000128% | 0.0847% |
| Spread / smallest initial margin | 0.0000074% | 0.0846% |

The phase π/2 run with delayed refinement is the outlier. Its two
numerical contributions are 9.62 × 10⁻⁵ and 9.28 × 10⁻⁵. The spread
passes the 0.1% criterion narrowly. The difference between fine and
delayed refinement is much greater than the physical source estimate.
We cannot measure the small physical drift accurately on that grid.

These are numerical quadratures. They inherit the local, normalized
constraint checks of the parent study and its smooth continuation of
the background near the axis. The global energy integral ends at the
handoff. No numerical quadrature here encloses continuum truncation error.

## Exact balance laws at a regular axis

Write N = N₀ exp(s), W = W₀ exp(w), R = b exp(r) at the tip, with W
understood by its limiting ratio since W₀ vanishes there. The radial
coordinate x is conformal, with ∂x = N₀ ∂ℓ on the static background.
Elementary flatness in this gauge gives s = w at the axis. Define primes
by ∂λ = T ∂t, where

    T = exp(w − w_in + 3(r − r_in)) / |r_t,in|,   R_in = b/16.
    u = w − w_in,   α = √κ/(2Q),   c = h_c/(2Q),   E = α(Π − h_c φ).
    P = (2Q N T/R³)²,   Y = √κ Π′/(m R³).

Q is the positive three-form charge, h_c the coupling, κ the gravitational
constant in the code and m the vector mass. μ below is the scalar mass
squared. Keep the full Π′ contribution to E′. Then P′ = 4u′P. Denote
the three acceleration remainders by f, g, j.

    u″ = −P(1+E²)/2 + f
    r″ =  P(1+E²)/2 + g
    E″ = −c²PE + j

For the quantities in the earlier reduction,

    B = −u′ − r′,    I = u′² + P(1+E²)/4 + E′²/(4c²),    A = √I,

direct differentiation cancels the common flux terms and gives

    B′ = −f − g,     I′ = 2u′f + E′j/(2c²).

In particular |u′| ≤ A and |E′| ≤ 2cA. On any smooth interval starting
at λ₀ define the nonnegative cost

    C = ∫ [2|f| + |g| + |j|/(2c)] dλ.

Then |ΔB| + |ΔA| ≤ C, |ΔI| ≤ 2A₀ C + C² and
**−r′ ≥ B − A ≥ B₀ − A₀ − C**. The sign of the flux force also gives
u′ ≤ u′₀ + C/2. These inequalities allow the electric imbalance and all
other fields to evolve.

### Computing the remainders without subtracting the leading forces

All spatial derivatives below are at the axis. In the notation of the
solver, z is the perturbation of the angular gauge potential divided by
W₀² and ψ is the perturbation of the vortex magnitude divided by W₀.
Let β = N₀ B_static be the background magnetic coefficient in conformal
coordinates and g₁ the background vortex slope ∂ℓ g_static at the axis.
U₀ is the potential at zero vortex magnitude. χ is the full sigma angle,
χ₀ its static value, and F the sigma kinetic coefficient.

    D = (Λ + U₀)(N² − N₀²)/2,     H = 2Q² N₀²/b⁶
    M = exp(−2w)(β + 2N₀z)² − β²
    V = N₀²[(g₁ + ψ)² − g₁²]
    G = (N/R)²(F sin²χ − 2) − (N₀/b)²(F sin²χ₀ − 2)
    U = κ μ N² φ²/4

For every smooth even field a, (∂x log W₀) a_x tends to a_xx. The
circle equation thus has 3w_xx + 3r_xx and the sphere has 2r_xx.
The other first spatial derivatives of even fields vanish at zero.
Multiplication by T² removes the common time derivative term, except
for the opposite sign of the sphere contribution in the Π equation.
This gives

    f = T²[3(w_xx + r_xx) + H + D + 3M/4 + V + U] + 3Y²/4
    g = T²[2r_xx − H + D − M/4 + G + U] − Y²/4
    j = 2α T²(Π_xx − h_c φ_xx) + 6r′ αΠ′ + (TN)²(α h_c μ φ − m²E).

In particular the Π momentum is not frozen. Ignoring the factor R⁻³ in
Y would make a small coordinate momentum misleading near collapse.

### Numerical checks

The probe uses five nonnegative contributions, expanding the triangle
inequality inside f, g, j. They are the spatial terms below, static
terms including sphere curvature, mass terms, 7Y²/4 and
3|r′ αΠ′|/c. The JSON also gives the smaller integral using the three
signed remainders before taking absolute values.

We differentiate the regular fields after subtracting their innermost
value to reduce loss of precision. Independently, we project the
accelerations used by the radial integrator and charge the weighted
absolute discrepancy against the cost. For numerical axis slip
δ = s′ − w′ the exact I′ has an extra δP(1+E²)/2. We include it in
the signed calculation and charge |δ|A in the numerical estimate.
Finally we add the sum of the absolute step discrepancies between
changes in B and A and the trapezoidal integrals of B′ and I′/(2A).
This can count some numerical effects twice. The JSON records all
three contributions per radius halving. Each trapezoid uses coordinate
step dt and the endpoint rates divided by T. No difference of rounded
late timestamps is needed.

## A sufficient condition beyond the last sample

Start a fresh estimate at R = 2⁻¹⁹ b, after both transverse reversals,
and write ξ = λ − λ⋆ for elapsed harmonic time. Stars denote values
at this crossing. Define two nonnegative spatial quantities

    L = 6|w_xx| + 8|r_xx| + (α/c)(|Π_xx| + h_c |φ_xx|)
        + (7/4) exp(−2w)(β + 2N₀z)² + 2N₀²(g₁ + ψ)²
    HΠ = (2√κ/m) |Π_xx|.

The last two terms of L include the magnetic field and the winding
gradient. The separate HΠ controls the amplified Π momentum. Both are
in the fixed coordinates and normalization used above.

**Conditional result.** Suppose the smooth axis solution starts in the
box below and the following two estimates hold throughout its future
interval of regularity, in the code units.

    T L  ≤ 100 exp(0.05 ξ)
    T HΠ ≤ 10⁻⁵ exp(0.05 ξ)

Then throughout that interval the inward rate −r′ stays above 0.19994
and the transverse rate −u′ above 0.24997. In particular neither can
reverse. If the solution persists for unbounded λ, the sphere reaches
zero radius in finite tip proper time, with diverging curvature by the
[axis curvature bound](vortex_opening.md). This last implication uses
dτ/dλ = NT and the exponential decay derived below. An earlier loss of
regularity elsewhere is possible.

The two ceilings are deliberately loose sufficient conditions chosen
during the analysis. The three sampled halvings following the start
give the following checks across all variants.

| Quantity | Phase 0 | Phase π/2 |
| --- | ---: | ---: |
| Largest sampled T L | 0.809 | 0.908 |
| Largest sampled T HΠ | 1.79 × 10⁻¹² | 5.81 × 10⁻¹⁵ |
| Estimated physical cost over three halvings, fine grid | 4.76 × 10⁻²¹ | 6.70 × 10⁻²⁰ |
| Conditional cost through the entire future, fine start | 2.07 × 10⁻⁷ | 4.58 × 10⁻⁵ |

The last two rows cover overlapping intervals and are not additive.
The tiny spatial integrals can lie well below numerical error. Neither
the sample maxima nor the observed differences between grids control
the unobserved future.

### Proof of the conditional result

Use a first-exit argument. Assume temporarily −u′, −r′ ≥ d = 0.1
and A ≤ 1. The definitions then imply

    T ≤ T⋆ exp(−4d ξ),   N ≤ N⋆ exp(−d ξ),
    R ≤ R⋆ exp(−d ξ),   T/R³ ≤ (T⋆/R⋆³) exp(−d ξ).

The last inequality uses the cancellation of R³ in T/R³. Likewise
TN/R decays at least as exp(−4d ξ). These ratio estimates avoid
inverting an upper bound on R. Also |E| ≤ |E⋆| + 2c ξ.

The Π equation gives an exact damped equation

    Y′ = 3r′Y + (T/R³)[(2√κ/m) T Π_xx − 2Qm T N² E].

The bracketed forcing, including its outside factor, has absolute
integral at most

    J = (T⋆/R⋆³) [10⁻⁵/(d−0.05)
        + 2Qm T⋆ N⋆² ( |E⋆|/(7d) + 2c/(7d)² )].

Thus |Y| ≤ Ymax = |Y⋆| + J and ∫|Y| ≤ Ymax/(3d), by integrating the
positive exponential kernel. In particular ∫Y² ≤ Ymax²/(3d).
For the mixed term use (R³)′ = 3r′R³ to obtain

    ∫ 3|r′ αΠ′|/c ≤ M₁ = m R⋆³ Ymax/(2Qc).

From E′ = αΠ′ − c√κ φ′ we have
√κ |φ| ≤ Z = √κ |φ⋆| + M₁/(3d) + 2 ξ. The remaining costs now have
explicit upper bounds.

| Contribution | Integral upper bound |
| --- | --- |
| Spatial | 100 T⋆ /(4d−0.05) |
| Static and curvature | T⋆² C₀/(8d) |
| Masses | (T⋆ N⋆)² ∫ exp(−10d ξ) [3μ Z²/4 + μ Z/2 + m²(\|E⋆\|+2c ξ)/(2c)] dξ |
| Π kinetic | 7 Ymax²/(12d) |
| Mixing | M₁ |

Here the constant is

    C₀ = 3H + 1.5 |Λ+U₀|(N⋆²+N₀²) + 1.75 β² + 2N₀²g₁²
         + (2+|F|)(N⋆²/R⋆² + N₀²/b²).

The mass integral runs from zero to infinity and uses moments
1/k, 1/k² and 2/k³ of exp(−k ξ). The proof only needs weighted
integrals of the two spatial estimates. For example the pointwise
bounds may be replaced by
∫ exp(−4d ξ) T L ≤ 100/(4d−0.05) and
∫ exp(−d ξ) T HΠ ≤ 10⁻⁵/(d−0.05), on every initial subinterval.
This allows narrow spikes that would violate the pointwise version.

### Uniform arithmetic check

The following ranges contain all eight numerical start values. Their
use for an exact continuum solution is a hypothesis.

    B⋆ ≥ 0.60, A⋆ ≤ 0.40, u′⋆ ≤ −0.25
    0 < T⋆ ≤ 10⁻¹⁹, T⋆/R⋆³ ≤ 15, 0 < N⋆ ≤ 0.2
    1.8 × 10⁻⁷ ≤ R⋆ ≤ 2 × 10⁻⁷
    |Y⋆| ≤ 10⁻¹⁰, |E⋆| ≤ 4, |φ⋆| ≤ 7

Use b = 0.1, 0.008 ≤ Q ≤ 0.009, 0 < m ≤ 3, 1 ≤ c ≤ 2, 0 < κ ≤ 1,
0 < μ ≤ 3, 0 < N₀ ≤ 1, |F| ≤ 3, |Λ+U₀| ≤ 1, |β| ≤ 10 and |g₁| ≤ 1.
The rational arithmetic test bounds Ymax below 0.0031 and the sum of
the five costs below 0.00006 throughout this box. Consequently

    −r′ ≥ B⋆ − A⋆ − C > 0.19994
    −u′ ≥ −u′⋆ − C/2 > 0.24997
       A ≤ A⋆ + C < 0.40006.

All three improve the temporary bounds strictly, precluding a first
exit while smoothness and the two spatial hypotheses persist. The
rational test checks the inequalities for this box. It does not certify
the initial data or the differential equations by interval arithmetic.

## What remains

The most consequential unknown in this estimate is the radial second
derivative of Π. Its allowed forcing of Y dominates the conditional cost.
The next step is to control its weighted integral from spatial evolution
or a characteristic energy estimate. Small changes in Π at the axis alone
cannot bound Π_xx.

There may also be a more direct route. By this starting radius both phases have only
positive [Kasner exponents](vortex_focus.md#what-the-exponents-suggest-about-nonround-changes).
[Damour, Henneaux, Rendall and Weaver](https://arxiv.org/abs/gr-qc/0202069) construct
Kasner-like solutions for gravity with a dilaton and p-forms in the subcritical range.
Whether their conditions fit the couplings and masses here has not been checked. If they
do, solutions that end this way exist. That would not show that this packet reaches one.

Reproduce the full runs and tests from the repository root.

```bash
OPENBLAS_NUM_THREADS=1 python -m experiments.closure_ledger.vortex_bounds_probe --out /tmp/vortex-bounds
OPENBLAS_NUM_THREADS=1 python -m pytest -q tests/test_vortex_bounds.py
```
