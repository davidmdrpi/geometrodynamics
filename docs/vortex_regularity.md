# A common time delay in the contracting vortex neck

[Protocol](vortex_regularity_protocol.md) ·
[Coupled solver](../geometrodynamics/bulk/vortex_regularity.py) ·
[Probe](../experiments/closure_ledger/vortex_regularity_probe.py) ·
[All twelve runs and incoming slices](../experiments/closure_ledger/runs/20261227_vortex_regularity_probe) ·
[Tests](../tests/test_vortex_regularity.py)

**A common delay fitted from log R aligns the late metric and scalar
curvatures to a relative vector residual below 2 × 10⁻¹⁰ in these
series solutions.** The log R component fixes the delay. The transverse
and scalar components test the alignment. Using the earlier delay at
b/16 instead gives a residual below 0.002%, measuring how far the
delay had settled. It is coordinate dependent.

We evolved the radial derivatives of all eight coupled fields from the
inward crossing of 3b. Both phases pass all the registered numerical
checks through 2⁻²² b. The values fit the conditional estimates of
[#437](vortex_bounds.md) and [#438](vortex_characteristic.md) at the
sampled crossings. The missing step for a continuum result is control
of the discarded spatial orders and of the intervals between samples.
No singularity or permanently contracting solution is established.

## What was measured

The original grid could no longer directly sample derivatives across the disk
at 2⁻¹⁹ b. Its finest spacing exceeded the disk radius by over 30 million.
The broader scale √(T/σ) suggested by the delay can still span many cells.
That distinction leaves open finer structure inside a cell.
This calculation starts while there are 26 or 52 cell centres inside.
After 3b the new solver uses the original runs only for comparisons.
The transverse scale is still expanding at 3b, so we evolve through
its reversal before testing the late bounds.

| Quantity | Phase 0 | Phase π/2 |
| --- | ---: | ---: |
| Delay coefficient at b/16, fine grid | 0.181663 | 0.183387 |
| Reversal R/b, new solver | 2.80584 × 10⁻⁵ | 9.40547 × 10⁻⁶ |
| Reversal R/b, [original grid](vortex_focus.md) | 2.80585 × 10⁻⁵ | 9.40553 × 10⁻⁶ |
| Worst relative discrepancy in the reversal radius | 1.50 × 10⁻⁵ | 1.92 × 10⁻⁵ |
| Worst relative curvature discrepancy at 2b | 3.89 × 10⁻⁸ | 6.87 × 10⁻⁸ |
| Largest normalized constraint residual | 1.64 × 10⁻⁸ | 5.62 × 10⁻⁹ |
| Worst relative vector error of the delay prediction | 1.92 × 10⁻⁵ | 1.88 × 10⁻⁵ |

Worst values are rounded up. Fine values use degree six with the smaller
step cap. The comparisons share the incoming solution. The trajectories
and reversal radii were known when the protocol was committed locally.
The derivative solver and delay test are new.

### Prediction from the sphere alone

Let x be conformal distance, t conformal time and

    f = (log(W/x), log R, φ).

Here W is the circle radius and φ the packet scalar. The regular quotient
has its limiting value at x = 0. At the inward crossing of b/16, take

    σ = −(log R)_xx / (log R)_t   at x = 0.

If a shell follows the axis history with delay σx²/2, the prediction is

    T f_xx(t,0) ≈ −σ T f_t(t,0).

Only σ is carried from b/16. The velocities on the right come from the
later solution. This predicts the spatial dependence given the temporal
evolution. It does not predict the latter independently. Relative errors
divide the norm of the difference by the Euclidean norm of the measured
vector. The registered test uses the last four halvings and each phase
separately. For instance, at 2⁻¹⁹ b in phase π/2 the predicted vector is
(0.047726, 0.064444, −0.243455) and the measurement is
(0.047725, 0.064443, −0.243450).

The same test at the reversal gives relative error below 0.002%.
The transverse component there is near zero, so this vector error
cannot be read as a componentwise relative bound.

**Exploratory extensions.** Write the exact fields as
f(t,x) = h(t − σx²/2,x). At the axis the chain rule gives

    f_xx   = h_xx − σ h_t
    f_txx  = h_txx − σ h_tt
    f_xxxx = h_xxxx − 6σ h_txx + 3σ² h_tt.

Dropping explicit spatial derivatives of h predicts the mixed derivative
and the fourth derivative from the coordinate acceleration. The worst
late relative vector errors are below 0.002% and 0.004%, respectively.
Refitting the delay from log R on each late slice gives a second-derivative
residual below 2 × 10⁻¹⁰ in relative norm. That last figure measures
alignment within the series solution. The three errors using the earlier
delay are correlated. A fractional drift in σ produces the same leading
fractional drift in the first two predictions and twice that drift in
the fourth derivative. The [limiting profile](vortex_continuation.md)
is derived separately for constructed late data. The refit residual is
far below the uncertainty from changing the incoming data. The delay itself is gauge dependent.

## How the coupled evolution works

Use the absolute, even fields

    q = (log N, log(W/x), log R, χ, Aθ/x², g/x, φ, Π).

We convert the [patch](../geometrodynamics/bulk/neck_focus.py) with
x = ∫ dℓ/N₀ and Aθ₀ = ∫ B₀ W₀ dℓ from the axis, using 24-point Gaussian
quadrature in static proper distance ℓ. We continue W₀ linearly inside
the static solver's cutoff. All velocities refer to fixed x. The 3b
and 2b slices include one unused outer cell to check the fit domain.

Set the integration clock U to −1/(log R)_t at 3b, then evolve with
U proportional to the axis value of (W/x)R³. Let dt/dλ = U, z = x²/(9U²),
v = U q_t, and G = v₂(0) + 3v₃(0) with fields numbered from one.
Represent q and v as polynomials in z. The exact transformed equations
before truncation are

    dq_n/dλ = v_n + 2n G q_n
    dv_n/dλ = [U² q_tt]_n + (2n+1) G v_n.

The two transport terms account for the moving basis and for rescaling
velocity. With D = 2∂z,

    U² f_x/x = Df/9,    U² f_x g_x = z Df Dg/9,
    U² f_xx = (1 + 2z∂z) Df/9.

Products are convolutions. The axis relation log N = log(W/x) and
its velocity version are imposed on the constant coefficient. The
largest adjustment at 3b in the scaled variables was below 6 × 10⁻⁹.
The lapse equation at the axis is redundant there up to the Hamiltonian
residual. We check both constraints separately. The vortex term dividing
exp(2 log(Nx/W)) − 1 by z needs one extra order of the exponential.

The initial fit uses least squares in the squared radius, subtracting
the innermost value before fitting. All later series coefficients come
from the field equations. The approximation sets input coefficients
above degree p to zero in each evaluation. The influence of the first
omitted coefficient is real. For example z⁵ in Π feeds z⁴ with factor
100/9 in the scaled radial Laplacian. The constraints alone cannot
exclude a missing solution component.

We use DOP853 with relative tolerance 10⁻⁹ and absolute tolerance
10⁻⁵⁰. Each phase uses degrees four and six on both incoming grids,
degree eight on fine and a second degree-six fine run reducing the
maximum λ step from 0.05 to 0.025. All 12 runs reached the end. We
sample the Hamiltonian and momentum series at 33 points from the axis
to 0.1 of the disk radius at entry, every crossing and the reversal.
The divisor is b⁻² + (log N)_t² + (log W)_t² + 3(log R)_t² as in #436.
These are relative errors on a truncated series. The whole-space energy
check ends before this study begins.

At 2b we fit the earlier grid independently at the same polynomial
degree and compare second derivatives in common units. At b/16 the
clock normalization for #437 is T = U/(-v₃ at b/16). The constant
T/U is 1.00114 and 1.00115, respectively. For the late diagnostics
we therefore multiply coefficient n by (T/U)^(2n) before using the 3T
disk. The initial fit uses 3U, about 0.12% smaller than 3T. No later
spatial values enter that fit.

An initial implementation used half the required static three-form
source. It missed the π/2 reversal by 3.61%. In the conventions of
the original RHS, H₀²/2 = 4Q²/R⁶. We corrected the factor, repeated
the runs and checked accelerations against the original solver on a
separate nonstatic profile where the magnetic term is appreciable.
Retaining the extra exponential order in the vortex term changed the
reversal radii by less than 10⁻¹² relatively.

## What enters the no-bounce estimate

The first row below is at 2⁻¹⁹ b. The rest use the four crossings from
there through 2⁻²² b. We use the [polynomial derivative bounds](vortex_characteristic.md)
on the evolved coefficients, including the static background, and
subtract the static metric curvatures for L. The values below are
rounded upward over all six variants of each phase.

| Diagnostic | Phase 0 | Phase π/2 | Sufficient limit at entry |
| --- | ---: | ---: | ---: |
| Initial electric norm ℰ | 9.89 × 10⁻¹¹ | 6.44 × 10⁻¹⁰ | 10⁻⁵ |
| Scaled coefficient derivatives C | 0.469 | 1.101 | 10⁷ |
| Scaled scalar forcing S | 0.000167 | 0.0310 | 10⁸ |
| Spatial cost T L | 0.809 | 0.908 | 100 |
| Electric forcing T HΠ | 3.67 × 10⁻²² | 2.45 × 10⁻²¹ | 10⁻⁵ |

Both phases also pass the axis entry box and the separate 99.999
allowance for T L_rest. The unscaled Π_xx stays near +0.1725 and
−0.07728, respectively. The large geometric derivatives can thus
coexist with small weighted electric curvature. This calculation does
not treat Π as frozen.

The largest relative spread over all variants in the first, second
and fourth rows was 1.73 × 10⁻⁵. On the fine grid, changing degree
from six to four or eight changed those values by less than 3 × 10⁻⁸
relatively. Halving the step cap changed them by less than 10⁻¹².
The incoming grid dominates this comparison. For Π_xx itself the
phase-zero difference between incoming grids reaches 0.049%. None
of these differences is an error enclosure.

## A sufficient series bound suggested by the delay

This part is exploratory. The delay enters the local history in the
combination x²/T in code units. It suggests a useful **conditional
reduction** of the remaining spatial hypotheses. The following
argument needs convergence to the actual fields, including their
derivatives. Smoothness alone does not ensure that.

Keep the starting box and initial electric norm of #438. At every
later smooth slice let y = x²/T, Z = log(W/x) − 3 log R and a = Z_t.
Suppose the following five quantities equal their convergent power
series in y on the 3T disk,

    h = (log N, log(W/x), log R, φ, T a).

Assume the sum over n ≥ 1 of max_i |h_{i,n}| is at most one. Also
assume |φ(t,0)| ≤ 100 exp(0.1 ξ) and that the last two terms of T L
(magnetic and winding) sum to at most one. Then on the temporary
interval of the [characteristic estimate](vortex_characteristic.md),

    C < 721,     S < 11 exp(0.1 ξ),     T L_rest < 32.

**Proof.** On this disk y ≤ 9T ≤ 9 × 10⁻¹⁹. For derivative orders j
from one through four, the bound on the Cartesian tensor of a monomial
in the earlier estimate gives

    Tʲ |Dʲ yⁿ| ≤ (√2/3)ʲ (2n)_j (9T)ⁿ ≤ 144 T,

where the factorial is falling. Indeed (2n)_j ≤ 16 n⁴ and the ratio
of successive n⁴(9T)ⁿ⁻¹ is at most 16·9T. Sum with absolute coefficients.
For a the factor T cancels, giving 144. The drift ∇Z costs one more
derivative and therefore at most 4·144. Absolute coefficient sums
multiply submultiplicatively. With N(t,0) ≤ 0.2 and m ≤ 3, V = m²N²
has coefficient sum at most 9·0.2² exp(2) < 3. Hence C is at most
144(1 + 4 + 3T). The drive V h_c φ has sum at most
3·0.036·101 exp(0.1 ξ), using h_c = 2Qc. This controls its value
and its first three scaled derivatives.

At the axis, T |f_xx| = 2|f₁| ≤ 2 for each of the regular logarithms
and φ. For L one must also subtract the static second derivatives.
The static axis equations in `budgets` bound both by 10⁴ throughout
the #437 parameter box. Thus T L_rest is at most
14(2 + 10⁴ T) + 2√κ + 1 < 32. These strict inequalities suffice in
the same simultaneous first-exit argument as #438.

**What we can check.** For the four late crossings, the largest finite
sum over the retained orders is 0.06461 and 0.13478, respectively
(rounded up). The largest degree-eight contribution is below 3.50 × 10⁻⁸.
The observed |φ| is below 14 and the scaled magnetic and winding sum
below 3 × 10⁻¹⁷. High coefficients can be smaller than the integrator's
absolute tolerance before rescaling. These values motivate a bound.
They cannot exclude a growing tail or a smooth contribution invisible
to the initial samples. The next step is a remainder estimate for the
coupled equations in the delayed time coordinate, with particular
attention to how the first discarded order drives the retained fields.

The [follow-up estimate](vortex_tail.md) bounds this feedback under
explicit analytic entry and low-order hypotheses.

## Reproduction

The archived run reused the four #436 incoming states near 6b and reran
the patch to extract the two slices. The first command replays the series
from the committed slices. The second rebuilds the incoming states from
the launches as well.

```bash
OPENBLAS_NUM_THREADS=1 python -m experiments.closure_ledger.vortex_regularity_probe --out /tmp/regularity
OPENBLAS_NUM_THREADS=1 python -m experiments.closure_ledger.vortex_regularity_probe --from-launch --out /tmp/regularity-full
OPENBLAS_NUM_THREADS=1 python -m pytest -q tests/test_vortex_regularity.py
```
