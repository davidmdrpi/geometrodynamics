# The vortex neck opens, reverses and contracts at high curvature

[Registration](vortex_opening_protocol.md) · [Previous experiment](vortex_return.md) ·
[Geometry](../geometrodynamics/bulk/neck_opening.py) ·
[Probe](../experiments/closure_ledger/vortex_opening_probe.py) ·
[Data](../experiments/closure_ledger/runs/20261226_vortex_opening_probe/probe.json) ·
[Tests](../tests/test_vortex_opening.py)

**The opening is transient in both contracting launches.** With higher-order
integration from the same initial data, the tip reaches about 14.7 times its
initial radius and reverses. Both grid pairs resolve contraction back to 3b.
Curvature there is more than 10¹⁴ times its value at the outward crossing
of the same radius. This is strong evidence of physical contraction. The
evolutions lose accuracy before they can distinguish a singularity from a
later bounce. A separate finite-difference solver, used in the review, gives the
same peak and follows the contraction to b/4 without a bounce
([below](#a-separate-solver)).

The tip does not stay a neck. It passes the equatorial sphere at about 10b, so at
the peak it is the widest sphere and the equator the narrowest.

The [registered](vortex_opening_protocol.md) questions concern growth through
4b and 8b and the rate at 4b. The turnover and subsequent contraction are
exploratory. The original checkpoints alone resolve 4b in both phases and
8b only at phase zero. The figure and table use the refined incoming solutions.

![Tip radius against elapsed proper time and curvature against radius, with both packet phases nearly coincident](vortex_opening.svg)

The dots mark the last common verified crossing. The horizontal axis on the
right follows the opening to the right and contraction back to the left.
The near overlap is striking given the offset in coordinate times. Only two
phases were tested.

## What the axis observer measures

Use the previous round, reflection-even, untwisted vortex with b = 0.1,
J/b³ = 0.01, negative compensating velocity and T = 19.9968. The clock
starts here at the first doubling. For the metric
N²(−dt² + dx²) + W²dθ² + R²dΩ₃² the physical tip radius is R at W = 0
and dτ = N(t,0)dt. The rate dR/dτ measures a changing sphere radius.
Areal radius can change faster than light without local superluminal motion.

| Crossing | Δτ/b, phase 0 | Δτ/b, π/2 | dR/dτ, phase 0 | dR/dτ, π/2 | b⁴K, phase 0 | b⁴K, π/2 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 2b outward | 0 | 0 | 0.518 | 0.518 | 27.44 | 27.48 |
| 4b outward | 1.9894 | 1.9890 | 1.678 | 1.678 | 26.80 | 26.87 |
| 8b outward | 3.5410 | 3.5399 | 3.722 | 3.725 | 34.60 | 34.69 |
| Peak | 4.8427 | 4.8398 | 0 | 0 | 1.809·10⁶ | 1.797·10⁶ |
| 8b inward | 4.8683 | 4.8654 | −2762 | −2760 | 7.438·10¹¹ | 7.422·10¹¹ |
| 3b inward | 4.8694 | 4.8665 | −9521 | −9532 | 4.252·10¹⁵ | 4.272·10¹⁵ |

Each replay has positive rate at every step from doubling through 8b.
The rate more than triples by 4b. Peak R/b is 14.7056 and 14.6983 at
t/T = 1.90098 and 1.87955 respectively. From the peak to 3b takes only
0.0267b and 0.0268b of tip proper time. The lapse is about 0.0116 at the
peak, so coordinate time alone gives a misleading impression of this interval.
This also explains why these runs do not settle the detector return at 2T.

## What the rest of the space does

The equatorial sphere starts at 10b. These values are for phase 0 on 96 nodes. Phase
π/2 agrees to about 0.2%.

| Tip radius / b | Equatorial sphere / b | Equatorial circle / initial |
| --- | ---: | ---: |
| 2, outward | 10.1 | 0.81 |
| 12, outward | 10.6 | 0.69 |
| 14.7, peak | 12.0 | 0.27 |
| 8, inward | 8.2 | 0.21 |
| 3, inward | 7.4 | 0.21 |

After the peak the equatorial sphere shrinks too, but much less than the tip. In the
separate solver it stays near 7.3b while the tip goes from b to b/4. On these time
slices the tip collapses first. Whether the equator follows is open.

*Added later:* The equatorial circle becomes shorter here than the limit below which a
wave around it grows in a space at rest. A [test of small bumps and
waves](vortex_shapes.md#do-the-later-tests-stay-round) leaves open whether this run stays round.

## How large must the packet be?

Review runs changed only the packet size, at phase 0 with negative circle velocity.
The neck doubles for J/b³ = 0.008, 0.0085, 0.009 and 0.01. From 0.002 to 0.007 it does
not open. The circle turns around and doubles instead, between 3.8 T and 6.7 T. These
are single exploratory runs on 60 nodes whose residuals pass 10⁻⁶ before the end, so
the range 0.007 to 0.008 is a guide. They are not in the archive.

## A curvature check independent of the time coordinate

K denotes the six-dimensional Kretschmann scalar. In an orthonormal frame
let B be the base sectional curvature, H(f) = Hess(f)/f on the base,
M = −∇W·∇R/(WR) and A = (1 − ∇R·∇R)/R². Counting the warped-product
planes gives

    K/4 = B² + Q(H(W)) + 3 Q(H(R)) + 3 M² + 3 A²
    Q(H) = H₀₀² + H₁₁² − 2 H₀₁².

Use the evolution equations for second time derivatives. Extrapolate the
smooth invariants to the regular axis. The minus sign in Q matters in the
bulk. At a smooth axis W is odd in radial distance, N and R are even and
elementary flatness gives W_x = N there. Thus H(W)₀₁ and H(R)₀₁ vanish
in the limit. Also R_x = 0, giving an independent lower bound

    b⁴K_tip ≥ 12 [(1 + (dR/dτ)²)/(R/b)²]².

At 3b inward the bound alone exceeds 1.2·10¹⁵ in each phase. The observed
growth cannot come just from a small lapse. At the peak the bound is weak
since dR/dτ vanishes, yet b⁴K already exceeds a million. The sampled
tip minimum is about 26.4–26.5 near 3b outward. The maximum sampled bulk
|b⁴K| at the peak is about 2.9–3.0 million.

As a separate implementation check, contract the metric to the Ricci scalar
and compare with the matter trace, including the winding gradient, scalar and
massive form. Both three-form strengths are traceless in six dimensions.
Through 3b inward the largest sampled absolute b² trace mismatch is below
5·10⁻⁷ and the relative error in the axis identity for A is below 10⁻⁹.
These checks share the evolution equations and cannot detect every common error.

## Where both future expansions become negative

For compact circle × three-sphere orbits let P = log(W R³).
The two future normals N⁻¹(∂t ± ∂x) have inner product −2 and
expansions θ± = (P_t ± P_x)/N. Both negative means future trapped,
both positive means past trapped. The orbit degenerates at the axis.
At the equator reflection sets P_x = 0, so the two expansions there
change sign together.

- At the restart a future-trapped band already meets the equator. It
  disappears near t/T = 1.729 and 1.722 respectively. Both equatorial
  expansions are positive at doubling.
- A future-trapped band reappears at the equator near 1.826 and 1.804,
  before the maximum radius. The first sampled trapped points within
  background distance ℓ ≤ b occur near 1.918 and 1.896, after the maximum.
- At the peak, the points bracketing ℓ = b/2 have opposite signs. By
  8b inward both expansions are negative on both neighbouring points in
  all four replays. No second disconnected trapped band is resolved.

These are sampled signs in a fixed background radial coordinate. The
location of a marginal orbit is bracketed only to the grid and sampling
precision. Compact space has no prescribed asymptotic exterior here.
These observations establish neither an event horizon nor geodesic
incompleteness.

## Why the incoming integration matters

Both methods use the same eight evolving fields, charge, constraint solve,
initial velocity, checkpoint time and explicit continuation. No smoothing,
constraint projection or adjustment of the matter is used. Each grid
reconstructs its own last saved sample before log(R/b) = 0.13.

| Phase | Nodes | Original Radau IIA step ceiling | Fifth-order replay ceiling | Continuation ceiling |
| --- | --- | --- | --- | --- |
| 0 | 80, 96 | 0.018, 0.014 | 0.036, 0.029 | 0.002, 0.0012 |
| π/2 | 112, 128 | 0.012, 0.010 | 0.025, 0.021 | 0.0011, 0.0008 |

The original third-order checkpoints reproduce doubling. The energy test
then fails at R/b ≈ 9.29 and 11.83 for phase zero, 6.26 and 7.47 for π/2.
Small local residuals alone are insufficient. The integrated constraint
computed by parts uses a regular-axis boundary value. With s and w the
perturbations of log N and log W, the sensitivity to axis mismatch scales
as 2 N₀(0) R_tip³ [exp(w − s) − 1]. For example, in a failed 96-node
pilot tail at 14.66b, the defect was −3.84% of the original packet scale,
direct quadrature gave −0.074% and the boundary estimate alone was −3.64%.
This tail motivated the higher-order incoming replay. We retain both
integral checks with the original 2% ceiling.

The replay uses three-stage Radau IIA, iterating the full nonlinear
acceleration with a fixed background Jacobian. The correction target is
10⁻¹⁰. Two high-resolution pilots stalled near roundoff. At iteration 20
we accept a correction below 2·10⁻⁹, recording the worst accepted value.
The explicit continuation uses RK4 with an additional step ceiling
0.0025/max(0.1, max |∂t(s,w,r)|), where r is the log radius perturbation.
Accumulate proper time by trapezoids. Interpolate crossings between
adjacent steps. For turnover, bracket the sign change of dR/dτ, compare
peak radius instead of a relative error at zero rate and require a
subsequent inward crossing of 14b.

Every step includes a constraint check with 14 additional nodes. Through
3b inward the largest replay defect in the local or axis tests is below
8.7·10⁻⁷, and the two integrated defects stay below 0.36% of the initial
packet scale. Doubling shifts by less than 0.000002 T from the previous
study. Over the matched events, relative differences in elapsed time and
rate or peak radius stay below 0.000002 and in tip K below 0.00006.
These are differences under joint spatial and temporal refinement. They
cannot bound a shared systematic error.

### A separate solver

The review wrote a second radial evolution with finite differences on a stretched
grid, explicit RK4 and light dissipation. It runs from t = 0 without a restart and
shares only the field equations, the background and the launch data. It is exploratory
and not in the repository. For phase 0 with 240 cells it gives a peak of 14.7056b at
1.90100 T, and 14.6983b for phase π/2 with 160 cells.

| R/b inward, phase 0 | dR/dτ | b⁴K |
| ---: | ---: | ---: |
| 3 | −9,526 | 4.27·10¹⁵ |
| 1 | −36,460 | 7.42·10¹⁹ |
| 1/4 | −198,000 | 1.65·10²⁵ |

Each row is the first step past the radius. The residuals pass the limits of this
study below 3b and are large by b/4, so this does not prove a singularity.

Each CSV includes the first rejected step. The JSON gives cumulative
maxima through each event and the last verified sequence for each pair.
The CSV clock starts at the checkpoint. Subtract the interpolated doubling
time from that clock to reproduce the table. The final threshold crossing
is sensitive to numerical roundoff. Only the common verified interval
enters the figure.

The next useful test is a near-axis evolution that rescales the shrinking
proper-time interval and checks the invariant growth with an independent
radial discretization. No assumption about the fate at zero radius,
nonradial stability, or emergence of a quantum measurement law enters here.

```bash
OPENBLAS_NUM_THREADS=1 python -m experiments.closure_ledger.vortex_opening_probe --out /tmp/vortex-opening
OPENBLAS_NUM_THREADS=1 python -m pytest -q tests/test_vortex_opening.py
python -m experiments.closure_ledger.plot_vortex_opening
```
