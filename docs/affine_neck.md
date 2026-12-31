# Does switching the local curvature sign switch a light beam?

[Registration](affine_neck_protocol.md) · [Jacobi solver](../geometrodynamics/bulk/null_beam.py) ·
[Runs and records](../experiments/affine_neck/) · [Tests](../tests/test_affine_neck.py)

**For the registered crossings and affine length b, both phases expand an initially parallel beam on the four-dimensional section
and contract it in the full six-dimensional geometry.** At 175 times the weak
packet energy, the two phases give opposite signs of the section's null Ricci
contraction at the same axis clock reading. The phase with the locally focusing
sign actually gives the slightly *larger* section beam at exit. It gives the
smaller bulk beam. This holds at all three registered crossing times for the
area ordering. Only the central crossing was chosen for opposite signs.

![Peak curvature versus energy, area along each beam and the relative phase effect](../experiments/affine_neck/beam.svg)

The dotted curves use the same static space D without the packet or its
compensator, an extra control. Most of the expansion and contraction is
already there. At this central crossing both pulses reduce the amount of each. The middle panel
overlays the two phases. The right panel resolves their difference.

## How far the result extends

The [independent review of #460](https://github.com/davidmdrpi/geometrodynamics/pull/460#pullrequestreview-6570981535)
explored other lengths and times after registration. For the same length b
at u = 0.30 the minus phase gave more area on **both** screens. At the
central crossing shortening the symmetric half-length below roughly 0.4b
also reversed the section ordering. Very short pencils can even resolve
the local convergence of the plus phase. At earlier crossings both packets
can enhance the background expansion and contraction.

The review also found a section log area difference near −0.00079 at the
central crossing after multiplying the weak difference by 175, close to
−0.00080 here. The weak case has no sign switch. The observations give
no evidence that switching the local sign causes the area contrast. P2
and P3 already hold on the quiet control. The new information is the size
and timing of the changes. The threshold ordering in P1 follows from the
signs and brackets for this scan.

## Where the local sign changes

The [review of #459](https://github.com/davidmdrpi/geometrodynamics/pull/459#pullrequestreview-6568559391)
found the strong sign switch before registration. **P1 replicates it.**
Use the [same inward pair and magnetic adjustment](induced_null.md) on D,
with reference radius b = 0.1 and the positive branch of the exterior
compensator. X multiplies the initial integrated packet energy
2.453119606 × 10⁻⁸. It does not multiply amplitude. The scalar and electric
profiles overlap in one inward shell. Changing the relative electric sign
changes the energy density, so the amplitudes at X = 175 are 0.0445374
and 0.0442310 at equal energy 4.29295931 × 10⁻⁶. Local stresses and
integrated momenta need not match. The minimum remaining fractions of
the adjusted magnetic energy are 0.2534 and 0.2614.

On the axis let u be proper time divided by the initial lapse. Take the
maximum of C = b² Ric₄(k,k) separately for each phase over 0 ≤ u ≤ 0.8.
Use cubic interpolation to locate extrema and measure total time with C > 0.
Values below use 512 cosines.

| X | Peak C plus | Peak C minus | Positive duration plus | Positive duration minus |
|---:|---:|---:|---:|---:|
| 172 | −0.013980 | −0.039742 | 0 | 0 |
| 174 | +0.005920 | −0.021025 | 0.003542 | 0 |
| 175 | +0.016130 | −0.011435 | 0.005800 | 0 |
| 176 | +0.026522 | −0.001682 | 0.007376 | 0 |
| 178 | +0.047877 | +0.018335 | 0.009747 | 0.006230 |

Linear interpolation gives **173.41 in [172,174]** for plus and **176.17
in [176,178]** for minus. These are estimates inside sampled brackets.
The scan cannot exclude other zeros. The positive interval at 175 is much
shorter than the five 0.005 intervals in the earlier weak test.

Use X = 175 and the plus maximum at u* = 0.546191 for both central rays.
There C is **+0.016130 and −0.011932**. The minus maximum occurs a little
later at u = 0.546716. The common clock selects slightly different conformal
crossing times, 0.547231 and 0.547254.

## What travels through the axis

In the round metric exp(2S)(−dt² + dx²) + W² dθ² + R² dΩ₃², continue the
radial ray on the signed meridian x = t − t_axis. The opposite half lies at
azimuth θ + π. Normalize the affine tangent k to unit local frequency at the
crossing. For s = λ/b this gives ds/dt = exp(2S)/(b exp(S_axis)) and s = 0
at the axis. Equal affine ranges need not have equal coordinate endpoints.

Primes below mean d/ds. The angular Killing fields along the ray have lengths
proportional to R and signed W. They obey geodesic deviation. Round symmetry
gives three identical sphere directions and a single circle direction, so the
two tidal eigenvalues a and c satisfy

    a = R″/R,    c = W″/W,    H = b² Ric₆(k,k) = −3a − c,    C = −2a.

The meridian with a great two-sphere is the totally geodesic section of #459.
Reversing its choice of normal changes none of these contractions. To avoid
division by W at the pole, differentiate a quintic spline of R/b along the
ray, evaluate H from the matter sum of squares with the affine tangent, and
use c = −H − 3a. The radial part of the derivative changes sign between
the two halves of the positive-radius chart.

Prepare a twist-free parallel pencil at s = −0.5 with sphere length j and
circle length w both one, both derivatives zero. Propagate to s = +0.5.

    j″ = a j,    w″ = c w,    α = j′/j,    β = w′/w
    A₄ = j²,     θ₄ = 2α,       σ₄² = 0
    A₆ = j³w,    θ₆ = 3α + β,   σ₆² = 3(α − β)²/4

Here A is transverse measure relative to entrance and θ = (log A)′. The
coordinate field W vanishes at the pole. The pencil's w stays positive on
every registered crossing. A zero of either pencil length would stop scoring.

## Why the phase ordering reverses

| Central ray | Plus | Minus | No packet |
|---|---:|---:|---:|
| Section exit area ratio | 1.394917 | 1.393797 | 1.417583 |
| Section exit expansion | +0.630032 | +0.629010 | +0.658229 |
| Integral of C | −0.703006 | −0.701789 | −0.739496 |
| Integral of θ₄²/2 | 0.072974 | 0.072779 | 0.081267 |
| Bulk exit area ratio | 0.362950 | 0.367479 | 0.325424 |
| Bulk exit expansion | −5.125468 | −5.038667 | −6.182965 |
| Integral of H | 0.765977 | 0.763679 | 0.784278 |
| Integral of σ₆² | 3.768736 | 3.699599 | 4.632141 |
| Integral of θ₆²/4 | 0.590755 | 0.575389 | 0.766547 |

**P2 passes.** The brief focusing contribution at the plus crossing does
not outweigh the negative C along the rest of the ray. In fact its integral
is more negative for plus. Both section beams leave expanding.

**P3 passes.** In each screen of dimension d, the exit expansion is minus
the sum of the integrated Ricci, shear squared and θ²/d terms. The matter
sum already constrains the bulk sign. The measured shear accounts for
73.5% and 73.4% of the decrease in bulk expansion, far above the registered
5% threshold. The shear term also accounts for 79.6% of the difference in
exit expansions between phases. These percentages describe Raychaudhuri's
equation, not a partition of packet energy.

**P4 fails.** Minus was predicted to give the larger section area. Instead
the sphere length at exit is 1.181066 for plus and 1.180592 for minus.
The circle length is 0.220305 for plus and 0.223323 for minus. The gain
along the circle more than offsets the small loss along all three sphere
directions. At the central crossing minus gives 0.080% less section area
and 1.25% more bulk area.

| Axis crossing | log(A₄ minus / A₄ plus) | log(A₆ minus / A₆ plus) |
|---|---:|---:|
| u* − 0.02 | −0.001309 | +0.018013 |
| u* | −0.000803 | +0.012401 |
| u* + 0.02 | −0.000212 | +0.008538 |

**P5 passes over the short continuation.** At conformal t = 1.5 the tip
radius divided by b is 0.995738 and 0.995830. The equatorial log circle
changes are +0.003072 and +0.003067. The beam and the neck measure different
things. This test follows an existing neck and cannot determine long-term
stability, confinement of physical observers, or topology change. A useful
next test is to give rays nonzero angular momentum and measure how the
phase contrast and first caustic vary with impact parameter.

## Numerical checks and replay

The 20 runs use 384 and 512 cosines with RK4 steps 0.00025 and 0.0002.
Record the axis at intervals of 0.001 in conformal time and sample constraints
every 0.005 through t = 0.9, extended to 1.5 at X = 175. The two scaled
constraint errors stay below 1.7 × 10⁻⁸, axis mismatch below 5.2 × 10⁻¹²
and the independent axis H discrepancy below 1.5 × 10⁻⁷.

Across the 12 main beams the largest discrepancy between ray and axis C
at the crossing is 1.03 × 10⁻⁵ or less. Replaying the signed coordinate
fields R/b and W/b through the Jacobi solver gives maximum error below
3.4 × 10⁻⁸. Integrated Raychaudhuri residuals are below 2 × 10⁻⁹.
The grid changes in log areas and exit expansions are below 2.8 × 10⁻⁹
and 2.6 × 10⁻⁸. Both grids share the output cadence. Two extra 384-mode
runs halve the output interval at fixed RK4 step, changing the log areas
by less than 3.4 × 10⁻⁷ and the expansions by less than 3.1 × 10⁻⁶.

As a second check, use the coordinate fields alone. Given a solution z of
either Jacobi equation, reduction of order gives the exit length of the
initially parallel solution on [i,f] = [−0.5,0.5] as

    y(f) = z(f) [1/z(i) − z′(i) ∫ᵢᶠ ds/z²].

For z = W/b, smoothness and normalization give z = s + O(s³) near zero.
Use the finite part that continues the smooth solution across zero. Subtract
1/s², interpolate the regular remainder through |s| < 0.015 with a quintic
spline and restore the primitive difference of −1/s, which is −4. This
check uses no matter contraction. Circle exit lengths agree within 1.3 × 10⁻⁶
for the central rays and 1.3 × 10⁻⁵ over the main beams. All checks are
sampled numerical comparisons. They do not bound the continuum error.

From the repository root, rescore the archive, regenerate a separate archive,
redraw the checked-in data and run the focused tests with

```sh
python -m experiments.affine_neck.probe
OPENBLAS_NUM_THREADS=1 python -m experiments.affine_neck.probe --workers 4 --output /tmp/affine-replay
python -m experiments.affine_neck.plot
python -m pytest -q tests/test_affine_neck.py
```

[Records](../experiments/affine_neck/records.jsonl) include the neighbourhood
of the peaks, the continuation every 0.05 and every tenth optical sample
(s, j, w, θ₄, θ₆, σ₆², C, H). The [scores](../experiments/affine_neck/scores.json)
use full-resolution summaries. The dense and no-packet records are additional
checks outside the five registered tests.
