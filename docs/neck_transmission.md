# Can phase change where light arrives through an existing neck?

[Original test](neck_transmission_protocol.md) · [Two receivers](neck_transmission_receivers.md) ·
[Later exits](neck_transmission_extension.md) · [Code and results](../experiments/neck_transmission/) ·
[Tests](../tests/test_neck_transmission.py)

**In the extended geometric-optics test, changing the phase changes which
side the light exits.** Both phases start the same photon at the same
location with the same direction. At q = 0.99448 both cross the pole near
t = 1.30. The plus ray turns near the far barrier and comes back. The minus
ray escapes to the opposite detector.

![One ray returns at t = 4.575 while the other goes through at 3.157. They separate near the far angular barrier.](../experiments/neck_transmission/passage.svg)

The original prediction failed by t = 2.4. By t = 6, **11 of 3,889 comparable
pairs** had opposite exits. The longest run was exactly the five consecutive
samples required by the [separate extension](neck_transmission_extension.md).
This later test uses a numerical high-frequency filter. The rays are passive,
the neck already exists, and the detectors are local to the same polar collar.

## Which rays switch sides?

| Sampled q range | Count | Plus | Minus |
|---|---:|---|---|
| 0.97602–0.97606 | 3 | Through | Return |
| 0.99444–0.99452 | 5 | Return | Through |
| 0.99926–0.99930 | 3 | Through | Return |

These are sampled points. The five central samples span just 53.6003° to
53.6065° from the inward radial direction. Neither exit is preferred by
one phase across the scan. Among all 4,001 rays, 1,054 went through,
2,856 returned and 91 had no exit by t = 6 for plus. The corresponding
counts for minus are 1,045, 2,869 and 87. Of the returns, **822 and 831
had first crossed the pole**. A timeout does not establish trapping.

The registered middle example at q = 0.99448 crosses at t = 1.29583 and
1.29902. The plus ray gets as far as x ≈ −0.15642, turns and returns
to +0.30 at 4.57479. Minus reaches −0.30 at 3.15708. The dotted line
on the right marks the static barrier. The potential evolves during the
run. Across all 11 switches the exit times change by less than 1.4 × 10⁻⁶
between grids. An independent velocity solver reproduces the middle exits
within 3 × 10⁻⁷. The phase belongs to the driving scalar and electric fields.
The photon probes the resulting geometry.

## What was known and what was tested

The [review of #460](https://github.com/davidmdrpi/geometrodynamics/pull/460#pullrequestreview-6570981535)
showed that the relative areas of two beams can reverse with crossing
time or beam length. It also reported approximate scaling with packet
energy and ten examples of later circle caustics in the minus phase.
An area comparison alone gives no destination.

1. We registered the first outward exit at |x| = 0.30, the caustic and
   continuation tests. After the 384-mode background missed the constraint
   gate, we registered a supplementary 512/640 comparison before measuring
   exits.
2. After seeing the absence of a side switch and the range of angles at
   0.30, we registered the two-hemisphere test on unused surfaces at
   |x| = 0.28 before tracing those rays. It shares the evolving backgrounds.
   Its outcome does not change P1.
3. Higher resolutions and a repeat with the numerical filter of
   [#457](incoming_neck.md) are exploratory. Once filtered backgrounds
   reached t = 6, we registered the late exit comparison before tracing
   rays past 2.4.

## The original exit test

A return means an outward hit at +0.30. Transmission requires an outward
hit at −0.30. Entries are counts through t = 2.4, with 4,001 rays per row.
Fractions weight the original q grid uniformly. They do not measure
probability or integrated energy flux.

| Launch | Through | Returned | Still inside | Through fraction |
|---|---:|---:|---:|---:|
| Static | 1657 | 2000 | 344 | 41.41% |
| Weak, either phase | 1652 | 2000 | 349 | 41.29% |
| Strong plus | 755 | 2034 | 1212 | 18.87% |
| Strong minus | 739 | 2037 | 1225 | 18.47% |
| Matched plus, filtered | 672 | 2046 | 1283 | 16.80% |
| Matched minus, filtered | 666 | 2047 | 1288 | 16.65% |

**P1 fails on refinement.** At 512/640, 2,772 strong directions have
two comparable exits after the time buffer. None switch sides. Through
rays extend to q = 0.97508 for plus and 0.97476 for minus. Returns
begin at 0.99934 and 0.99928. The intervals in between prevent a
direct comparison of final destinations. **P2 fails** because both weak
and strong counts of confirmed switches are zero. **P3 is unscored** on
the registered matched-stress grids. Its filtered repeat also gives zero.

## Two receivers

![The phase curves straddle the receiver boundary over narrow bands. The caustic displacement mostly scales with packet energy.](../experiments/neck_transmission/receivers.svg)

The green bands mark sampled directions with different destinations.
Fix an emitter at x = +0.28, t = 0 and a receiving surface at x = −0.28.
The product chart identifies the three-sphere angular labels on the two
surfaces. Split the receiver by the equator relative to the emitter's
angular position. Fixed-coordinate observers in the two hemispheres
measure opposite signs of cos φ, with φ the accumulated great-circle angle.

| Quantity | Plus | Minus |
|---|---:|---:|
| Incident q | 0.97316 | 0.97316 |
| First pole passage t | 0.851959 | 0.852403 |
| Arrival t | 2.016906 | 2.038462 |
| Unwrapped φ (radians) | 10.932237 | 11.058001 |
| cos φ | −0.063295 | +0.062386 |

The destinations are **7.21° apart**, on opposite sides of a boundary.
At 175 times the weak energy the assignment flips at **16 consecutive
samples**, q = 0.97302 to 0.97332, out of 806 directions meeting the
two-phase arrival and numerical criteria. Their initial angles span
55.890° to 55.916°. The example is the lower median specified in advance.
The weak test gave no qualifying band. Without scalar-electric coupling
the two phase maps coincide to the control tolerance.

The [#460 pair](affine_neck.md) matches integrated energy, but the phase
also changes local stress at launch. The [#457 control](incoming_neck.md)
starts with zero electric displacement and opposite electric velocities.
The scalar, metric and supporting fields agree initially. The electric
velocity enters the initial energy quadratically and the electric momentum
density vanishes. This isolates a relative sign at fixed initial stress,
although the profiles differ from #460. Use X = 150 because the adjusted
magnetic energy would become negative at 175.

That control gives **seven consecutive samples**, q = 0.97164 to 0.97176.
At q = 0.97170 the landing points are 3.17° apart. The registered unfiltered
grid pairs failed the constraint test, so this is supplementary evidence.
The 800/960 repeat resolves the arrivals through t = 2.1, chosen after
inspection. The filtered 384/512 and 512/640 repeats agree over the full
short window. The strong witness reaches the pole well after the brief
sign split of #460 near t = 0.547. The measurements do not identify that
sign split as the cause.

## First radial caustic

Keep the [#460 pencil](affine_neck.md) initially parallel at s = λ/b = −0.5.
Stop at the first circle Jacobi zero with positive sphere length. The
background coordinate W vanishes at the pole even in the static solution.
Its zero is distinct from this caustic.

At axis time u = 0.546191 the zeros occur at s = 0.662814 and 0.665161
(quiet value 0.638284). The minus zero was later at all 31 sampled times.
At u = 0.12 the gap was only 3.98 × 10⁻⁸, below the registered 10⁻⁷ floor.
The other 30 signs resolve. **P4 remains unscored.** The largest sampled
gap was 0.004468 at u = 0.48.

**P5 passes.** The norm of the difference between the strong gaps and
175 times the weak gaps is 4.734% of the strong norm. Both grids agree
within 10⁻⁷ in this ratio. A weak pulse already shifts the caustic without
switching the local curvature sign.

## Equations and checks

Use the six-dimensional round metric of [#459](induced_null.md). The signed
meridian continues through a smooth polar axis on the opposite azimuth.
The momentum about the polar circle is zero. For nonzero conserved momentum
there the local squared energy includes a term proportional to 1/W², so
a regular finite-energy ray cannot reach W = 0. The angular momentum J used
here is along a great circle on the **three-sphere**, whose radius stays
positive. Thus these tests select a particular family of incident directions.

Let F = exp(S)/R. Divide the future null Hamiltonian by J > 0 and write
p = pₓ/J, H = E/J with E the conformal energy. In conformal time,

    H = √(p² + F²)
    dx/dt = p/H,      dp/dt = −F² ∂ₓ log F / H
    dφ/dt = F²/H,     d log H/dt = (F/H)² ∂ₜ log F.

In the static collar F peaks at 5.839693 near x = 0.156907. Initialize
H = max(F_static)/q and choose negative p. The common initial metric gives
sin(incident angle) = q F_static(x_start)/max(F_static). In the static
case q = 1 is the limiting orbit. The solver checks the side of every
completed static exit. In the moving geometry H changes.

Use cubic Hermite interpolation of the metric modes and velocities in t
and cubic splines of log F and its time derivative in |x|. Spatial table
spacing and RK4 ray step are 0.0005 and 0.001 at 384 modes, halved on
finer grids. Accumulate the last equation independently and compare with
the algebraic Hamiltonian. The independent receiver check evaluates the
spatial cosine series directly and integrates v = dx/dt with adaptive DOP853,

    dv/dt = −(1−v²) (∂ₓ log F + v ∂ₜ log F)
    dφ/dt = F √(1−v²).

This changes the ray solver while sharing the same background.
Neither comparison is a rigorous continuum enclosure.

### Resolution matters

Background RK4 takes 4, 5, 6, 8 or 10 substeps per 0.001 at 384, 512,
640, 800 or 960 modes. Check scaled constraints and polar regularity every
0.005. A comparison requires errors below 10⁻⁶ through its own window.

- The original strong pair first fails at 2.295 and 2.355 on 384 modes.
  The 512/640 pair passes through 2.4. Its common reliable interval ends
  at 2.525 for plus and 2.540 for minus. The 512-mode runs alone reach
  3.080 and 3.085 before failure. Increasing resolution does not reliably
  postpone this error.
- The matched launch retains only 7.91% of the adjusted magnetic energy
  density at its minimum. The first 384/512/640 failures occur at 0.825,
  1.485 and 1.975. At 800 modes the peak error stays below 7.5 × 10⁻⁸
  through 2.4. At 960 it grows above the limit before 2.4.
- For the filtered runs subtract 20 times the modal velocity times
  the 24th power of the wavenumber relative to the cutoff, as in
  #457. This modifies the finite-resolution equations. We do not use
  these results to reclassify failed unfiltered runs.

## What the longer run establishes

The filtered strong backgrounds reach t = 6 on both grids. The worst
sampled constraint or regularity error is below 4.5 × 10⁻⁷. The largest
disagreement in log tip radius or equatorial log circle is below 2.4 × 10⁻¹⁰.
The tip stays within 2% of b at all sampled times. At the end, R_tip/b
is 0.998925 and 0.998984. The equatorial circle has grown by about 1.9%
in both runs. The late maps count the first exit, even though a photon in
a closed space can return later.

Three extra controls check this interpretation.

- Doubling the filter coefficient to 40 on 384 modes preserves all 8,002
  exit classifications, including timeouts. The largest change in an exit
  time is below 3.2 × 10⁻⁹.
- With h = 0, reversing the electric sign leaves the filtered exit maps
  unchanged through t = 6.
- With equal initial stress at X = 150 the filtered constraints fail near
  the first return, at 3.91 and 3.99 on 384 and 512 modes. A separate
  comparison to 3.8 gives no switches among 3,843 comparable pairs.
  The first scratch driver tried to trace rays past the stopped background.
  Those results were discarded. The replay saves only computed modes and
  checks coverage before tracing. The late side switch for #460 cannot
  yet be ascribed to phase alone at identical initial stress.

**The continuation is finite.** The sampled geometry remains regular over
this interval. The drift in the circle and stability of the opposite-energy
modes over longer times remain open. The logarithmic radii and fixed polar
boundary conditions keep the topology fixed wherever this chart is regular.
Crossing the pole and crossing a caustic change neither the topology nor
the supporting flux. This test addresses neither handle creation nor
destruction. Finite wavelengths, nonzero polar angular momentum,
backreaction of the light and nonspherical stability remain open.

## Independent checks and follow-up

The [review of #461](https://github.com/davidmdrpi/geometrodynamics/pull/461#pullrequestreview-6576053236)
reproduced the archived results and found the same strong exits at
640 modes. The review's finer scan puts the central switch width near
0.000093 in q. This is 4.6 grid spacings, so success on the five-point
test depends on grid alignment. The t = 6 deadline also sets one edge.

These additional numbers are the reviewer's exploratory comparisons.
At X = 175, 1% extra driver energy at fixed phase changed two late
exits, against 11 for a sign reversal. At equal stress and X = 100,
the review found three phase switches near q = 0.99350 over a width
of roughly 0.000063. A 1% energy increase changed six exits there.
Near a barrier, changing the exit alone need not distinguish phase
from ordinary sensitivity to energy.

The [independent spatial evolution](equal_stress.md) subsequently reached
t = 6 at equal stress and X = 150. The [finite-pulse experiment](finite_width.md)
uses X = 100 and a same-phase X = 101 control.

## Replay

From the repository root, use an unused scratch directory for the full
calculation. It retains the backgrounds and all individual rays.

```sh
OPENBLAS_NUM_THREADS=1 python -m experiments.neck_transmission.probe /tmp/neck-replay --workers 4
OPENBLAS_NUM_THREADS=1 python -m experiments.neck_transmission.probe /tmp/neck-replay --cached --compact
python -m experiments.neck_transmission.plot
python -m pytest -q tests/test_neck_transmission.py tests/test_affine_neck.py
```

The [compact archive](../experiments/neck_transmission/results.json) contains
the repeated primary measurements after a workspace reset during publication.
The report also records the first run's exploratory resolution checks.
The full replay writes additional comparisons and raw arrays to scratch.
The plot reads the compact archive. In exit ranges −1 means through and
+1 means return. In angular comparisons the sign refers to cos φ for plus.
Raw ray columns are side, exit time, first pole time, unwrapped angle,
ratio of conformal energies and maximum log energy residual. Missing events
use time −1. For a comparison, `passed` tests the five-point condition,
including in controls where a negative answer is expected. Null means
the numerical checks do not support a verdict.
