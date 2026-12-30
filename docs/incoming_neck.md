# The launch determines whether incoming phases can move a neck in opposite directions

**With the registered magnetic adjustment, both phases open the neck.**
With the same packet data and an adjustment to the radial metric
instead, the two phases briefly give **opposite displacements**. This
second launch was proposed and tested in the [#457 review](https://github.com/davidmdrpi/geometrodynamics/pull/457#pullrequestreview-6554629033).
Our replay on D is exploratory. The registered negative sign test stands.

The phase difference peaks near 3.177 × 10⁻⁶ in both launches and
vanishes when the scalar and electric fields decouple. What changes
most is the motion common to both phases. This test starts with an
existing vortex neck and establishes neither retention nor topology change.

**Through 2T the circle largely follows its initial slow velocity.**
The higher-flux circle moves 22–24% more at the larger action, contrary
to our prediction. The interval covers less than a quarter of a slow
period on either space. It cannot tell us how much the larger static
action scale protects against later escape.

[Protocol](incoming_neck_protocol.md) ·
[Shell results](../experiments/incoming_neck/results.json) ·
[Exchange comparison](../experiments/incoming_neck/compare.json) ·
[Code](../experiments/incoming_neck/)

![First encounter with a magnetic adjustment and a metric adjustment, then the magnetic return averaged over both compensator signs. Only the middle panel shows an extended phase split.](incoming_neck.svg)

The upper panels use different scales. The lower panels show the phase
difference on one scale. Both first encounters use 192 modes, with
spectral damping for the magnetic trace and none for the metric trace.
The right column averages the two stabilized magnetic returns over
the compensator sign at fixed packet phase. It is a diagnostic average.
All displacements retain the **original** launch radius as zero.

## A local launch with both supporting fluxes fixed

In [#456](flux_activation.md) the tip was already excited, and the
two launches gave the past and future of one geometry. Here both
launches have the same nonzero inward scalar momentum. Time reversal
would make it outward. The packet and geometric perturbations vanish
for conformal distance x < 0.15. The equator is at X = 1.748465966.
Use the [#435](vortex_packet.md) equilibrium D, b = 0.10, and its
original packet mass m = 2.66359323. The independent vortex mass is 30.

With z = (x−0.45)/0.30 and σ = ±1, set

    φ = 0.30 A max(1−z², 0)^10,     φ_t = φ_x,
    Π = 0,                         Π_t = σ m R³ φ_x.

Only the scalar principal part is purely ingoing. Π initially has
velocity alone. Although Π vanishes, the electric combination Π−hφ
is already nonzero **in the shell**. The relative sign changes its
energy derivative. At launch Π_x = 0 and Π_t enters the stress only
through its square. This gives identical pointwise stresses and
momentum. At h = 0 the Π sign is an exact symmetry.

Write S, U and V for the log lapse, circle and sphere perturbations,
N, W and R for the background lapse and radii, and Dₓ = ∂ₓ log(WR³).
Use the regularized incomplete beta function f = I_y(10,10) with
y = clip((x−0.95)/0.40, 0, 1). The support fields start at rest.
The radial momentum constraint at zero initial metric displacement gives

    Dₓ (S_t − kNf) − 4kN f_x = κ φ_x²,
    U_t = V_t = ku,   S_t = κ φ_x²/Dₓ + ks,
    u = Nf,          s = N(f + 4 f_x/Dₓ).

Ratios with zero numerators are extended by zero outside the two
transition regions. On these regions Dₓ is positive. The initial
Hamiltonian reduces to a scalar equation for the supporting Maxwell
potential perturbation δA. Put B₀ = N B and μ² = 1.5². Then

    2E = κ [3φ_x² + N²(μ² + h²/R⁶)φ²],
    δA_x/W = sqrt(B₀² + 2k²u(4s + 6u) − 2E) − B₀.

Indeed the geometric contribution is 4ku S_t + 6k²u² and u φ_x = 0.
The root continuous from the static field keeps the same orientation.
The flux integral ∫δA_x dx increases strictly for k > 0 while the root
is real. Solve for its zero and integrate from the axis. The perturbation
then vanishes at both ends. The other flux q stays fixed throughout.
This is a constrained redistribution of the supporting field. A packet
on a completely unchanged exterior would require a different construction.

At A = 0.004 the shell withdraws 4.60144 × 10⁻⁶ from a half-period
0.0658725531. The compensation requires k = 0.000154032624. Doubling
the integration grid from 8192 cells changes k by less than 10⁻¹⁸.
The magnetic square remains above 99.38% of its original value.
The inward flux ∫WR³ κ φ_x φ_t dx divided by ∫WR³ E dx is 0.662.
Recompute k and δA for the half-amplitude and decoupled controls.
No field is driven after launch. In the continuum the exterior
compensation cannot signal the tip before t = 0.95.

## What reached the tip with the registered magnetic adjustment

On both primary grids through t = 0.12 the absolute log displacement
and rate stayed below 1.6 × 10⁻¹⁴. The packet variables and their rates
were below 4.4 × 10⁻¹¹. The subsequent peak |φ_t| was 0.311 and 0.336
for σ = + and − respectively. Peak |Π−hφ| was 0.000338 and 0.000365.

| First encounter | Peak absolute difference in log radius | Max change of the difference on refinement |
|---|---:|---:|
| A = 0.004 | 3.176401 × 10⁻⁶ | 8.63 × 10⁻¹⁴ |
| A = 0.002 | 7.941810 × 10⁻⁷ | 2.16 × 10⁻¹⁴ |
| A = 0.004, h = 0 | 0 | 0 |

The peak is at t = 0.585 in both coupled runs. Their ratio 3.99959
is consistent with a quadratic response. On [0.30, 0.75] the two
full-amplitude peaks are 89.52 and 91.85 millionths. Both changes
stay positive. There are **zero** qualifying samples of opposite
displacement or rate in this window.

As an exploratory [clock check](../experiments/incoming_neck/clock.json),
integrate exp(S) at the tip and interpolate both trajectories to common
values of proper time divided by the launch lapse. The peak becomes
3.17648 × 10⁻⁶ with the same negative result for both sign tests.
The phase response survives this change of time coordinate.

One null circuit later, on 2X + [0.30, 0.75], both displacements
are negative. The peak phase difference over 2X + [0.15, 0.80] is
2.46392 × 10⁻⁶. The longest run of opposite rates is **one sample**
against five required. The return includes signals from the exterior
compensation. A net negative value here cannot isolate packet trapping.

### Exploratory comparison from the #457 review

[Control data](../experiments/incoming_neck/controls.json) ·
[Launch solver](../experiments/incoming_neck/launch.py) ·
[Replay](../experiments/incoming_neck/controls.py)

Keep φ, φ_t, Π and Π_t as functions of x. Keep the supporting
Maxwell potential **unchanged** out to x = 0.76. Allow the radial log
scale S to vary instead. This changes proper distance and the lapse,
so the proper densities can differ across launches even at fixed
coordinate packet data. Within each construction the
two signs still have identical initial stress. The momentum solution
survives because the new S_x term multiplies U_t + 3V_t, which vanishes
where S_x is nonzero.

The review gave the first-order Hamiltonian equation. We solve it by
an integrating factor. Write

    A = 3κ φ_x²/2,    B = κ N²(μ²+h²/R⁶)φ²/2,
    P = N² [Λ + 2q²/R⁶ + 3F sin²χ/(2R²) + g²/(2W²) + U(g) − 3/R²].
    Dₓ S_x = A + exp(2S) B + (exp(2S)−1) P.

Here A and B denote energy terms local to this calculation. Set y = 1−exp(−2S). Then

    y_x = 2(A+B)/Dₓ + 2(P−A)y/Dₓ,    y(0.15) = 0.

Integrate this linear equation, reconstruct S = −log(1−y)/2 and
multiply S by 1−I_z(10,10), z = clip((x−0.76)/0.19, 0, 1).
In the magnetic root replace 2E by twice the residual
A + exp(2S) B + (exp(2S)−1)P − Dₓ S_x after tapering. Solve again
for total flux, giving k = 0.000154801. The taper cannot reach the
tip in the sign window ending at 0.75.

| Initial adjustment | σ = + range | σ = − range | Longest opposite runs, displacement / rate |
|---|---:|---:|---:|
| Magnetic, registered | +0.099 to +89.52 | +0.103 to +91.85 | 0 / 0 |
| Metric, exploratory | −5.677 to −0.011 | −4.373 to +1.439 | **16 / 13** |

Ranges are changes in log radius in millionths over [0.30, 0.75].
On the metric launch σ = − opens during 0.390–0.465 and 0.550–0.600,
while σ = + contracts throughout the window relative to launch.
The grid comparison applies the same amplitude and refinement margins
to each sign. At half amplitude the counts remain 16 / 13, with the
peak difference reduced to 7.9421 × 10⁻⁷. With h = 0 both counts
and the difference vanish. Both grids pass the quiet-tip and constraint
checks. These windows show a transient sign choice on this background.
Testing the metric launch on another space would require a fresh protocol.

### Which part of the return belongs to the compensator?

The registered magnetic launch takes k positive. Reversing k leaves
the Hamiltonian and total flux unchanged and still satisfies momentum.
On the 192-mode grid the ranges over both phases on 2X + [0.30, 0.75]
are as follows, in millionths of log radius.

| Magnetic launch | Minimum | Maximum |
|---|---:|---:|
| +k | −172.0 | −113.1 |
| −k | +128.4 | +204.6 |
| Half difference, odd in k | −166.8 | −150.2 |
| Mean, even in k | −21.8 | +45.8 |

The large contraction reverses with the compensator. The mean removes
its leading odd contribution. Even powers and interactions can remain.
Reversing k changes the first-encounter displacement by less than
3.3 × 10⁻¹⁵ on both grids. The averaged return changes by at most
2.01 × 10⁻¹¹ on refinement.

### Numerical controls

The static solve has scaled unused-equation residual 1.09 × 10⁻¹¹ and
support sum error 1.86 × 10⁻¹⁰. The dynamical checks use perturbation
equations about this numerical equilibrium. The off-grid residuals
measure the perturbation constraints. They do not enclose continuum error.

Use RK4 and the eight [vortex equations](../geometrodynamics/waves/vortex_energy.py)
with the two transformed metric variables. Sample every 0.005 and
align a separate output at 2X. Reconstruct the original variables on
2(n+13) independent midpoints to check b²|C| and b²|M|. Check |S−U|
at the tip. The limit for the largest of the three is 10⁻⁷.

| Method | Modes and substeps per sample | Worst first encounter | Worst through return, coarse / fine |
|---|---|---:|---:|
| Cosine projection, undamped | 144/6, 192/8 | 3.95 × 10⁻¹⁰ | **0.0122 / 3.94 × 10⁻⁵** |
| Cosine projection, spectral damping | 144/6, 192/8 | 3.53 × 10⁻¹⁰ | 3.09 × 10⁻⁹ / 8.12 × 10⁻¹⁰ |
| Sine-weighted Galerkin | 128/4, 160/5 | 1.64 × 10⁻⁹ | 8.48 × 10⁻⁹ / 4.30 × 10⁻⁹ |

These rows use the registered magnetic launch. **Both undamped cosine
returns fail.** The reviewer reports successful undamped finite
differences. The observed failure is specific to our discretization.
For the repeat subtract 20 (k_j / (2n π/(2X)))²⁴ times each modal
velocity from its acceleration. Doubling 20 to 40 at 144 modes changes
the log radius by at most 2.85 × 10⁻¹³. The other repeat uses the
existing weak spatial operator with damping 5 on its highest mode.
The methods share the source, launch, time stepper and monitor. Their
fine solutions differ over the entire run by at most 9.26 × 10⁻¹¹
in log radius and 5.25 × 10⁻⁹ in its rate. Both reproduce the one-sample
return crossing. Damping is a numerical modification at finite resolution.

In the archive paired arrays use σ = + then −. Fields in the diagnostic
vectors follow the column list from log_tip through electric. The last
three columns are the error vector. The two grid entries are coarse
then fine.

## Net change over a complete exchange and return

This separate [protocol addition](incoming_neck_protocol.md#separate-test-after-reading-the-456-review)
uses the original distributed packet of #435 at phase zero. Here σ
labels the compensating **circle velocity**. This is a different
experiment from the localized shell. Compare D with a second space
at the same b = 0.10 and vortex mass 30. Both flux parameters and
the background parameters that enforce equilibrium change together.
Retune the packet mass on each space. This compares two models and
does not isolate the effect of changing one coupling.

### Static estimate

Follow the [#456 equilibrium equations](flux_activation.md#why-the-two-return-tests-nearly-coincide)
at fixed dimensional q, Λ, M and v until the supporting Maxwell period
returns to its original value. The neighboring solution needs a
larger sigma coefficient F by δ. Resetting F leaves a local deficit
δ(χ′² + 3 sin²χ/R²)/2. Weighted by the lapse and volume on the
half-space, it costs N₀δI/2, where I uses unit lapse at the axis
and N₀ converts to the equatorial clock. Equating this with κ W_E ω J
for a weak packet gives the reviewer's estimate

    J* = N₀ δ I / (2 κ W_E ω).

Use N₀ and I at the neighbor, W_E at the reference, and the mean ω
of the two split frequencies at the reference. This estimate assumes
that the slow swing can take the entire budget. It omits the fast
swing and the evolving stresses of the packet. The neighbor with F
reset needs extra matter to satisfy the constraint.

| Background | q²/b⁴ | Second share | Neighbor b | δ | Static log circle gap | J*/b³ |
|---|---:|---:|---:|---:|---:|---:|
| D | 0.70 | 0.5200 | 0.09885705 | 4.3954 × 10⁻⁸ | 0.05177 | 0.00021888 |
| Higher flux | 0.80 | 0.3353 | 0.09738746 | 1.0716 × 10⁻⁶ | 0.27524 | 0.00675421 |

Halving the pole cutoff and reducing the solver tolerance tenfold
changes J*/b³ by 8.95 × 10⁻⁸ and 1.45 × 10⁻⁷ respectively.
Both [static estimates](../experiments/incoming_neck/rim.json)
reproduce the review to its quoted precision. They concern a first
excursion. The reviewer observed later escapes even below this scale.
The reviewer also continued the lower fold in P. Those unarchived
extensions are outside the two local brackets used here.

### The circle prediction failed for both velocities

The exchanges use [#436](vortex_return.md) and 56 packet basis
functions. For [D](../experiments/incoming_neck/exchange_70.json)
the packet mass is 2.66359 and T = 19.99678. For the
[higher flux](../experiments/incoming_neck/exchange_80.json)
they are 2.97785 and 19.53911. T = π/(ω₂−ω₁) uses the static
conformal clock. All 16 runs pass the #436 checks through 2.25 T.
The largest relative energy defect is 0.000459, local error 8.23 × 10⁻⁸
and energy split error 2.65 × 10⁻¹⁰.

The table gives changes in log tip radius from launch on 60 modes.
The mean is a time average from 1.75 T to 2.25 T. The last column
is the instantaneous scalar fraction of **current** packet energy
from the completed square. The archive also records packet energy
relative to launch, independently of the scalar fraction.

| Space | J/b³ | σ | T | 2T | Mean | Scalar at 2T |
|---|---:|:---:|---:|---:|---:|---:|
| D | 0.0001 | + | −0.002753 | −0.004643 | −0.004632 | 99.81% |
| D | 0.0001 | − | +0.002923 | +0.005072 | +0.005052 | 98.87% |
| Higher flux | 0.0001 | + | −0.002098 | −0.003180 | −0.003165 | 99.39% |
| Higher flux | 0.0001 | − | +0.002226 | +0.003449 | +0.003429 | 99.28% |
| D | 0.001 | + | −0.008204 | −0.013506 | −0.013489 | 97.42% |
| D | 0.001 | − | +0.009920 | +0.017969 | +0.017864 | 91.40% |
| Higher flux | 0.001 | + | −0.006248 | −0.009278 | −0.009242 | 97.36% |
| Higher flux | 0.001 | − | +0.007542 | +0.012014 | +0.011925 | 93.48% |

At J/b³ = 0.001 the peak absolute log circle change through 2T
increases from 0.06198 to 0.07570 for + and from 0.06307 to 0.07801
for −. Peaks use the saved #436 sample times, about 160 per T. Both
increases exceed 0.013, against five times the larger 48-to-60-mode
change of at most 6.53 × 10⁻⁷. The neck excursion at 2T falls by
31–33%. At this size the packet energy at 2T is 99.54–100.70% of
its launch value across the four fine runs.

### Why 2T measures mostly the launch velocity

As an exploratory check, [project the initial velocity](../experiments/incoming_neck/slow.py)
onto the slowest mode with equatorial log circle component one.
For phase zero the two signs have opposite velocities. Keep just the
linear contribution v_s sin(Ω_s t)/Ω_s. It is monotone in magnitude
through 2T on both spaces. This calculation uses no fitted quantities
from the trajectory.

| Space | 2T / slow period | Predicted absolute circle at 2T | Observed peaks | Predicted absolute tip at 2T |
|---|---:|---:|---:|---:|
| D | 0.174 | 0.06238 | 0.06198, 0.06307 | 0.01532 |
| Higher flux | 0.222 | 0.07678 | 0.07570, 0.07801 | 0.01046 |

The [velocity term alone](../experiments/incoming_neck/slow.json)
predicts a 23% larger circle excursion and a 32% smaller neck excursion.
This accounts for the direction and size of the registered discrepancy.
The static estimate concerns a possible later turn or escape. The
reviewer reports later turns on the higher-flux space and escape
on D in longer exploratory runs. We have not replayed those long runs.

**Exploratory interpretation.** The higher-flux circle has further to
move before it reaches its static neighbor. Its peak is 0.275–0.283
of that log gap, versus 1.197–1.218 on D. The peak uses an absolute
value, so this ratio alone cannot establish a crossing on either
side. At the same time the second radial amplitude grows from below
1.2 × 10⁻⁶ at launch to 0.0118 and 0.0170 at 2T there, versus 0.00989
and 0.01669 on D. The slow amplitudes change from 0.03897 to 0.05018
and 0.03149 there, versus 0.03514 to 0.05105 and 0.02672 on D.
These projections use unit circle displacement for normalization.
The projected amplitudes can exchange energy.

### Removing the initial direction of motion

At phase zero the two packet momenta vanish. Reversing σ reverses
all the velocities after the constraint solve and leaves all the
positions fixed. Hence their average at time t measures the part
of the log change even under t → −t. This cancels any linear velocity
bias. It does not remove nonlinear effects of that velocity.

| Space | Even change at 2T, J/b³ = 0.0001 | At 0.001 | Ratio |
|---|---:|---:|---:|
| D | +0.00021426 | +0.00223123 | 10.41 |
| Higher flux | +0.00013422 | +0.00136816 | 10.19 |

Both time-window averages also remain positive. This exploratory
comparison suggests a response of order J underneath much larger
opposite swings. Two sizes and one return cannot establish the
scaling or distinguish a lasting offset from part of a slow oscillation.
The #457 reviewer reports that the even change reverses near 3T and
has a negative first-cycle average in longer exploratory runs at
smaller actions. That observation is outside our archive.

### Static shape check on the higher-flux space

As an exploratory extension, run the [#449 shape calculation](vortex_shapes.md)
on the second background. The [90 sectors](../experiments/incoming_neck/shapes.json)
cover degrees 0–8, circle momenta 0–4 and both mirror signs. Use gauges
1 and 3 with 40 and 50 points respectively. The growth threshold is
0.001 and the frequency cutoff is √((m/W_E)² + 12²), with m here the
circle harmonic. Both calculations match all gauge partners.

Only (degree 1, circle momentum 0, even mirror, 2J = 1) grows.
It is the relative approach of the two necks identified in #449.
Its rate is 0.11580204 and 0.11580201 on the two grids. Both versions
of the imposed antipodal rule exclude it. This clears a finite linear
screen for the static support fields. Higher harmonics, slower growth
and nonradial dynamics of a loaded neck are outside this screen.

**Next test.** Track both radial projections on the higher-flux space
and D for many slow periods, comparing at matched J/J* and elapsed
slow periods.
Distinguish a first outward crossing from later joint growth after the
wave returns. The positive even component should be measured at repeated
returns and against a complete slow cycle before interpreting it as memory.

### Replay

The [shell registration](https://github.com/davidmdrpi/geometrodynamics/commit/9a546c7b8e822a087283886f3d22478fcb6e5309)
and [exchange addition](https://github.com/davidmdrpi/geometrodynamics/commit/90ed2b4c587492f541c9ffee4c33a1524d905ba5)
precede their respective runs. The clock, time-even comparison,
relative circle gap, shape checks and #457 review controls are exploratory.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -m experiments.incoming_neck.probe
python -m experiments.incoming_neck.clock
python -m experiments.incoming_neck.controls
python -m experiments.incoming_neck.slow
MPLBACKEND=Agg python -m experiments.incoming_neck.plot
python -m experiments.incoming_neck.rim
python -m experiments.incoming_neck.exchange
python -m experiments.incoming_neck.compare
python -m experiments.incoming_neck.shapes
python -m pytest -q tests/test_incoming_neck*.py tests/test_flux_activation.py
```
