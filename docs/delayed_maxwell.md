# Phase changes the energy crossing an existing neck

**The effect survives removing the detectors.** On the closed
meridian, reversing the driver phase at equal initial stress sends
an extra **0.0216** or **0.0568 percentage points** of the initial
Maxwell energy through the far cut by $t=4$. The change depends on
where the packet starts. Both signs were seen in the separate
25-delay test with detectors. There a single small change in driver
energy fits the pattern poorly, even with an offset and a timing
adjustment.

These are finite-time numerical measurements for light assumed to
propagate on an induced four-dimensional section. The experiment does
not derive confinement of a six-dimensional Maxwell field to that section.

## A packet on the full meridian

Launch to the right of the neck with no later forcing. Measure
cumulative net outward flow across the left cut, subtracting any
inward flow. At $t=4$ no signal from the initial support could have
reached that cut by going the long way around. These are percentages
of initial wave energy. Changes are percentage points. The energy
control increases the **driver** from X = 100 to 101 at plus phase.

| Center | Time | Plus (%) | Minus (%) | Δ phase | Δ energy |
|---:|---:|---:|---:|---:|---:|
| 0.50 | 4 | 66.61145 | 66.63307 | +0.02162 | −0.03578 |
| 0.85 | 4 | 68.06243 | 68.11922 | +0.05679 | +0.01153 |
| 0.50 | 6 | 66.61567 | 66.63756 | +0.02189 | −0.03596 |
| 0.85 | 6 | 68.08514 | 68.14228 | +0.05714 | +0.01308 |
| 0.50 | 8 | 66.67373 | 66.70276 | +0.02903 | −0.03526 |
| 0.85 | 8 | 68.23130 | 68.29507 | +0.06377 | +0.01415 |

**One closed prediction passed and two failed.** The phase shift
resolves at both centers. We predicted opposite signs. Both shifts
are positive. We also predicted at least 1% reverse flow through
the left cut by $t=8$. The integrated negative part of that current
was zero at both centers for both signs on the fine grid. This
measures the direction of net power, so counterpropagating components
could still be present.

Does extra work on the light explain the increase? At $t=4$ the
change in the collar budget, in points, is

| Center | Left out | Right out | Right in | Collar work | Energy still inside |
|---:|---:|---:|---:|---:|---:|
| 0.50 | +0.02162 | −0.02305 | −0.00054 | +0.01654 | +0.01743 |
| 0.85 | +0.05679 | −0.06762 | −0.00859 | +0.00905 | +0.01128 |

On both grids the incoming energy at right changes little and
the extra work is smaller than the increase of stored energy.
These small budget differences are descriptive. The registered
0.01-point resolution test applies to the net left flux.
The extra leftward output comes with reduced rightward output.
The effect is small and the incident wave is also shaped by the
evolving exterior. These runs do not isolate a local scattering
coefficient of the neck.

### Why the observation window matters

An exploratory check finds inward flow at the **right** cut between
$t=6$ and $8$ of 1.230% (plus) and 1.232% (minus) for center 0.50.
The left-cut prediction cannot be rescued by counting that flow.
There is no source at either cut and the measurements alone cannot
identify the path of the returning energy.

As a second check after seeing the data, integrate the reciprocal
static group speed $1/\sqrt{1-V_{\rm static}/\omega^2}$ along the
exterior between the cuts. The carrier estimate is **8.641** time
units, compared with **11.067** for a complete circuit. Reproduce
with `meridian.static_travel()`. A light front may arrive much
earlier. The finite bandwidth, evolving metric and backscatter make
this estimate a guide to a longer run, not a bound. The next test
should track both cuts through at least a full carrier circuit,
check the background constraints throughout and separate the first
crossing from subsequent returns. This experiment establishes
neither permanent trapping nor long-term stability. Topology is fixed.

## Delay reverses the phase response

On the loaded collar **16 starts give more transmission and eight
give less** when we reverse the driver phase. One is unresolved
at the registered threshold. In the 25 starts from 0 to 2.4, the
rms shift in transmission at $t=8$ is 0.1351 percentage points.
Giving each pulse five time units from its own launch yields 0.1288
points rms, again with both signs. Less observation time for later
pulses cannot by itself explain the reversal.

![Phase and energy responses and predictions at omitted starts](../experiments/delayed_maxwell/arrival.svg)

The following changes are minus less plus at $t=8$, in percentage
points of incident energy. The last column is the change in
transmitted share of detected energy $T/(T+R)$ in points.
The budget is $T+R+E=1+W$.

| Start | Plus through (%) | Δ through | Δ reflected | Δ work | Δ remaining | Δ share |
|---:|---:|---:|---:|---:|---:|---:|
| 0.4 | 64.5146 | +0.2400 | −0.2330 | +0.0112 | +0.0043 | +0.2365 |
| 0.8 | 49.4553 | −0.2347 | +0.2117 | −0.0111 | +0.0119 | −0.2274 |
| 0.9 | 48.2101 | −0.2447 | +0.2361 | −0.0119 | −0.0032 | −0.2438 |
| 1.2 | 36.3556 | +0.1131 | −0.0509 | +0.0113 | −0.0509 | +0.0931 |

The two extrema at 0.4 and 0.9 mostly exchange transmitted and
reflected energy. At 1.2 a decrease in remaining energy also matters.
These are small changes on a large delay dependence of the baseline.

### Can a change of driving energy mimic phase?

Across the 25 starts the phase and energy effects correlate, yet their
shapes differ. At start 0.4 both increase transmission. At 1.2 the
phase change still increases it, but 1% extra energy decreases it
by 0.1910 points. No one multiple of that energy response gets
both signs right.

| Readout | Mean phase (points) | RMS phase | Mean +1% energy | RMS +1% energy | Correlation |
|---|---:|---:|---:|---:|---:|
| Deadline 8 | +0.0410 | 0.1351 | −0.0372 | 0.0963 | 0.426 |
| Age 5 | +0.0352 | 0.1288 | −0.0430 | 0.0984 | 0.376 |

The entries below are RMS prediction error divided by RMS phase
response at the 12 omitted delays. Smaller is better for the mimic.

| Predictor | Deadline 8 | Age 5 |
|---|---:|---:|
| Multiple of the +1% response | 96.73% | 98.04% |
| Multiple of the centered ±1% response | 96.72% | 98.03% |
| Offset, centered energy and timing shift | 74.39% | 75.46% |

**All three delay predictions pass.** Both signs resolve and the RMS
at the deadline exceeds 0.1 points. The first fit misses by more than
50% at the deadline and the three-term fit misses by more than 40%
at both readouts. Refinement changes each error ratio by less than
0.000001. As a post hoc check, allowing the three-term fit to use
all 23 interior points and scoring on those same points still leaves
a minimum relative error of **67.62%** and **69.25%** respectively.
The difference in shape persists even with that advantage.

## Independent checks after registration

The [review](https://github.com/davidmdrpi/geometrodynamics/pull/464#pullrequestreview-6579086890)
recovered both closed phase shifts to the precision shown using a
Fourier solver. It also found **reversals without detectors**. Launching
at 0.8 and reading four time units later gave −0.051 points at center
0.50 and +0.014 at 0.85, confirmed by both solvers. At launch 2.4
the much larger −0.454 at 0.85 still had 31% of the energy inside
the collar at readout. These exploratory delays change the geometry
at launch. They leave the failed prediction for zero delay intact.

How well can the fits recover a known change? Substituting the X = 99
curve for the minus response in the deadline fit gives just **1.11%**
error with the X = 101 predictor alone. The three-term error is 0.54%,
although its centered predictor already uses X = 99. Both are replayed
in [the review controls](../tests/test_delayed_maxwell_controls.py).
The timing column is less reliable. The reviewer found **39.6%**
error for a genuine start shift of 0.002 using our coarse derivative,
almost the 40% decision threshold. Using starts spaced ±0.002 to
estimate the derivative still gave 76% error on phase. These timing
checks are the reviewer's exploratory results.

## How the comparisons work

[Delay protocol](delayed_maxwell_protocol.md) · [Closed protocol](meridian_protocol.md)
· [Code and energy records](../experiments/delayed_maxwell/)
· [Checks](../tests/test_delayed_maxwell.py)

We propagate the same [passive Maxwell harmonic](finite_width.md)
on the four-dimensional section through the existing neck. The two
X = 100 drivers start with the same stress. They differ in the sign
of the electric displacement rate. This is the phase we vary. In both
experiments we sum the energies of two real quadratures of the light.
Its equation and the metric work on any fixed interval $B$ are

$$
u_{tt}=u_{xx}-Vu,\quad V=128\cdot129\,(N/r)^2,\qquad
W_B=\tfrac12\int_0^t\int_B V_t|u|^2\,dx\,dt'.
$$

The energy $E_B$ includes kinetic, gradient and potential terms.
Thus even with closed boundaries the wave energy can change. The
metric evolves independently. No backreaction from the Maxwell probe
is included. The carrier has $q=0.99350$, $\omega\simeq755.30$.

### What the delay fit can distinguish

The collar spans $[-0.30,0.30]$. Each port has unit impedance,
equivalent to an exterior free line with zero potential. Shift the
entire duration-0.4 pulse at the right port. At delay $d$ write
$P(d)=T_{100,+}(d)$ for energy at the left port and use

$$
y=T_{100,-}-P,\quad e=T_{101,+}-P,\quad
c=(T_{101,+}-T_{99,+})/2,\quad
h=[P(d+0.1)-P(d-0.1)]/0.2 .
$$

Fit $y$ by a multiple of $e$, a multiple of $c$, or $a+b c+f h$.
Each least squares fit uses only the phase contrasts at even indices
(13 starts, 11 for the last fit which needs both neighbors).
Evaluate on the 12 odd indices. The reported ratio is
$\mathrm{rms}(y-\hat y)/\mathrm{rms}(y)$ on those 12 starts.
A value of one is the error from predicting zero. The phase contrasts
at odd indices are withheld from fitting. The baseline at those
times is used in the centered timing differences. The
[review of #463](https://github.com/davidmdrpi/geometrodynamics/pull/463#pullrequestreview-6576929999)
had already identified reversals and reported some of these times.
This tests interpolation on a prescribed grid. It gives no statistical
significance or bound on a continuous timing derivative. Changing
spectrum, making large shifts or allowing different adjustments at
each delay could give other results.

### Measuring flux without detectors

We extend the evolving optical potential through the exterior, reflecting
across the equator and both poles. The period on the section cover
is $4L=6.993864$. There is no projection onto an antipodal parity
sector for the radiation. The two initial packets are separate runs,
each of unit initial energy, supported within 0.20 of its center.
Each uses the [registered inward initial velocity](meridian_protocol.md).
This prescription can also excite outward components. All optical
perturbations vanish at launch, so changing the driver leaves each
packet unchanged. Moving the center changes its path and its arrival
time together. It does not reproduce shifting a boundary source.

Define net flow out of the collar at each cut by integrating the
outward power. With lumped mass $m$, stiffness $K$ and superscript
$B$ for the contributions assembled only from collar elements, this
power at shared node $i$ is

$$
p_i=\operatorname{Re}\left[\dot u_i^*
\left(\frac{m_i^B}{m_i}(Ku)_i-(K^Bu)_i\right)\right].
$$

To see the sign, differentiate the collar energy and substitute
$m_i(\ddot u_i+V_i u_i)=-(Ku)_i$. Apart from work the interior terms
cancel, leaving $-p_i$ on each cut. Integrate positive and negative
parts **after** summing quadratures. These are directions of the net
current, which cannot separate simultaneous counterpropagating waves.
For net outward integrals $J_L,J_R$ the two balances are

$$
E_{\rm all}=1+W_{\rm all},\qquad E_B+J_L+J_R=W_B .
$$

The collar starts empty. The earliest possible light crossing at
the left cut by the long exterior route is at least
$4L-1.05-0.30=5.644$ time units from launch. At $t=4$ a net signal
there must have traversed the neck, although the exterior can already
scatter some of it back. By $t=6$ and $8$ both routes need consideration.
The changed initial data and changed environment preclude attributing
a difference between experiments solely to the loads.

## Numerical checks and replay

For the closed experiment the largest sampled energy error was below
$2.06\times10^{-5}$ globally and $4.85\times10^{-6}$ in the
collar. The largest change on refinement over all readouts was below
$1.83\times10^{-5}$ in initial energy units. Refinement changed
the signed left phase contrast by less than $4\times10^{-9}$.
All six contrasts cleared the registered 0.0001 floor and the
fivefold refinement and energy margins.

The same filtered 384/512 mode backgrounds supply both experiments.
We interpolate $\log(N/r)$ with cubic Hermite data every 0.001.
Degree-eight Lobatto elements cover the collar with 80/120 cells.
In the periodic case add 192/288 cells on each side out to the
equator and reflect the mesh to complete the circle. RK4 uses
16/24 steps per 0.001. The tests compare the batched kernel to
the earlier Python solver and check the direction of transport
with a free pulse. Two-grid comparisons and sampled energy balances
are numerical checks. They supply no rigorous continuum bound.

Across all eight dynamical histories the largest sampled constraint
or axis error was $7.66\times10^{-8}$ and the two radius traces
agreed within $2.49\times10^{-10}$ in log units. The loaded energy
budget missed by at most $5.28\times10^{-6}$ and the largest
readout change on refinement was $2.73\times10^{-6}$ in units
of input energy. The original start-zero transmission controls at
$t=6$ agree within $3\times10^{-13}$.

From the checkout with the project dependencies installed, rescore
either archive with

~~~sh
python -m experiments.delayed_maxwell.score ports
python -m experiments.delayed_maxwell.score ring
python -m experiments.delayed_maxwell.plot
~~~

The figure requires Matplotlib. Full regeneration and the small wave
tests use a C++17 compiler named `c++` on Linux. The temporary
shared library is built locally. Use a fresh directory for the histories.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
root=$(mktemp -d)/delay
python -m experiments.delayed_maxwell.background "$root" --workers 4
python -m experiments.delayed_maxwell.ports "$root" --workers 4
python -m experiments.delayed_maxwell.meridian "$root" --workers 4
python -m experiments.delayed_maxwell.score ports --root "$root"
python -m experiments.delayed_maxwell.score ring --root "$root"
python -m pytest -q tests/test_delayed_maxwell.py
~~~
