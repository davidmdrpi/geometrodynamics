# Phase and 1% energy changes give the same final classes

**A nearer launch amplifies the first difference. The farther launch
preserves it on the first return and reverses it on the second.**
Both 1% changes of driver energy also amplify at 0.50 and reverse
at 0.85, where they reverse one return earlier. Both
registered predictions pass. One contrast reverses, and there is no
common sustained amplification. These are results at specified times
on the closed meridian, with no intervening injection or detector.

The primary observable is cumulative energy flowing left at $x=-0.30$,
subtracting inward flow. Each entry is the difference between the minus
and plus drivers at equal initial stress, in percentage points of the
initial light energy.

| Launch center | At 4 | At 15.067 | At 26.134 | Change in first return interval | Change in second |
|---|---:|---:|---:|---:|---:|
| 0.50 | +0.02162 | +0.72760 | +0.84274 | +0.70598 | +0.11514 |
| 0.85 | +0.05679 | +0.06320 | −0.19396 | +0.00641 | −0.25716 |

For center 0.50 the contrasts are about 34 and 39 times the first one,
but the first denominator is small. The second gain over the preceding
readout is only 15.8%, below the registered 25% criterion. For 0.85
the first return has ratio 1.11, followed by −3.42. Neither launch
shows a universal gain per circuit. The signs also hold at 25.134.
The intermediate classification for 0.85 is timing sensitive. At
14.067 and 16.067 its phase differences are +0.18987 and +0.10846
points, both larger than the +0.06320 between them. At 0.85
all plotted samples after 21.85 through the endpoint are negative.

![Time evolution of net energy, charge in the far half and inward flow](../experiments/maxwell_returns/returns.svg)

The first two panels are minus less plus in percentage points of the
corresponding initial quantity. The last averages the phases. Lines
sample every 0.025 plus the exact decision times. Dots mark the three
primary readouts.

### Evidence for repeated encounters

Energy entering through the left and right cuts in each return
interval, in percent of the initial pulse, shown as left / right.

| Center | First, plus | First, minus | Second, plus | Second, minus |
|---|---:|---:|---:|---:|
| 0.50 | 7.54 / 63.58 | 7.25 / 64.30 | 7.06 / 50.76 | 6.82 / 51.29 |
| 0.85 | 4.12 / 65.28 | 4.15 / 65.24 | 2.96 / 55.49 | 2.90 / 55.35 |

The 1% return threshold is exceeded separately for each sign and
window. The exterior already alters the input. For instance at 0.50
the extra right-side inflow in the first interval is about 0.71
points. This is comparable to the increase of the leftward contrast.
The experiment measures the whole evolving circuit. It cannot assign
a gain to an isolated throat with the incident state held fixed.

### Transport and occupancy can have opposite signs

Changes at the last readout in percentage points. Charge is normalized
by the initial signed quadrature pairing defined below.

| Center | Net energy at pole | Net charge at pole | Net charge at opposite pole | Charge in far half |
|---|---:|---:|---:|---:|
| 0.50 | +1.40622 | +1.41087 | +0.86631 | +0.54456 |
| 0.85 | −0.12391 | −0.13363 | −0.45376 | +0.32012 |

For 0.85 the original pole passed less charge leftward, but the
opposite pole let even less leave the far half. That is why the
far half can hold more despite the reversal. For 0.50 the charge
difference in the far half was −0.31137 points one time unit earlier.
There is no evidence of a permanent deposit. The reversal also
appears in the conserved current through the far cut (−0.15440
points at 0.85, versus +0.82132 at 0.50). The effect therefore
survives removing metric work from the balance law.

### Energy controls and work

Change the plus driver's initial energy alone. These are shifts
relative to the unmodified plus run, in the same percentage points
as the primary measurement.

| Center | Driver energy | At 4 | At 15.067 | At 26.134 |
|---|---:|---:|---:|---:|
| 0.50 | +1% | −0.03578 | −0.62787 | −1.24211 |
| 0.50 | −1% | +0.03462 | +0.63222 | +1.22841 |
| 0.85 | +1% | +0.01153 | −0.24703 | −0.56511 |
| 0.85 | −1% | −0.01153 | +0.24503 | +1.54588 |

Following the [review](https://github.com/davidmdrpi/geometrodynamics/pull/465#pullrequestreview-6580449522),
apply the same thresholds to each control relative to its own signed
first contrast. This additional comparison is exploratory.

| Change | 0.50 at returns 1 / 2 | 0.85 at returns 1 / 2 | Sustained at 0.50 |
|---|---|---|---|
| Phase flip | amplified / amplified | preserved / reversed | no |
| +1% energy | amplified / amplified | reversed / reversed | yes |
| −1% energy | amplified / amplified | reversed / reversed | yes |

Both energy controls would pass both predictions too. At 0.50 they
grow by factors of 1.98 and 1.94 on the second return. A final class
alone cannot identify the cause. At 0.85 the intermediate readout
distinguishes the changes at the specified time.

At 0.50, lowering the driver energy imitates a substantial part of
the phase effect. At 0.85 the last response is asymmetric even for
these small changes. A linear calibration from the first crossing
would be misleading. At the last readout both phase shifts are
smaller in magnitude than either 1% control.

The metric also does work on the probe. At 26.134 the plus and
minus waves retain 100.15909% and 100.04064% of their launch
energy for 0.50, and 99.99725% and 99.91701% for 0.85. In each
case the excess or loss equals the integrated metric work within
the errors below. No feedback from the light is included. Neither
nonlinear stability nor a change of topology is tested.

## What counts as redistribution on a circle?

[Protocol](maxwell_returns_protocol.md) · [Solver and records](../experiments/maxwell_returns/)
· [Tests](../tests/test_maxwell_returns.py) · [First crossing](delayed_maxwell.md)

Launch the same two unit-energy Maxwell packets separately, at $t=0$,
from $x=0.50$ or $0.85$, toward $x=0$. Compare the X = 100 minus
driver with the plus driver at equal initial stress. The light does
not influence either geometry. No light is injected subsequently.
The two-sphere at the pole stays finite. The induced four-dimensional
section is periodic in $x$, with period $4L=6.993864$.

Three measurements answer different questions.

1. **Net energy through the cut.** Integrate leftward power
   $\mathrm{Re}(u_t^*u_x)$ at $-0.30$, including negative contributions.
   This continues the earlier measurement. During a return an inward
   pulse subtracts from the total even before it reaches the pole.
2. **Net passage through the pole.** Repeat at the middle of the neck,
   $x=0$. The intervening region can store energy and the geometry
   can do work there. At either surface energy transported more than
   once is counted more than once.
3. **Where the wave is now.** A conserved signed quantity distinguishes
   circulation around the circle from a persistent left-right imbalance.
   It also gives a transport test independent of adding up metric work.

### A conserved current for the two quadratures

Write $u$ for the two real Maxwell solutions combined as a complex
amplitude. Both feel the same real potential $V=128\cdot129\,(N/r)^2$.
The usual canonical energy obeys
$\dot E=\tfrac12\int V_t |u|^2\,dx$ on the circle. In contrast, set

$$
q=-\operatorname{Im}(u^*u_t),\qquad j=-\operatorname{Im}(u^*u_x).
$$

Using $u_{tt}=u_{xx}-Vu$ gives $\partial_t q=\partial_x j$.
Both the velocity square and the potential term are real and drop
out. For $u=\exp[-i(kx+\omega t)]$, $k,\omega>0$, the leftward
current is positive and $q=\omega$. Normalize all charge observables
by $Q_0=\int q(0,x)\,dx$. For the cumulative current $C(x)$ and
the charge $H$ in the initially empty half, this gives

$$
C(x)=Q_0^{-1}\int_0^t j(s,x)\,ds,\qquad
H=Q_0^{-1}\int_{-2L}^0 q\,dx=C(0)-C(-2L).
$$

Thus a large contrast in $C(0)$ can coexist with little difference
in $H$ if the same contrast also crosses the other pole. This is
the symplectic pairing of the two quadratures. Its local density
can have either sign. It gives no quantization rule or probability
interpretation. The metric still affects its motion.

### Return windows and uncertainty

The review of [#464](https://github.com/davidmdrpi/geometrodynamics/pull/464#pullrequestreview-6579086890)
showed why timing matters. A later launch can reverse the first
contrast even without detectors. Here we follow each original launch
continuously, with neither a restart nor a repetition of the driving
history. The reference times are $4+n\,11.067$ from the static
carrier estimate. The modulated pulse need not return at those
times. In each interval we sum the inward parts of the currents
at the two collar faces, taking the sign **after** adding quadrature
powers. Those parts measure net inflow. They cannot decompose
simultaneous waves or identify a unique path.

At each surface divide the cumulative phase contrast by its own
first contrast. Ratios below −0.25 reverse the sign, ratios between
−0.25 and +0.25 mean near cancellation, then come partial cancellation
up to 0.75, preservation up to 1.25 and amplification above that.
A reversal can be larger in magnitude than the original signal.
For each boundary $b$ test the linear combination $D(t)-bD(4)$
on both grids and apply the [registered margins](maxwell_returns_protocol.md).
A sign or change of class near a margin is left undecided.
A two-grid check cannot certify the continuum error.

## Numerical method

The independent wave solver uses a uniform periodic grid with
6,144 and 8,192 sites and a centered 24th-order Laplacian. The
background solver supplies $\log(N/r)$ and its time derivative in
cosine modes. Reflect the quarter-period potential and interpolate
$V$ by a cubic Hermite polynomial on each step of size $h=0.001$.
The code reuses the initial packet formula with the new grid's
energy normalization.

Write $s=(t-t_0)/h$, $V=\sum_{r=0}^3 V_r s^r$ and $u=\sum_j u_j s^j$.
Start with $u_0=u(t_0)$ and $u_1=h u_t(t_0)$. Compute through $u_{24}$ by

$$
(j+1)(j+2)u_{j+2}
=h^2\left(D_{xx}u_j-\sum_{r=0}^{\min(3,j)}V_r u_{j-r}\right).
$$

Evaluate the polynomial and its derivative at the endpoint.
The cut traces use a 25-point local interpolant in space, with
8/16 Gauss points in time. Global work uses Simpson quadrature.
The half-ring integral uses integrated spatial interpolation,
independently of the currents. Energy uses the symmetric discrete
Laplacian. Both wave grids share the time step. The comparison with
#464 also changes the time integrator, interpolation and spatial
discretization. The time series order does not apply to errors in
the reconstructed potential.

### A failed history and a refinement

The [original RK4 runs](../experiments/maxwell_returns/rk4.json)
support the first return only. At 384 modes the first bad sample
for both phases is at 20.465. At 512 modes the minus phase fails
at 25.025. We retain every valid prefix and exclude incomplete
windows. With only that archive the reversal prediction is undecided.

The [refined runs](../experiments/maxwell_returns/returns.json)
use the eighth-order DOP853 weights at fixed step 0.001 for the
geometry. All eight backgrounds finish with the original filter,
thresholds and sampling. Maximum errors over phases and controls
are in fractional units.

| Check | Maximum, rounded up | Required below |
|---|---:|---:|
| Constraint and axis monitors | 5.29e−8 | 1e−6 |
| Log radii on the two grids | 2.54e−12 | 0.001 |
| Change of sampled wave quantities between grids | 1.70e−8 | 0.0005 |
| Replay of #464 at 4 and 8 where available | 4.93e−6 | 0.0001 |
| Energy less initial energy and work | 2.91e−11 | 0.00015 |
| Total charge change | 4.33e−13 | 0.00015 |
| Half-ring charge balance | 1.75e−11 | 0.00015 |

The last three are running maxima at every wave step. Small balance
errors alone do not bound phase errors. In particular, the grid
comparison cannot detect a common time discretization bias.

## Reproduction

From the repository root, replay both archives and regenerate the
figure from the sampled timeline.

```sh
python -m experiments.maxwell_returns.score --archive rk4.json
python -m experiments.maxwell_returns.score
python -m experiments.maxwell_returns.plot
python -m pytest -q tests/test_maxwell_returns.py
```

For the full runs use a C++17 compiler on Linux and several GB
of scratch space. Reduce the worker counts for less memory.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
base=$(mktemp -d)
python -m experiments.maxwell_returns.history "$base" --workers 4
python -m experiments.maxwell_returns.run "$base" --workers 3
python -m experiments.maxwell_returns.score --root "$base" --archive rk4.json
fine=$(mktemp -d)
python -m experiments.maxwell_returns.history "$fine" --refine --workers 4
python -m experiments.maxwell_returns.run "$fine" --workers 3
python -m experiments.maxwell_returns.score --root "$fine"
python -m experiments.maxwell_returns.plot --root "$fine"
```
