# How long does the supported throat trajectory agree under time refinement?

[Protocol](https://github.com/davidmdrpi/geometrodynamics/commit/788747618d9b4d68be61845d88b508114ebe4014) · [Adaptive integrator](../experiments/closure_ledger/antipodal_network/temporal_neck.inc) · [Run summaries and comparisons](../experiments/closure_ledger/runs/20261220_temporal_neck/temporal.json) · [Error histories](../experiments/closure_ledger/runs/20261220_temporal_neck/history.csv)

**On 64 and 128 axial panels, both waist conditions pass the temporal comparison through time 8.** At time 25 the first 64-panel comparison fails. A tighter follow-up reduces the last impulse differences to 0.049% and 0.052% and passes the joint radius and impulse check. Only the 64-panel grid was evolved that far. The stronger localization at the free waist persists under time refinement, with a clear dependence on axial resolution.

## Two sources of time error

In the [live logarithmic experiment](log_neck.md), halving the step at 128 panels changed the time-25 radial impulse history by 19.75% of its peak for a free scalar waist (N) and 38.00% for a fixed scalar waist (D). The radial waist is free in both. A different step changes both the integration error on each smooth segment and when each axial node changes angular quadrature. A local error estimator comparing two formulas on the same segment cannot by itself control a change in the right-hand side at a switch.

Keep the same supported neck, band, four-cycle level-one drives, five cosine harmonics per field and angular threshold 0.06. The state is still the Fourier position and projected momentum at each axial node. The logarithmic solve supplies velocities and stresses at every promoted node. The following changes only concern the numerical evolution.

### Embedded time control

Apply the Dormand–Prince 5(4) pair to the positions, momenta and work $W=\int F\dot\Phi_1\,dt$. For a trial of duration $s$ write $Y_5$ for the fifth-order endpoint and $e=Y_5-Y_4$. Compute the difference from the shared stage derivatives. Use

$$
\eta=\max_j\frac{|e_j|}{\epsilon(d_j+|Y_{5,j}|)}.
$$

Here $d_j$ is the axial grid spacing on the neck, the band spacing for exterior-only nodes and the neck spacing for work. These dimensionless scales prevent very small modes from dominating a purely relative test and account for integrated nodal momenta. Accept $Y_5$ only when $\eta\le1$. Multiply $s$ by $0.9\eta^{-1/5}$ clipped to $[0.2,4]$, cap the step at 0.8 neck spacings and land exactly on outputs spaced by 0.01. The cap is a numerical choice, with no claim of a stability theorem. Reuse the last derivative at the next start only while the state and rules agree.

### Localizing changes of angular rule

When the existing angular test requests a promotion at an interior or final stage, discard the trial. If $s>b$, try $s/2$ from the same state. Accepted substeps approach the detected event. Once $s\le b$, change the rule at the left endpoint, reconstruct the velocities at identical positions and momenta, record the Hamiltonian jump and invalidate the cached derivative. A trigger already active at an output or at stage zero has zero delay in this procedure. The maximum attempted width bounds the advance relative to a detected stage within that trial. It does not bound the displacement from an exact continuum crossing. An event can also be missed between probes.

Neither kind of rejection advances the state or work. Restore the velocity guesses, log seeds and running physical minima. Computational counters include discarded trial work. An unresolved inversion or sampled loss of admissibility stops the trajectory. Status 8 additionally guards against step exhaustion or a nonfinite error estimate.

## How the comparisons work

The observable $I(t)=\sum_{i<n}p_{r,0,i}(t)$ is the time integral of the generalized forces on the free mean-radius coordinates starting from rest. The fixed rim is excluded. Write $R(t)$ for the sampled minimum radius. For a refined trajectory $a$ and reference $b$ on a common interval ending at $T$, use

$$
D_I(T)=\frac{\max_{t\le T}|I_a(t)-I_b(t)|}{\max_{t\le T}|I_b(t)|},
\qquad D_R(T)=\max_{t\le T}|R_a(t)-R_b(t)|.
$$

These are differences of histories over all common outputs. Comparing just the final values or the two global minima could hide a phase shift. Each pair uses the coarser run as reference.

The primary ladder uses local tolerances $10^{-4},10^{-5},10^{-6}$ at $b=10^{-6}$. At the finest tolerance separately compare $b=10^{-7}$ against $10^{-6}$, and $10^{-6}$ against immediate promotion on the original trial ($b=1$). The immediate control uses the same adaptive method. This isolates the effect of the retry policy including its effect on later steps. The three tolerance choices implement the [registered spacing](temporal_neck_protocol.md). The protocol did not fix their absolute values.

For a pass require both successive differences to shrink, with the last pair below 1% in impulse and 0.001 in radius. Require the tighter switch comparison to be below both limits too. The immediate control measures sensitivity and does not enter the pass decision. A pass applies only to those observables, output times and fixed spatial truncation.

## A stability check on the step ceiling

The work error sometimes grows under the first refinement. This motivated an additional check of the accepted formula. Its stability polynomial follows from the stage coefficients,

$$
P(z)=\sum_{j=0}^5\frac{z^j}{j!}+\frac{z^6}{600}.
$$

For a linear oscillation of frequency $\omega$ the one-step gain is $|P(i\omega s)|$. The first nonzero boundary of the connected stable interval on the imaginary axis is $\omega s\simeq0.997189$. This limit is different from the embedded local error test.

To check an actual mode of the discretization, linearize the winding-nine scalar sector at rest. Write $d_e$ for each neck element's graph length $\sqrt{\Delta Z^2+(\Delta r)^2}$, or the band spacing on the exterior, and $l_i$ for half the sum of incident lengths. Up to the common angular normalization the diagonal mass is $r_i l_i$. The stiffness consists of the weighted path Laplacian with edge weights $(r_i+r_{i+1})/(2d_e)$ plus the diagonal $81l_i/r_i$. Include the shared rim mass and eliminate the waist unknown in D. The largest eigenfrequency from this tridiagonal system gives $\omega\Delta Z$ between 1.987 and 2.000 on the grids here. At the original ceiling $s=0.8\Delta Z$, the gain is about 1.005 per step for this mode. A small defect on a tiny component can therefore coexist with artificial growth.

The archive counts output intervals where even the mean accepted step implies at least one step beyond this linear boundary. For example, in the 128-panel N run at tolerance $10^{-6}$ this occurs in 362 of 800 intervals. This is a warning. It neither establishes excitation of that particular mode nor measures the nonlinear growth rate. No formal global order is inferred from the tolerance ladder.

As a follow-up the public evolution function defaults to a ceiling of $0.4\Delta Z$. It puts this rest-mode check inside the stable interval. The driver explicitly selects the original ceiling for the primary comparisons and separately repeats the $10^{-6}$ runs at 64 and 128 panels with the lower ceiling. The comparison is independent of the registered pass decision. The reference for this additional check is the higher ceiling.

Halving the ceiling changes the radial impulse by at most 0.0091% of the original peak and the radius history by at most $5.8\times10^{-6}$ over the four paired runs. The possible linear amplification warrants the lower default. The measured sensitivity to this ceiling is much smaller than the late drift.

## Primary results

Arrows show the changes from coarse to medium and then medium to fine. The next two columns give impulse differences when replacing immediate promotion with a localized switch, and when tightening that switch interval by another factor of ten. The maximum radius difference in the latter check is 0.0000313.

| Panels and sector | End | Impulse | Radius | Immediate vs localized | Tighter switch | Joint test |
|---|---:|---:|---:|---:|---:|---|
| 64 N | 5.3 | 0.0135% → 0.00254% | 0.000107 → 3.41e-06 | 0.0165% | 1.51e-05% | Pass |
| 64 N | 8 | 0.464% → 0.152% | 0.000497 → 8.86e-05 | 0.362% | 0.000244% | Pass |
| 64 N | 25 | 2.49% → 2.65% | 0.00166 → 0.00214 | 1.08% | 0.00121% | Fail |
| 64 D | 5.3 | 0.0587% → 0.00869% | 0.000423 → 1.89e-05 | 0.118% | 0.000177% | Pass |
| 64 D | 8 | 2.14% → 0.395% | 0.00136 → 0.000254 | 3.83% | 0.002% | Pass |
| 64 D | 25 | 6.22% → 3.18% | 0.00579 → 0.00236 | 6.62% | 0.00422% | Fail |
| 128 N | 5.3 | 0.00901% → 0.00365% | 1.7e-05 → 4.59e-06 | 0.00846% | 4.15e-05% | Pass |
| 128 N | 8 | 0.129% → 0.122% | 0.000173 → 7.94e-05 | 0.162% | 0.000323% | Pass |
| 128 D | 5.3 | 0.0828% → 0.0429% | 0.000269 → 4.48e-05 | 0.202% | 0.00327% | Pass |
| 128 D | 8 | 1.78% → 0.452% | 0.00113 → 0.00032 | 1.89% | 0.0528% | Pass |
| 256 N | 5.3 | 0.0165% → 0.00177% | 1.05e-05 → 1.75e-05 | 0.0107% | 0.000238% | Fail |
| 256 D | 5.3 | 0.77% → 0.291% | 0.000542 → 0.000127 | 0.656% | 0.00437% | Pass |

![Running maximum difference in generalized impulse for successive time tolerances and two changes to the angular switching policy](../experiments/closure_ledger/runs/20261220_temporal_neck/temporal.png)

The figure uses one reference peak per curve over the whole displayed interval. The table recomputes the normalization at each cutoff. The running maxima use every output. Zeros are omitted on the logarithmic scale.

There are three failures. Both 64-panel runs miss the thresholds by time 25. At 256 panels in N the radius difference grows from $1.05\times10^{-5}$ to $1.75\times10^{-5}$. Even though both differences are small, this misses the contraction test. Conversely the 128-panel N impulse difference barely contracts through time 8. Its pass does not imply an asymptotic order of convergence.

**Switch timing matters most in D.** At 128 panels through time 8, replacing immediate promotion changes the impulse history by 1.89%, larger than the 0.452% last tolerance difference. Tightening the switch width again changes it by 0.0528%. At 64 panels through 25 those numbers are 6.62%, 3.18% and 0.00422%. Resolving the switch removes one source of sensitivity. It leaves a separate late error from the evolution between switches. The two effects interact because different trajectories may cross different thresholds.

## Fixed physical waist intervals

Keep the previously exploratory measurement fixed. For a waist interval $[0,\delta]$, integrate the [same excess over the static surface at the current shape](log_neck.md) with the incident axial half-element weights. Average over 130 equal time intervals from 4 to 5.30 by the trapezoidal rule. Divide by actual work through 5.30. Write $h$ for the waist-to-rim distance. The last column is $\log_2(E_{h/32}/E_{h/64})$. All rows use the primary fine setting.

| Panels | Sector | $h/8$ | $h/16$ | $h/32$ | $h/64$ | Inner slope |
|---:|---|---:|---:|---:|---:|---:|
| 64 | N | 9.584% | 6.256% | 4.239% | 2.944% | 0.52584 |
| 128 | N | 10.039% | 6.655% | 4.689% | 3.532% | 0.40875 |
| 256 | N | 10.318% | 6.921% | 4.989% | 3.890% | 0.35906 |
| 64 | D | 6.013% | 3.081% | 1.620% | 0.834% | 0.95702 |
| 128 | D | 6.163% | 3.089% | 1.598% | 0.819% | 0.96455 |
| 256 | D | 6.304% | 3.152% | 1.617% | 0.828% | 0.96580 |

The last tolerance change moves the slope by less than 0.00042 in every row. The tighter switch changes it by at most 0.000021. In N the last axial doubling moves it by 0.0497, much more than either temporal change. The trend toward stronger waist localization is reproducible. The waist integral still depends on axial resolution. At 256 panels the innermost width spans just four elements. A finite slope at these widths cannot distinguish a narrow smooth peak from a singular limit. D's largest node is near $Z/h=0.164$ on this grid, outside the waist intervals.

## Can a tighter calculation recover time 25?

**Yes on the 64-panel grid for both monitored histories.** After seeing the late drift, we extended the tolerance ladder to $10^{-7}$ and $10^{-8}$. This is a follow-up. The original two failures at time 25 remain in the primary table. We kept the original step ceiling and repeated the tenfold switch check at $10^{-8}$.

| Sector | Impulse, $10^{-6}$ to $10^{-7}$ | Impulse, $10^{-7}$ to $10^{-8}$ | Radius changes | Tighter switch, impulse | Tighter switch, radius |
|---|---:|---:|---:|---:|---:|
| N | 0.408% | 0.0491% | 0.000444 → 0.0000534 | 0.000531% | 0.00000065 |
| D | 0.740% | 0.0517% | 0.000492 → 0.0000356 | 0.00114% | 0.00000079 |

Both observables pass the same test at 5.30, 8 and 25 on this tighter ladder. The largest impulse differences on the last pair occur at 24.26 (N) and 23.93 (D). The minimum radii in the $10^{-8}$ runs are 0.64576 and 0.65235. These minima occur at 10.34 and 10.37. The sampled minimum radii subsequently reach 0.72135 and 0.71943 respectively, above the resting 0.70807. The computation resolves a rebound on this grid. It does not establish a continuum lower bound on the radius.

### Work and angular resolution

With $J$ the accumulated signed Hamiltonian jumps at fixed canonical state, the raw and adjusted errors are the maximum absolute values of $H-W$ and $H-W-J$ divided by final delivered work. The angular column compares excess at fixed velocity against the finer angular re-evaluation from the preceding study. These diagnostics answer different questions.

| 64 panels to 25 | Accepted steps | Switches | Raw | Final $J/W$ | Adjusted | Angular |
|---|---:|---:|---:|---:|---:|---:|
| N, $10^{-8}$ | 36,239 | 42 | 0.2793% | 0.2793% | 0.000512% | 1.158% |
| D, $10^{-8}$ | 35,883 | 56 | 0.3809% | 0.3813% | 0.000628% | 1.542% |

Tightening the integration tolerance reduces the adjusted error while the rule changes still account for several tenths of a percent of the delivered work. The time-25 test resolves the evolution of this angularly adaptive discretization. It leaves substantial spatial uncertainty. In particular, 128 panels were tested only to 8, and 256 only to 5.30. No time-25 comparison across those grids is available.

The next test should hold the tighter time controls fixed and vary the Fourier cutoff and axial spacing separately, with the waist intervals and the off-waist D peak tracked independently. The coupled mouth and field boundary conditions in the [two-time problem](throat_closure_status.md) remain open. A generalized impulse in the radial coordinates does not establish translational recoil.

## Reproduction

Run from the repository root using the scientific Python dependencies and a C++17 compiler. The [driver](../experiments/closure_ledger/antipodal_network/temporal_neck.py) runs six trials concurrently. The full calculation is substantially more expensive than the regression tests.

~~~sh
python -m experiments.closure_ledger.antipodal_network.temporal_neck
python -m experiments.closure_ledger.antipodal_network.plot_temporal_neck
python -m pytest -q tests/test_temporal_neck.py tests/test_log_neck.py tests/test_canonical_neck.py
~~~

The 40 runs comprise 18 primary runs over three axial grids, two boundary conditions and three tolerances, 12 switch controls, four lower-ceiling checks and six additional long-run checks. In the JSON, `windows` holds the primary comparison and `extension` the tighter 64-panel comparison. In both, `coarse` compares the first two tolerances and `fine` the last two. Each comparison records its actual common endpoint. If either trajectory stops early, an incomplete window cannot pass. The CSV stores running maxima at intervals of 0.1 computed from the 0.01 samples, with each impulse column normalized by its reference peak over the full displayed run. The radius columns are absolute differences.
