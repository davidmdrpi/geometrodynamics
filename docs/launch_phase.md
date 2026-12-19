# Does expansion prepare B’s launch phase?

**The tested closed history fails at turnaround.** At encounter speed 0.802, evolving the expanding arm with real displacement interactions leaves only 14.96% of the current oscillator action in A’s hard mode. The clean contraction assumed all of it there. The mouths also miss antipodal separation by 0.03982 rad. Transferring only the phase cannot repair that state.

The impulsive trajectory gives a conditional B phase of **1.915199 rad** with the conventions below. Even granting it the clean initial state, the real network gives B 90.57% of its recoil target and retains only 32.29% of current action at the minimum over the short dwell. A separate stability calculation identifies a growing mode at the converter.

[Protocol](https://github.com/davidmdrpi/geometrodynamics/commit/10e520fe53202b83a33abc4de1a4ef40d2b580bd) · [Solver and runs](../experiments/closure_ledger/antipodal_network/launch_phase.py) · [Stability calculation](../experiments/closure_ledger/antipodal_network/launch_stability.py) · [Archive](../experiments/closure_ledger/runs/20261212_launch_phase/)

![Current action at turnaround and minimum receiver fraction by launch phase. Diamonds show the phase transported from the ideal expanding history.](../experiments/closure_ledger/runs/20261212_launch_phase/launch_phase.png)

## What the antipodal identification fixes

In the [expanding itinerary](closed_itinerary_exits.md), A emits the soft ray at the split, B reflects it and A catches the hard ray. The map J reverses time, swaps mouths and translates the exterior by π. For a time-even internal scalar it takes $Q+iP$ to $Q-iP$ in scaled oscillator coordinates. Thus $h_B(\pi)=h_A(\pi)^*$ up to a parity sign. The internal coordinate is local to the mouth. No exterior Fourier phase is inserted again. An overall sign leaves the quadratic tests invariant.

The earlier impulsive vertices specify energy and momentum but contain no complex amplitudes. For a conditional test use a real positive initial source, elastic propagation with constant eikonal phase along each null characteristic and three ideal resonant exchanges. Each contributes $-i$ from a positive off-diagonal coupling integrated through a quarter period. This assumes zero extra scattering delays. Let θ be the phase at the split and t the expanding catch time. Between catch and turnaround the loaded unit-mass oscillator advances by

$$
\Delta=\frac{1-m_g}{I}\int_t^\pi
\frac{a(\eta)^2 m_A}{\sqrt{p_A^2+a(\eta)^2 m_A^2}}\,d\eta,
\qquad h_A(\pi)=(-i)^3e^{i(\theta-\Delta)}.
$$

Consequently $\phi_B=\Delta-\pi/2-\theta$ modulo $2\pi$. At 0.802, $t=1.778653906$, elapsed proper time is 1.732754443 and the hard frequency is 2576.561024. The advance is 4464.547563 rad. Adaptive quadrature and a 64-point Gauss rule agree within $2\times10^{-12}$ rad across the three speeds. This precision concerns integration alone. A change of 0.0001 in elapsed proper time changes the phase by about 0.258 rad.

**There is a free phase in the impulsive construction.** Varying θ changes the launch phase one for one while satisfying the same mechanical equations. A phase at birth or an extra vertex phase needs its own physical condition. J relates two amplitudes and does not select θ. The quadrature control demonstrates this directly.

## The dynamical preparation test

Use the pre-emission expanding momenta $(+P,-P)$ with an empty traveling field and empty hard oscillator. On this arm physical A carries the oscillator bank and physical B carries the converter with offset d. Evolve to π with both momenta free. At A put unit action in the two soft fundamentals with positive rim traces. With expanding precursor mass $m_{pre}$ the upper occupation is

$$
n_2=\frac{(m_{pre}-m_g)/I-\omega_1}{\omega_2-\omega_1}=0.497684,
\qquad z=e^{i\theta}(\sqrt{1-n_2},\sqrt{n_2},0,\ldots).
$$

These occupations follow from the selected two-line birth state and mass. The common phase, choice of two lines and relative sign are preparations. The simulation evolves the contacts continuously, without prescribing the ray vertices. The two models share the primary [rim force](rim_force.md), 64 radial modes in each sector, the one-radian handle and the same external profiles.

| Contacts | Birth θ | Hard / current | Soft / current | Field / current | Loaded mass | Antipode miss (rad) | Phase of conjugated hard amplitude (rad) |
|---|---:|---:|---:|---:|---:|---:|---:|
| Real | 0 | 14.96% | 44.43% | 40.62% | 0.94769 | 0.03982 | −1.70896 |
| Mixed | 0 | 17.20% | 41.07% | 41.73% | 0.94926 | 0.03844 | −0.42840 |
| Real | π/2 | 18.78% | 15.55% | 65.67% | 0.95727 | 0.03147 | −1.41859 |
| Mixed | π/2 | 18.91% | 14.67% | 66.42% | 0.95727 | 0.03131 | 1.95682 |

Percentages are relative to current action at π. The frozen midpoint screen also checks absolute hard action against one, combined residual action against zero, unit mass, momentum reversal, target momenta and antipodal separation, each within 0.005. All four fail. For example, the real zero-phase run has hard action 0.16131, soft action 0.47913 and field action 0.43802 in initial units. The independent continuous solver gives hard action 0.16130 and conjugated phase −1.70994. There is no compatible clean handoff in these data.

As a diagnostic, resetting everything except the computed phase to the old clean contraction gives a minimum share of 37.15% for the real zero-phase case. B recoil then reaches 98.39%, but A gets 92.37%. None of the four [phase-only restarts](../experiments/closure_ledger/runs/20261212_launch_phase/restart.json) passes. Such a reset discards the residual field and changes the mechanics. It does not constitute a coupled solution.

## Current-action gates and mixed-model controls

The denominator now evolves. At the first positional reunion and every step through another 0.05 conformal time compute

$$
S=\frac{\sum_n|z_n|^2}{|h|^2+\sum_n|z_n|^2+\sum_j|f_j|^2}.
$$

Interpolate numerator and denominator at the endpoints before dividing. Require $S\ge0.90$ at reunion and throughout dwell, with both reunion impulse ratios within 5% of one. B excludes its separate hard-source kick. This measures the current partition of oscillator action. It cannot establish conserved transfer or identify the provenance of individual excitations. Action and work-corrected energy are tracked separately.

In the **mixed** model only the soft rim keeps the terms that change action. The **real** model adds them at both remaining contacts. Write $B_h$ for the translated hard projection, h for its oscillator, Y for the two columns $(A_{h+},A_{s-})$ and $(A_{h-},A_{s+})$, and P for the column swap. In units of I use

$$
H_h/I=4g_h\,\mathrm{Re}(h)\,\mathrm{Re}(B_h),\quad
Q=Y+Y^*P,\quad H_A/I=\tfrac12\mathrm{Tr}(Q^\dagger RQ).
$$

Here $Y^*$ denotes elementwise conjugation. The signed bands already include both directions. The added terms pair opposite signs so that the displacement is real. Dropping them recovers the original exchange Hamiltonian. The converter substep keeps Q fixed and updates Y by $-i\,\delta\eta\,RQ$. Each mouth takes the opposite field momentum change. This is one real-coordinate completion of the engineered converter. The external weights and use of conformal interaction time remain assumptions.

### Ideal transport with a clean restart at turnaround

The following runs use the impulsive phase rule, keeping the original clean state at π. Every row fails. These speeds and the prior launch scan were known before freezing.

| Speed | Birth θ | Launch phase | Contacts | S | Dwell minimum | A / target | B / target |
|---|---:|---:|---|---:|---:|---:|---:|
| 0.802 | 0 | 1.91520 | Real | 73.99% | 32.29% | 91.97% | 90.57% |
| 0.802 | 0 | 1.91520 | Mixed | 88.48% | 88.48% | 101.94% | 92.11% |
| 0.802 | π/2 | 0.34440 | Real | 74.66% | 35.48% | 92.80% | 83.13% |
| 0.802 | π/2 | 0.34440 | Mixed | 87.45% | 77.11% | 101.96% | 88.58% |
| 0.796 | 0 | 0.50043 | Real | 87.87% | 71.14% | 100.14% | 92.97% |
| 0.796 | 0 | 0.50043 | Mixed | 87.58% | 87.58% | 101.82% | 90.58% |
| 0.808 | 0 | −1.67416 | Real | 57.29% | 16.36% | 79.15% | 84.37% |
| 0.808 | 0 | −1.67416 | Mixed | 84.21% | 83.50% | 101.37% | 88.12% |

Replaying the eight original launch phases in the mixed model removes π/4 from the passing set. Its 94.19% current share at reunion falls to 86.48% during dwell. Both 3π/8 and π/2 survive the changed test. In the exploratory real model scan none passes. Failure holds at all eight sampled phases, independently of the transport rule. The scan leaves intermediate phases open. The plotted lines connect samples only. The diamonds use the independently transported phase.

## Why the dwell share falls

The following controls were added after observing the large change. Keep the real rim and the 1.91520 launch phase fixed, then change the two other contacts independently.

| Real terms also present at | S | Dwell minimum | A / target | B / target |
|---|---:|---:|---:|---:|
| Neither | 88.48% | 88.48% | 101.94% | 92.11% |
| Hard source | 89.54% | 89.54% | 101.93% | 93.29% |
| Converter | 74.31% | 34.53% | 93.07% | 88.96% |
| Both | 73.99% | 32.29% | 91.97% | 90.57% |

With both, receiver action falls only from 0.887 to 0.850 while total action rises from 1.198 to 2.632. Nearly all of the growth is in the hard and forward soft bands. The converter produces most of the change.

### An unstable mode of the moving converter

Freeze A's speed v and isolate the converter. In its moving frame group hard positive and soft negative indices into a vector y, and concatenate the conjugates of the opposite modes. Write W for the two corresponding real projection rows, $K=W^T R W$ and $D_\pm=\mathrm{diag}(|j|\mp vj)$. The frequency generator in this doubled basis is

$$
\mathcal L=\begin{pmatrix}D_++K&K\\-K&-D_--K\end{pmatrix}.
$$

For a complex eigenfrequency λ the two projected equations reduce to

$$
\det\{1+W[(D_+-\lambda)^{-1}+(D_-+\lambda)^{-1}]W^T R\}=0.
$$

A positive imaginary part produces exponential amplitude growth. At the reunion speed 0.954082 the root is $9.39956+22.00124i$. The two-channel determinant and direct 804-dimensional diagonalization agree within $10^{-10}$. At dwell end the frozen growth rate is 23.90. The exchange-only generator is Hermitian, so this mechanism disappears under the approximation.

To check excitation of that mode, take the actual converter-frame field one step or less after reunion. Hold its instantaneous velocity fixed, leave the other ports out and propagate that field for 0.05 using the eigenvectors. The frozen system has one growing eigenvalue in this block. The comparison with the coupled evolution uses the first steps on the right of both endpoints, separated by 0.0500142.

| Band action in initial units | At start | Coupled end | Frozen end | Frozen end without growing component |
|---|---:|---:|---:|---:|
| Hard, both directions | 0.11010 | 0.84079 | 0.79473 | 0.01704 |
| Forward soft | 0.09423 | 0.83896 | 0.79216 | 0.00023 |

The root at interpolated reunion comes from [stability.json](../experiments/closure_ledger/runs/20261212_launch_phase/stability.json). The first step on the right in [replay.json](../experiments/closure_ledger/runs/20261212_launch_phase/replay.json) uses v = 0.95408376, giving $9.39873+22.00190i$. The [passive converter calculation](passive_converter.md) places loss of positive energy at v = 0.90667 and the onset of growth near v = 0.93296.

The frozen calculation reproduces both end occupations within 6%. Removing a spectral component is a diagnostic on this linear replay only. The eigenvector matrix condition number is 1.84. This instability pertains to the chosen converter. Other antipodal dynamics remain open. Dwell is a mathematical continuation past contact. The instability already exists at first reunion. A useful next test is to constrain the real converter by stability along the trajectory before optimizing any capture or phase.

## Checks and reproduction

The expanding phase required 131,072 steps to bring the last phase change below 0.005 rad. Clean restarts use 65,536 steps, and phase scans use 32,768. The continuous DOP853 check in the active mouth frame at the real primary launch gives A and B ratios 0.919670 and 0.905168. The split integration differs by less than 0.0006. Fine momentum errors are below $10^{-8}$ and work-corrected energy errors below $2\times10^{-5}$. The first entry of each error array is departure from unit action, which is physical here. The earlier [static calibration](rim_force.md) fails by 0.00839 against an estimated time-step error of 0.00026.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLBACKEND=Agg
python -m experiments.closure_ledger.antipodal_network.launch_phase
python -m experiments.closure_ledger.antipodal_network.launch_stability
python -m experiments.closure_ledger.antipodal_network.plot_launch_phase
python -m pytest -q tests/test_launch_phase.py tests/test_rim_force.py tests/test_handle_receiver.py tests/test_reciprocal_storage.py tests/test_itinerary_exits.py tests/test_two_mouth_boomerang.py tests/test_phase_matched_aperture.py tests/test_alice_handle_ports.py tests/test_klein_exact_neck_predictions.py tests/test_klein_splitting_law.py
~~~
