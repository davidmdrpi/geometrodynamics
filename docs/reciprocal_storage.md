# Two internal modes retain a coherent return

**Extended global modes pass all three #402 gates in a narrow-band model.** At first reunion B holds 97.73% of the initial action. A and B receive 99.53% and 97.87% of their respective target impulses. With both interactions still enabled, storage stays above 96.8% over the next 0.05 conformal time on the primary grid. Both neighboring speeds pass with the same receiver and reflector.

This is a constructive example of coherent transfer between extended angular modes. The modes overlap well before a geometrical ray could perform the intended exchange. Only 8.56% of the receiver profile's squared norm lies within the old ±0.08 interval. The calculation leaves local emission, reflection and interception by compact mouths open. The [handle follow-up](handle_receiver.md) concentrates the ports and measures how much of the backward wave clears them.

[Protocol](reciprocal_storage_protocol.md) · [Freeze before holdouts](https://github.com/davidmdrpi/geometrodynamics/commit/2794168c56d9f2b933d4544cc676c7a7c09896e0) · [Solver](../experiments/closure_ledger/antipodal_network/reciprocal_storage.py) · [Archive](../experiments/closure_ledger/runs/20261212_reciprocal_storage/)

![Action in the source, both field bands, bright mode and internal mode above the two signed impulses and total storage](../experiments/closure_ledger/runs/20261212_reciprocal_storage/transfer.png)

## What changes the result?

The [29-strip model](phase_matched_aperture.md) converted substantial net action but retained just 2.436%. I replayed that case and weakened only its receiver. Couplings 4, 8 and 16 gave 2.589%, 0.298% and 1.061% storage. The change that works here combines a coherent opposite-direction converter at A, narrower spectra, much weaker capture and a second line at B. The second line has no direct coupling to the field. Mixing lets energy move out of the radiating mode, and also lets it come back. There is no switch, dissipative sink or terminal projection.

| Encounter speed | Stored | Internal alone | A / target | B catch / target | Dwell minimum | Largest refinement change |
|---|---:|---:|---:|---:|---:|---:|
| 0.802, design | 97.729% | 73.552% | 99.527% | 97.870% | 96.838% | 0.000061 |
| 0.8015, held out | 97.716% | 72.849% | 99.475% | 97.591% | 96.713% | 0.000178 |
| 0.8025, held out | 97.844% | 73.235% | 99.591% | 98.266% | 96.689% | 0.000105 |

The last column is an absolute fraction, rounded up, across the three gate observables. All other entries use 32,768 steps per nominal contraction. The two holdouts test a small neighborhood. For each speed, #400 re-solves the prescribed expanding orbit and supplies the corresponding initial positions, momenta, ground mass and hard mass defect. All port parameters and integer bands stay fixed. Neither speed is a test of a universal law.

At the primary reunion η = 5.23597845, the hard source retains 0.0136%, the hard field 0.8973%, the backward soft field 1.3385% and the forward soft field 0.0218%. B has 24.1769% in the bright mode and 73.5518% in the internal mode. The total stored fraction first crosses 90% at η = 4.99292, then briefly falls below it before recovering. At the end of the dwell the internal share is down to 64.78%. Storage is reversible.

A's kick is +0.02757750 against +0.02770851. B's soft kick is −0.00265083 against −0.00270851. Its separate source kick is −0.02505057. The near coincidence of the storage and soft kick curves has a kinematic explanation. If only a single negative harmonic −s exchanged action with B's receiver, its kick would be exactly −s I times the storage change. The narrow band approximates that relation. Those two gates give partly redundant evidence in this regime.

## Controlled comparisons at 0.802

| Change from the primary design | Stored | A / target | B catch / target |
|---|---:|---:|---:|
| Disable A | 0% | 0% | 0% |
| Disable B's catch | 0% | 95.95% | 0% |
| Remove internal mixing | 5.50% | 99.02% | 5.57% |
| Single line, also change bright frequency to 32 and catch to 4 | 49.86% | 97.65% | 49.77% |
| Remove A's hard spectral bias | 97.32% | 99.54% | 97.45% |
| Remove both diagonal shifts at A | 15.00% | 95.50% | 15.58% |
| Double soft width to 2 | 82.40% | 99.22% | 82.69% |
| Restore both #402 widths, keeping the new coupling | 4.47% | 14.84% | 4.55% |

Deleting the internal mixing mostly preserves A's impulse while destroying retention. The biased center at A is dispensable here. The single-line comparisons do not exclude a differently optimized single-line device. An additional in-sample design, INTERNAL in the solver, leaves **95.50% in the internal mode alone** and 97.92% total, falling to 15.85% total if its mixing is removed. Its source strength 110 fails the earlier ideal direct-window speed test. It was excluded from the held-out claim.

## Hamiltonian and normalization

Use the same dust scale a = 1 − cos η, turnaround at π, birth π/3, K = 0.025, I = K/1024 and optical coordinates q_A = x_A + d, q_B = x_B as [#400](closed_itinerary_exits.md). The experiment evolves only the contracting leg. Scale complex amplitudes by √I so their squared magnitudes sum to one. Write f for the field, h for B's hard source, and z = (c,u) for B's bright and internal modes. Initially h = 1, f = c = u = 0. The free Hamiltonian is

$$
H_0=\sqrt{p_A^2+a^2}+\sqrt{p_B^2+a^2m^2}+I\sum_j |j||f_j|^2,
\quad m=m_g+I(L_h|h|^2+z^\dagger M z),\quad L_h=(1-m_g)/I.
$$

Keep all 580 signed modes with |j| in 904…1144 or 87…135. Each local port sees $F_j(q)=e^{ijq}f_j$. Its real amplitude weights are proportional to $\exp[-(|j|-j_0)^2/(2\sigma^2)]$ and normalized to unit Euclidean norm on its support. B's hard and soft projections b_h and b_s each include both signs, with centers 1024 and 111 and widths 4 and 1. A's projections select one sign at a time, with hard center 1026.64 and the same widths and soft center. Let $y_+=(A_{h+},A_{s-})$ and $y_-=(A_{h-},A_{s+})$ collect A's four local amplitudes. Add

$$
H_{int}/I=\sum_{\pm} y_\pm^\dagger R y_\pm
+2\,\mathrm{Re}(192 h^* b_h+9 c^* b_s),
\quad R=\begin{pmatrix}-13.4&41\\41&-20.3\end{pmatrix},
\quad M=\begin{pmatrix}29.3&15.5\\15.5&34\end{pmatrix}.
$$

The two real symmetric blocks at A explicitly include the conjugate reverse channel. This is an engineered mode converter replacing the positive strip average. R on its own is indefinite. The source and catch interactions run in conformal time, while M enters the rest mass and evolves in proper time. The canonical equations are $iI\dot f=\partial H/\partial f^*$ and similarly for the internal variables, with ordinary Hamilton equations for the mouths. The dust background supplies explicit time dependence. The split method uses B/2, A/2, free drift, A/2, B/2. Each local rotation assigns the opposite of its field momentum change to its own mouth. No force is prescribed.

### Positive excitation energy on the tested interval

A useful additional check is possible despite the indefinite R. The following estimate applies to the three default designs through η = 5.29. It compares H with the two unloaded relativistic energies at the same momenta. It assumes the stated finite angular Hamiltonian and contracting background.

* H decreases because its only explicit time dependence is through decreasing a. Initially H < 5.10, and total canonical momentum is zero. The free field energy bounds absolute field momentum. The operator norm of R is below 59, and the two B couplings act on disjoint subspaces with maximum norm 192. Thus $2|p_B|\le H+251I$, so $|p_B|<2.56$.
* For $m_g\ge0.936$ convexity of the free B energy in mass gives a lower bound on its increase of $I r(L_h|h|^2+z^\dagger Mz)$, where $r=a^2m_g/\sqrt{p_B^2+a^2m_g^2}\ge0.07433$. Here M is positive and $L_h\ge0.062/I$. These inequalities use the three prepared masses and no fitted trajectory envelope.
* Bound every projection by its band norm. Orthogonality between signs bounds the combined off-diagonal cost at A by 82 times the product of the hard and soft norms. Completing squares successively in h, the hard field, soft field and u leaves strictly positive pivots. For the hard field use $D_h=904-13.4-192^2/(rL_h)>695$. For the soft field $D_s=87-20.3-41^2/D_h>64$. For c the remaining coefficient is $r(29.3-15.5^2/34)-9^2/D_s>0.39$ using the unrounded bounds in storage_diagnostics.py.

This controls the reduced Hamiltonian above its unloaded mechanical baseline. No positive-energy statement for a throat-support stress tensor is implied.

## Scope and numerical checks

**The direct-ray timing test remains unmet dynamically.** The primary 10–90% source depletion interval is 0.22002 against the #400 direct window 0.005004. Even though the ideal speed limit 0.927295/192 fits that window, the evolved discharge takes about 44 times its duration. The inherited stationary Ellis minimum transmissions are 90.22%, 90.05% and 90.39% in table order. They are separate screens and never multiply the coupled amplitudes.

By Parseval, a normalized port w has fraction $\sum_{jl} w_j w_l\sin[(j-l)W]/[\pi(j-l)]$ within ±W, using W/π on the diagonal. At W = 0.08 this gives 35.00% for the hard source and 8.56% for the catch, compared with 99.998% and 60.88% for their old widths. These are squared profile norms, not measurements of packet flux. The extended modes allow coherent early exchange. A compact interaction, a detached pulse, fusion and a periodic field history remain separate problems. The post-contact continuation tests short retention only.

**Design provenance.** The [initial protocol](https://github.com/davidmdrpi/geometrodynamics/commit/f0e53611037fc6307638fd4d21181085c2e68f47) preceded the trials. Coarse Gauss–Hermite band quadrature and local numerical searches at 0.802 varied couplings, frequencies, aperture positions, diagonal shifts, widths and spectral bias. The selected L-BFGS-B run used 450 objective evaluations of $1-S+0.15(1-U)+0.7[(1-A)^2+(1-B)^2]$ with total storage S, internal occupancy U and normalized impulse ratios A and B. That count excludes the repeat and other exploratory trials. I selected a centered design, rounded its coefficients and ran the full integer calculation before freezing. This archive reproduces the selected experiments, not the search trajectory or every rejected fit. The two holdouts first ran after the [design freeze](https://github.com/davidmdrpi/geometrodynamics/commit/2794168c56d9f2b933d4544cc676c7a7c09896e0). The extra one-line comparison, positivity and localization analysis are post hoc.

At the finer time step the maximum sampled errors over the three cases are below 5.3 × 10⁻¹⁴ in normalized action, 5.0 × 10⁻¹⁴ in momentum and 3.6 × 10⁻⁶ in energy after subtracting background work. Samples are every 16 steps and at steps bracketing the two endpoints on their right. Dwell minima use every step and interpolated endpoints. Extending both mode cutoffs while keeping widths fixed changes the primary gate fractions by less than 10⁻⁸. This checks small spectral tails, with no continuum or spatial locality guarantee.

An [independent DOP853 calculation](../experiments/closure_ledger/antipodal_network/storage_crosscheck.py) uses B-frame fields, analytic Hamiltonian forces and a continuous separation event. It gets 0.97728481 storage versus 0.97728720, 0.99525155 for A and 0.97870292 for B. All three differ from the fine split solution by less than 0.000021. This checks the equations and time stepping within the same model.

## Reproduce

From the repository root with NumPy, SciPy, Matplotlib and pytest installed, run

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLBACKEND=Agg
python -m experiments.closure_ledger.antipodal_network.storage_probe
python -m experiments.closure_ledger.antipodal_network.storage_crosscheck
python -m experiments.closure_ledger.antipodal_network.storage_diagnostics
python -m experiments.closure_ledger.antipodal_network.plot_reciprocal_storage
python -m pytest -q tests/test_reciprocal_storage.py tests/test_itinerary_exits.py tests/test_two_mouth_boomerang.py tests/test_phase_matched_aperture.py
~~~
