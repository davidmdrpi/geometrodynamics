# Two handle resonances share a spatially concentrated return

**At speed 0.802 the receiver holds 96.07% of the initial action at first reunion.** Its lower and upper normal modes hold 49.14% and 46.94% respectively, rounded independently. The same two-mode design passes the coupled storage and impulse tests and the short dwell check at both fresh test speeds. A wider comparison fails at 0.812.

**These results use a two-mode truncation.** The final inner angle was chosen in a design search. With 16 modes per sector and the same total drive divided among raw rim traces, storage falls to 15.44%. The [scalar rim force follow-up](rim_force.md) derives different weights and checks the effect of restoring the real displacement interaction.

The calculation advances the [global-mode experiment](reciprocal_storage.md) in two ways. An Alice handle eigenproblem now fixes the truncated receiver matrix once the inner angle, scale and drive law are chosen. Each of the four angular interaction profiles has more than 93% of its squared norm within ±0.08 of its optical center. The field still overlaps the ports during transfer. The actual timing and spatial measurements below leave a detached ray exchange open.

[Initial protocol](handle_receiver_protocol.md) · [First spatial design](handle_receiver_freeze.md) · [Two-line test](handle_receiver_second_test.md) · [Code](../experiments/closure_ledger/antipodal_network/handle_receiver.py) · [Numerical archive](../experiments/closure_ledger/runs/20261212_handle_receiver/)

![The lower and upper modes share the stored action. Only a small fraction of the backward field clears both optical windows.](../experiments/closure_ledger/runs/20261212_handle_receiver/balanced.png)

## What the two lines do

The mean-matched pair in `balanced()` has proper frequencies 25.41159 and 38.52477. Both couple to the same field projection. In the driven and orthogonal coordinates the proper matrix is

$$
M=\begin{pmatrix}31.26919 & 6.51922\\6.51922 & 32.66717\end{pmatrix}.
$$

There is a useful distinction between coordinates. At reunion the driven coordinate holds 35.02% and its orthogonal partner 61.05%. That partition alone cannot tell whether two resonances participate. A single excited eigenvector can have a large projection on both coordinates. We therefore measure the squared amplitudes in the eigenbasis and remove each resonance in turn. The independent continuous-time integration gives 0.49136 and 0.46938, both above the [frozen 0.20 requirement](https://github.com/davidmdrpi/geometrodynamics/commit/c1eca93bb867874c4e98976807b885437764955c).

| Receiver at 0.802, all other inputs fixed | Action at reunion |
|---|---:|
| Both lines | 96.07% |
| Lower line with its own matrix element | 68.61% |
| Upper line with its own matrix element | 69.51% |
| Lower line with the entire coupling | 58.77% |
| Upper line with the entire coupling | 62.93% |
| Full coupling at the mean frequency | 84.34% |
| Remove mixing and retain the driven diagonal | 83.70% |

The first two deletions keep the surviving coupling at $4|V_{0i}|$ for eigenvector matrix V. The next two give it all of 4. These results identify substantial two-line participation and an advantage over these controls. A different one-line design could still work.

## Fixed ports across speeds

Each row uses a newly solved #400 preparation, both mechanical momenta evolved, and the first physical positional reunion. The table reports action and signed impulse ratios, with B's source kick excluded. The minimum includes the next 0.05 of conformal time with all couplings still enabled. The residual is $B/(-k)-S\,111/|s_{ideal}|$ in percentage points, where S is stored action. For a single exchanged harmonic at −111 it would vanish.

| Speed | Stored | A / target | B catch / target | Minimum | Residual | Coupled checks and dwell |
|---|---:|---:|---:|---:|---:|---|
| 0.802 design | 96.07% | 101.94% | 99.98% | 94.91% | +3.85 | Pass |
| 0.796 fresh | 92.19% | 101.83% | 95.84% | 91.68% | +6.61 | Pass |
| 0.808 fresh | 93.49% | 101.36% | 97.92% | 91.96% | +1.12 | Pass |
| 0.799 comparison | 94.99% | 101.96% | 98.74% | 94.12% | +5.28 | Pass |
| 0.812 comparison | 88.90% | 100.49% | 93.82% | 87.28% | −0.39 | Fail |

Thresholds are 90% storage, each impulse within 5% of target, and separately 90% dwell. The two fresh speeds test this frozen alternative after the first design's 0.799 and 0.812 outcomes were known. The independent #400 stationary Ellis transmission screen has minima 90.22%, 88.04%, 92.13%, 89.16% and 93.25% in table order. Thus 0.796 and 0.799 fail that separate 90% screen. Those coefficients never multiply the evolving fields.

At 0.802 A gets +0.02824561, B's catch −0.00270800 and B's source −0.02574660. The source depletion interval is 4.43866 to 4.51227, **14.7 times** the 0.005004 direct window. Even the ideal limit 0.927295/97.4 exceeds it. Storage crosses 90% at 5.08031 and reunion occurs at 5.23558. Continuing through contact only checks short retention.

## Which parts follow from geometry?

Use the scalar [#355 band and neck](../geometrodynamics/bulk/alice_handle_ports.py) as an internal proper-time resonator. At winding one the Klein transition fixes cosine and reverses sine. Restrict to fields even about the band equator. Reflection then gives a Neumann waist for cosine and a Dirichlet waist for sine. With angle α, $L=-\log\tan(\alpha/2)$ and conformal meridian x from equator to waist, solve

$$
-u''+u=\nu^2\rho^2 u,\qquad u'(0)=0,\qquad
\rho(x)=\begin{cases}
\mathrm{sech}(x)&0\le x\le L,\\
\sin^2\!\alpha\cosh(2L-x)&L\le x\le2L.
\end{cases}
$$

Normalize each mode by $\int\rho^2 u^2 dx=1$ on the half interval. Equal angular polarization in the positive-frequency action field gives a drive vector proportional to the two rim values at L. A common normalization cancels. Use the normalized vector as the first row of an orthogonal matrix Q. With length scale b the receiver is $Q\,\mathrm{diag}(\nu_i/b)Q^T$. This embedding assumes the symmetry sector, polarization and coupling to the action field. The reduced Hamiltonian conserves action by construction. It does not derive that approximation from the full real scalar dynamics.

For the final pair α = 1 radian. Frequencies in unit geometry are 1.164923 and 1.766061 with rim values 1.052573 and 0.945749. Set b so the mean equals the #402 kinematic proper line 31.968177 at 0.802. Keep b fixed at all other speeds. The inner angle is independent of the exterior ±0.08 diagnostic. The internal scale, angular profiles, converter and catch are engineered inputs. No dynamical throat metric or GR support calculation enters.

### How the first design exposed a misleading diagnostic

1. The [initial test](https://github.com/davidmdrpi/geometrodynamics/commit/424db2862272f419a4effb0234b97ca8a56854c9) used the old fit's approximate 3 to 1 ratio to infer α = 1.302120, then matched the mean. This gives b = 0.064842 and proper frequencies 15.98409 and 47.95227. Changing only the original global receiver block gives **97.85%** storage, 99.53% and 97.97% impulse ratios and 95.68% dwell minimum. B's residual is only +0.064 percentage points. Untwisted gluing with two Neumann branches gives 12.39% at the same scale. A displacement drive weighted by $u_i/\sqrt{\omega_i}$ gives 83.74%. These controls change the spectrum or coupling and cannot establish topological necessity.
2. Multiplying both Gaussian widths by 1, 1.5, 2, 4 and 8 yields 97.85%, 84.96%, 51.20%, 2.74% and 1.66% storage. In the old soft band even arbitrary Fourier weights cannot meet the concentration target. For half-width W the squared fraction is the Rayleigh quotient of $K_{jl}=\sin((j-l)W)/(\pi(j-l))$, diagonal $W/\pi$. At W = 0.08 its largest eigenvalue is 0.873468 on one sign and 0.893094 on both.
3. The [first wider-band design](https://github.com/davidmdrpi/geometrodynamics/commit/e92d54abddc8b6818125c0b7ed26224824bb905c) halved b, placing the lower line on resonance. At speeds 0.802, 0.799 and 0.812 it stored 96.71%, 95.87% and 88.06%. The lower line alone retained 96.63%, 95.68% and 88.16%. Both passed the first two and failed the third. At 0.802 the orthogonal coordinate held 53.78%, yet the upper eigenmode held just **0.45%**. Setting the mixing entry to zero gave 30.51% because that operation also lost the resonant frequency. This motivated the closer pair and explicit projection controls above.

## Spatial support and overlap

The two concentrated designs use signed bands 904…1144 and 31…191, with 804 modes total. Each Gaussian amplitude is proportional to $\exp[-(|j|-j_0)^2/(2\sigma^2)]$, normalized within its projection. A uses separate signs, paired with the opposite sign in the other band. B combines both signs. The port centers move with $q_A=x_A+d$ and $q_B=x_B$. There is no extra spatial offset.

| Projection | Center in absolute harmonic number | Width | Squared norm inside ±0.08 |
|---|---:|---:|---:|
| A hard | 1062.4 | 17 | 94.56% |
| A soft | 103.4 | 24 | 99.34% |
| B source | 1048.2 | 21.6 | 98.49% |
| B catch | 115.9 | 17 | 93.93% |

Keep the [Hamiltonian and opposite kicks](reciprocal_storage.md) with source strength 97.4, converter diagonals −21 and 0.4 and off-diagonal 26.2. Catch changes from 4.57 in the first concentrated design to 4 in the final pair. The two freezes document the exploratory 0.802 searches and their limitations. The archive replays the selected experiments.

**A concentrated port need not receive a detached packet.** A post hoc measurement integrates the backward action density $|\sum_{j<0,\ soft} f_j e^{ijq}|^2/(2\pi)$ outside the union of the two moving optical windows, counting overlap once. The Fourier autocorrelation integral agrees with independent quadrature in separated, overlapping and wraparound tests. From η = 4.25 onward, sampled every 16 fine steps, the backward band peaks at 94.28% of initial action at η = 4.59581. At that instant 74.39% of initial action is already within B's window and only 0.12% outside both. The largest sampled backward action outside both is **15.37%** at 4.63978. The windows have no hard walls. This diagnostic concerns optical localization of a band, without a causal flux or particle interpretation.

## Higher modes and numerical checks

Adding equator-even radial overtones probes the assumed rim law. In the table each sector retains 16 modes at 16,384 time steps. The archive also gives 2, 4 and 8 per sector. Each entry is total receiver action at reunion including overtones.

| Rim weighting | Global pair geometry | First concentrated geometry | Final pair geometry |
|---|---:|---:|---:|
| Normalize all rim values to the original total coupling | 20.22% | 14.49% | 15.44% |
| Keep both low matrix elements fixed as modes are added | 88.55% | 95.13% | 94.69% |
| Multiply by $\exp[-(0.18\nu)^2/2]$ then normalize total coupling | 97.58% | 96.46% | 84.08% |

The first prescription dilutes the low lines. The second increases the total coupling with the cutoff. The third illustrates a smooth filter with an assumed scale. **The geometric spectrum alone does not predict efficient capture.** Deriving a finite rim coupling and its high-frequency decay is the next physical test. The table gives sensitivity runs, without a cutoff-independent point-contact claim.

The mass-lumped tridiagonal problem uses 1,024 intervals on each side of the rim. Continuous DOP853 shooting from the equator, with independent integration of the norm, agrees within 10⁻⁷ in unit frequency and rim values at both angles. For the final pair across five speeds, 16,384 to 32,768 steps change each gate fraction by less than 0.000030. Fine sampled errors are below 2 × 10⁻¹³ in action and momentum and 10⁻⁶ in work-corrected energy. Enlarging the integer half-spans to 164 and 100 changes the 0.802 gates by less than 10⁻⁶. Independent continuous Hamiltonian integration in B's frame agrees within 0.000008 on all three 0.802 gates.

For the concentrated designs the [positive excitation bound](reciprocal_storage.md) still applies through η = 5.29. The prepared masses lie in [0.93,0.94], initial energy is below 5.10, and the interaction norm is bounded by 251 in action units as before. This gives $|p_B|<2.56$ and proper rate $r\ge 0.07387$. Drop the positive soft diagonal. With $I=1/40960$, the pivots $D_h=904-21-97.4^2 I/(0.06 r)>830$ and $D_s=31-26.2^2/D_h>30$ leave $r(M_{11}-M_{12}^2/M_{22})-g^2/D_s>1.68$ using the unrounded bounds. This estimate covers the frozen concentrated pairs and first lower projection, excluding the changed overtone prescriptions and cutoff comparisons.

## Reproduce

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLBACKEND=Agg
python -m experiments.closure_ledger.antipodal_network.handle_receiver_probe
python -m experiments.closure_ledger.antipodal_network.handle_local_probe
python -m experiments.closure_ledger.antipodal_network.handle_pair_probe
python -m experiments.closure_ledger.antipodal_network.handle_spectrum_probe
python -m experiments.closure_ledger.antipodal_network.plot_handle_receiver
python -m pytest -q tests/test_handle_receiver.py tests/test_reciprocal_storage.py tests/test_itinerary_exits.py tests/test_two_mouth_boomerang.py tests/test_phase_matched_aperture.py
~~~
