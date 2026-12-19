# A passive converter removes the growing mode

**The converter can be made stable at every fixed subluminal speed while preserving the old response at one frequency.** The registered spring gives B only 36.53% of its target recoil. Raising the internal frequency to four times the carrier in a follow-up brings that to 84.27% and keeps the receiver at or above 80.63% of current action through the dwell. Both miss the original gates. The expanding arm still fails to prepare the turnaround state.

[Protocol frozen before the runs](https://github.com/davidmdrpi/geometrodynamics/commit/197c47ed1780c83201b6fd8bd2394e97bec6bf1f) · [Solver](../experiments/closure_ledger/antipodal_network/passive_converter.py) · [Spectrum](../experiments/closure_ledger/antipodal_network/passive_spectrum.py) · [Data](../experiments/closure_ledger/runs/20261218_passive_converter/)

![Frozen energy, frequency response, receiver history and variation with internal frequency](../experiments/closure_ledger/runs/20261218_passive_converter/passive_converter.png)

## Where the original converter becomes unstable

Use the signed rows W and doubled amplitudes of the [launch calculation](launch_phase.md). The positive and negative traveling components have free energies $D_\pm=\mathrm{diag}(|j|\mp vj)$. Put $U=(W\ W)$ and $J=\mathrm{diag}(1,-1)$ in block notation. The moving-frame energy matrix and frequency generator are

$$
H=\mathrm{diag}(D_+,D_-)+U^T R U,\qquad L=JH,
\qquad R=\begin{pmatrix}-21&26.2\\26.2&0.4\end{pmatrix}.
$$

The two rows have disjoint support. For real z inside the free spectral gap, scaling by the positive free part reduces positivity of $H-zJ$ to positivity of $1+S^{1/2}R S^{1/2}$, where

$$
S(z)=W[(D_+-z)^{-1}+(D_-+z)^{-1}]W^T .
$$

At zero, $S(0)=C/(1-v^2)$ with $C=2W\,\mathrm{diag}(1/|j|)W^T$. Thus the first loss of positive energy occurs exactly at

$$
v_E=\sqrt{1+\lambda_{\min}(C^{1/2}R C^{1/2})}=0.90666664
$$

in this truncation. This is earlier than exponential growth. If any shift gives $P=H-zJ>0$, then $L-z=JP$ is similar to the Hermitian matrix $P^{1/2}J P^{1/2}$. The set of admissible pairs $(v,z)$ is convex since the inequality is affine. A positive certificate at one speed and the one at rest cover the interval between them.

Maximizing the smaller two-channel eigenvalue over z and solving for its zero gives a numerical collision near **0.93296349** at frequency 19.230. Dense diagonalization 0.0001 below and above yields growth rates 0 and 1.717. At the old reunion speed 0.954082 the least energy eigenvalue is −13.679 and the growth rate is 22.001. This separates the analytic energy threshold from the numerical growth threshold.

## Mechanical replacement

Let $e_+, e_-$ diagonalize R with eigenvalues $a=18.00071$ and $-b=-38.60071$. Use one column Q of the real displacement pair from #406. The other is its conjugate. Write $u=e_-^T Q$. Keep the positive channel. Give the negative channel a spring connecting it to a mass that can follow u. For the two real spatial quadratures use complex displacement q and scaled velocity p. In units of the field action I the entire converter energy is

$$
E_c/I=a|e_+^TQ|^2+\frac{\Omega}{2}|p|^2+
\left|\sqrt{k}\,u+\sqrt{\Omega/2}\,q\right|^2.
$$

The sign of q sets its axis. Each square is nonnegative. Adding the strictly positive free field energy for $|v|<1$ leaves equality only for the zero state. The same similarity argument now proves a real, diagonalizable spectrum for **every** fixed subluminal v, including the reverse arm. The 806-dimensional checks at 0, 0.802, 0.954082 and 0.97 give zero imaginary parts to the reported precision. At 0.954082 the minimum energy eigenvalue is +1.42346.

Even for a varying prescribed speed the isolated converter obeys $dE_v/d\eta=-\dot v P_{field}$ in its translating frame. Since $E_v\ge(1-|v|)|P_{field}|$, its amplification in energy is bounded by $\exp(\int |\dot v|/(1-|v|)\,d\eta)$. This permits work by the moving mouth. The other ports can supply additional energy.

The equations $q'=\Omega p$, $p'=-\Omega q-\sqrt{2k\Omega}\,u$ give the harmonic load

$$
F(\omega)=k\frac{\omega^2}{\omega^2-\Omega^2},\qquad
\omega_0=1024(1-0.802)=202.752,\quad
\Omega=\rho\omega_0,\quad k=b(\rho^2-1).
$$

For any $\rho>1$, $F(\omega_0)=-b$. At the registered $\rho=\sqrt 2$, the largest entrywise error in matching R is $7.2\times10^{-15}$ or less. The static control keeps the off-diagonal g = 26.2. Positive semidefiniteness requires the diagonal product to exceed or equal $g^2$, so equal diagonals g minimize their sum.

The model assumes conformal time for the converter and the same translated spectral profiles as #406. The added mass represents internal motion in the converter, with no separate translational momentum. Its frequency and the choice of one pole are constitutive inputs. A throat geometry has yet to supply them.

### Why matching a single frequency has a cost

For any finite collection of passive masses and springs of this type, diagonalize the internal mass-normalized stiffness and project on the same port direction. With $x=\omega^2$ the response has the form

$$
F(x)=F(0)+\sum_n k_n\frac{x}{x-\Omega_n^2},
\qquad F(0)\ge0,\quad k_n\ge0.
$$

The nonnegative static term is the minimum potential energy coefficient after relaxing the masses. The residues come from squared couplings divided by squared frequencies. Away from poles,

$$
F-x\frac{dF}{dx}=F(0)+\sum_n k_n\frac{x^2}{(x-\Omega_n^2)^2}\ge0.
$$

Consequently at any match to $-b$, **$-\omega_0 F'(\omega_0)\ge2b$** with the prime here denoting a frequency derivative. A flat negative response is impossible in this class. For our spring the slope magnitude in log frequency is $2b\rho^2/(\rho^2-1)$. Raising the pole moves it toward the lower bound. This explains why there is a bandwidth tradeoff even with exact carrier matching. It gives no universal bound on capture.

## Transfer tests

The isolated packet uses the positive hard half of the #406 source profile normalized to unit action. Its free phases would focus at the converter at time zero. Propagate the full constant-speed generator from −1.45 to +1.45 at 0.802, before the soft packet can circle the domain. The backward soft free energy divided by initial moving-frame energy is **17.81%** in the old system, **16.34%** with the spring and **13.91%** in the static control. Relative energy error is below $5\times10^{-14}$. This finite-time test includes the packet bandwidth. Its profile and time interval were chosen for this diagnostic.

The coupled tests use the original 64 modes per sector, real interactions throughout and the #406 clean, conditional launch from zero birth phase. Count the two new amplitudes $z_\pm$ via $q=z_++z_-^*$, $p=-i(z_+-z_-^*)$. Their free action $(|q|^2+|p|^2)/2$ enters the denominator along with both field bands, source and receiver. Only receiver action enters the numerator. S is this fraction at first reunion. Its minimum over the next 0.05 must be at least 90%, and each recoil must be within 5% of target. B excludes the hard launch kick.

| Registered converter | Speed | S | Dwell minimum | A recoil | B recoil |
|---|---:|---:|---:|---:|---:|
| Spring | 0.796 | 34.82% | 33.11% | 90.84% | 34.41% |
| Spring | 0.802 | 39.13% | 36.69% | 89.88% | 36.53% |
| Spring | 0.808 | 42.19% | 38.59% | 88.88% | 34.73% |
| Static | 0.802 | 15.96% | 15.96% | 89.73% | 16.01% |

At 0.802 the old real converter let total action rise from 1.198 to 2.632 during dwell. With the spring it goes from 1.108 to 1.158. The receiver share is already low at reunion, when the new mass carries 29.50% of current action.

### Exploratory change of pole

After seeing the residual motion, vary only the internal frequency and its required matching stiffness. All rows use the same 1.915199 rad launch. The first row repeats the registered run.

| Pole / carrier | Auxiliary share at reunion | S | Dwell minimum | A recoil | B recoil |
|---|---:|---:|---:|---:|---:|
| √2 | 29.50% | 39.13% | 36.69% | 89.88% | 36.53% |
| 2 | 4.31% | 70.86% | 63.57% | 97.02% | 70.03% |
| 3 | 0.43% | 79.97% | 79.56% | 99.36% | 83.17% |
| 4 | 0.62% | 80.82% | 80.63% | 99.48% | 84.27% |

At the highest pole, none of the eight #406 phases passes. The closest sample, $3\pi/8$, reaches 91.18% at reunion, 90.48% minimum, 99.51% A recoil and 94.76% B recoil. Its total action at reunion is 1.071. The B deficit is 0.242 percentage points. The [independent integration](../experiments/closure_ledger/runs/20261218_passive_converter/continuous_near.json) gives 0.947569 versus 0.947580, a difference of 0.0011 percentage points. The [additional checks](../experiments/closure_ledger/runs/20261218_passive_converter/near.json) at 32,768 steps cover phases 1.06 through 1.14 rad every 0.02 at the same pole, plus pole ratios 5 and 6 at $3\pi/8$. These coarse probes also give no pass. They do not exclude narrow windows between samples. None of these phases replaces the conditional launch.

## Can the expanding arm supply the initial state?

Start with the positive, mass-matched soft pair of #406 and empty field, hard mode and converter mass. Integrate to π with both mouth momenta free. The midpoint screen includes the converter in residual action. It requires absolute hard action and mass within 0.005 of one, other action below 0.005 and the same antipodal and mechanical tolerances as [before](launch_phase_protocol.md).

| Pole / carrier | Hard action in initial units | Hard / current | Other action in initial units | Loaded mass | Antipode miss |
|---|---:|---:|---:|---:|---:|
| √2 | 0.10897 | 9.87% | 0.99510 | 0.94441 | 0.04233 rad |
| 4, exploratory | 0.16754 | 15.24% | 0.93180 | 0.94808 | 0.03974 rad |

Both fail well before a phase-only decision would make sense. At the high pole the receiver bank still holds 0.48404 and the exterior field 0.44300 in initial units. Only 0.00476 remains in the converter. The [inverse preparation test](reverse_preparation.md) follows the timing of soft emission and hard recapture and tests independent birth phases.

## A bound for the coupled contraction

The lab-frame Hamiltonian gives a separate check, even though the two ports move relative to one another. For the three clean starts through η = 5.29, assume temporarily $|p_B|\le5.11$. The derivative of B's mechanical energy with respect to mass is bounded below by $r=0.03738$ as in the [rim calculation](rim_force.md). This follows by evaluating $a(\eta)^2m/\sqrt{p_B^2+a(\eta)^2m^2}$ at the smallest scale factor, ground mass and largest allowed momentum. Convexity in m then bounds the cost of the internal excitations.

For each disjoint projected band with weights w and amplitude B, the free field cost in units of I is at least $P|B|^2$ with $P=1/\sum_j(|w_j|^2/|j|)$. Complete squares with the actual real source and receiver forces. The remaining coefficients satisfy

$$
P_h-\frac{4g_h^2}{r\omega_h}>637,\qquad
P_s-\frac4r\sum_n\frac{g_n^2}{\omega_n}>42 .
$$

Here $P_h=1047.98$, $P_s=114.62$ and the soft sum is 0.67421. The converter contributes a nonnegative energy. Thus the total bounds the unloaded mechanical energy and hence $|p_B|$. It begins below 5.10 and decreases with the scale factor, closing the bootstrap. This finite-interval estimate allows redistribution of energy and changes of action. It gives no asymptotic stability guarantee for the coupled network.

## Numerical checks

The split solver evolves the spring by exact displacement kicks and free rotations. Both the mass and field coordinates enter the kick, and A receives the opposite field momentum increment. The [continuous solver](../experiments/closure_ledger/antipodal_network/storage_crosscheck.py) integrates q and p directly with analytic forces in B's frame. At the conditional launch DOP853 gives B recoil 0.365471 and 0.842191 for the two endpoint poles, within 0.00051 of the 65,536-step split values. For the registered coupled runs the fine work-corrected energy errors are below $2.1\times10^{-6}$ and momentum errors below $10^{-12}$. The first error entry in each run measures physical departure from unit action.

The primary expansion took 131,072 steps and the high pole 262,144 to resolve the phase. Their last changes were 0.00215 and 0.00447 rad. Registered contractions and the four pole ratios use 32,768 and 65,536 steps. The maximum change in their gate observables is 0.00180. The eight-phase follow-up uses 65,536 steps. These are resolution checks on this finite model.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLBACKEND=Agg
python -m experiments.closure_ledger.antipodal_network.passive_converter
python -m experiments.closure_ledger.antipodal_network.passive_spectrum
python -m experiments.closure_ledger.antipodal_network.passive_dispersion
python -m experiments.closure_ledger.antipodal_network.plot_passive_converter
python -m pytest -q tests/test_launch_phase.py tests/test_rim_force.py tests/test_handle_receiver.py tests/test_reciprocal_storage.py tests/test_itinerary_exits.py tests/test_two_mouth_boomerang.py tests/test_phase_matched_aperture.py tests/test_alice_handle_ports.py tests/test_klein_exact_neck_predictions.py tests/test_klein_splitting_law.py tests/test_passive_converter.py
~~~
