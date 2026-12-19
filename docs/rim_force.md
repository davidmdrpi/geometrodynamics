# A scalar line force at the Alice rim

**The real rim force fails the phase-zero recoil test.** At 0.802 it gives B 82.44% of target recoil and increases total oscillator action by 20.26% at reunion. The receiver holds 82.43% of that current action. The exchange-only approximation gives 94.18% storage but misses these effects at this strength. The force law fixes relative couplings to every radial resonance with one inherited strength.

This experiment is mixed. Only the soft rim coupling includes the terms that change action. The hard source and converter retain the exchange approximation. See the [expansion and launch-phase test](launch_phase.md) for a real-coordinate completion of all three contacts and a new storage denominator.

[Protocol frozen before the runs](https://github.com/davidmdrpi/geometrodynamics/commit/d51bdc018508422f8e28ec384932293ac34c3abf) · [Rim law](../experiments/closure_ledger/antipodal_network/rim_force.py) · [Archive](../experiments/closure_ledger/runs/20261212_rim_force/)

![Storage converges as radial modes enter. Restoring the real force makes action and recoil sensitive to launch phase.](../experiments/closure_ledger/runs/20261212_rim_force/rim_force.png)

## From boundary work to the mode coefficients

Keep the existing optical soft amplitude B at the moving receiver, and let its real part exert a line force on the internal scalar displacement. The angular dependence is proportional to $\cos\phi+\sin\phi$. Work in the inherited winding-one, equator-even subspace. On the full handle this corresponds to the symmetry projection of the load, with related loads on the two rims. A single unrestricted load could excite the omitted parities.

At inner angle 1 radian the rim is at $L=-\log\tan(1/2)$, between equator 0 and waist $2L$. In unit handle time the free quadratic action for either real sector is proportional to

$$
\frac12\int dt\,dx\,[\rho^2\Phi_t^2-\Phi_x^2-\Phi^2].
$$

A line source adds a term proportional to $F(t)\Phi(L,t)$. Varying it gives continuity of displacement and the jump $\Phi_x(L^-)-\Phi_x(L^+)=F$. Thus the generalized force on a real eigenmode is its trace $u_n(L)$ times F. Use $\int\rho^2u_nu_m\,dx=\delta_{nm}$, frequencies $\nu_n$ on the unit geometry and $\omega_n=\nu_n/b$ in proper time. In canonical variables the displacement coordinate is $(z_n+z_n^*)/\sqrt{2\omega_n}$ up to common field normalization. Absorb the sign, rim measure, length factors and common normalization into κ. Mode signs are chosen for positive traces.

$$
g_n=\kappa\,\frac{u_n(L)}{\sqrt{\nu_n}},\qquad Z=\sum_n g_n z_n,\qquad
\frac{H_{\rm rim}}{I}=4\,\mathrm{Re}(B)\,\mathrm{Re}(Z)
=2\,\mathrm{Re}(B^*Z)+2\,\mathrm{Re}(BZ).
$$

The first term alone generates the exchange model. Both terms together give the real force. Each half-step of the latter is an exact shear because the real parts of B and Z stay fixed during the interaction. The opposite of the field momentum increment goes to B's mouth. Free receiver motion uses the proper frequencies in the mass as before. The interaction uses conformal time, a choice inherited from #406. Only this soft contact is changed. The source and converter still use the earlier action model.

**Inputs and scale.** The one-radian angle was a free design choice and the length $b=0.04584221$ was matched at 0.802. Geometry alone leaves κ free because multiplying the interface work by any constant leaves the isolated handle unchanged. The primary calibration sets the norm of the first two coefficients to the inherited 4, once. It gives κ = 3.313240, $g_N=3.231144$ and $g_D=2.357903$. Every added line keeps the same κ. In particular, the total coupling norm grows from 4 to 7.52 by 128 modes per sector. Renormalizing it to 4 at every cutoff would progressively turn off the fundamentals.

## Independent sum rule

The relevant static response is weighted by inverse frequency. At zero frequency the unit Green function solves $(-\partial_x^2+1)G=\delta_L$ with Neumann equator and either Neumann or Dirichlet waist. Seen from the rim, a segment contributes outward logarithmic derivative $\tanh L$ at a free end or $\coth L$ at a fixed end. Adding the two and inverting gives

$$
G_N(L,L)=\tfrac12\coth L,\qquad G_D(L,L)=\tfrac12\tanh(2L),\qquad
C=\sum_n\frac{g_n^2}{\omega_n}=b\kappa^2(G_N+G_D)=0.67615844.
$$

This makes the load bounded in the energy norm, $|Z|^2\le C\sum\omega_n|z_n|^2$, without assuming square summability of the bare coupling vector. It also gives a cutoff-independent second calibration. Equating C to $4^2(M^{-1})_{11}$ of the previous pair gives κ = 2.944140. The matching refers to the inverse-frequency moment in the same convention, before the extra factor from taking real quadratures.

At 128 modes per sector the spectral sum recovers 99.86% of C. An independent boundary solver integrates from each end for the positive Laplace parameters 0, 1, 4, 16. It compares the rim displacement from a unit load against $\sum u_n(L)^2/(\nu_n^2+s^2)$ in each sector. Absolute errors are below 0.001. Subtracting the known static truncation error leaves less than $6\times10^{-7}$ on those samples. No tail correction enters the trajectories. A finite static moment does not prove uniform time-domain convergence.

## What survives the cutoff test?

At 0.802 the projected model puts 55.44% of initial action in the lower fundamental, 38.46% in the upper and 0.28% in all overtones together. Both lines clear the registered 20% threshold. At 16,384 steps the storage sequence for 1, 2, 4, 8, 16, 32 and 64 modes per sector is 92.77%, 93.49%, 93.95%, 94.08%, 94.14%, 94.17% and 94.18%. The first plot adds the refined 128 result.

| Projected model | Stored | A / target | B catch / target | Dwell minimum | Coupled tests and dwell |
|---|---:|---:|---:|---:|---|
| 0.796 | 89.37% | 101.82% | 93.11% | 88.74% | Fail |
| 0.802 | 94.18% | 101.94% | 98.08% | 92.75% | Pass |
| 0.808 | 92.63% | 101.36% | 96.92% | 90.79% | Pass |
| 0.812 | 88.61% | 100.49% | 93.36% | 86.74% | Fail |

The comparison speeds were already known from #406. They use 64 modes per sector and 32,768 steps. The design row uses 128 and 65,536. The gates are ≥90% at first positional reunion, both signed impulses within 5% of target, and a separate minimum ≥90% over the next 0.05 with coupling on. The static calibration also passes at 0.802 with 93.32% stored and B at 97.14% at 128 and 32,768.

## What changes with real displacement?

The discarded term carries twice the common phase. For total normalized oscillator action N, Hamilton's equations give $dN/d\eta=-4\,\mathrm{Im}(BZ)$, while the field and mouth momenta still balance. Action fractions below have the **initial** action as denominator. Occupation can exceed 100% without violating the energy balance.

| Real force at 0.802 | Stored | Total action | B catch / target | Dwell minimum |
|---|---:|---:|---:|---:|
| Primary, phase 0 | 99.12% | 120.26% | 82.44% | 95.94% |
| Static calibration, phase 0 | 90.43% | 99.98% | 94.16% | 90.30% |
| Primary, phase π/2, exploratory | 97.07% | 102.90% | 98.21% | 96.01% |

All three use 128 modes per sector and 65,536 steps. A's impulse is within 2% throughout this table. Both registered phase-zero forces fail on B recoil. The static case at 128 modes per sector gives 0.941609, **0.008391 below the 0.95 floor**. The change from 32,768 to 65,536 steps is 0.000778. Assuming second-order convergence, the fine-step error estimate is 0.000259. At 64 modes per sector the same fine grid gives 0.941492 versus 0.941233 by [independent continuous integration](../experiments/closure_ledger/runs/20261212_launch_phase/static.json), a difference of 0.000259. The 64 to 128 mode change at 65,536 steps is 0.000117. These numerical estimates carry no rigorous error bound. Even the almost unchanged final action in the static case hides a 23.73% excursion during evolution.

After seeing the discrepancy, we varied the initial hard amplitude from 1 to $e^{i\theta}$ at eight equally spaced phases on $[0,\pi)$. A sign flip is redundant. At 64 modes per sector and 32,768 steps, π/4, 3π/8 and π/2 pass the raw storage, recoil and dwell thresholds. None conserves action. Replaying with receiver action divided by current total action at every sample leaves only 3π/8 and π/2 passing this mixed-model scan. At π/4 the receiver fraction falls to 86.48% in the dwell interval. The refined π/2 trajectory still departs by up to 21.81% from unit action. Choosing a phase after inspecting this scan would leave the preparation unexplained. The [next experiment](launch_phase.md) transports the phase from the expanding leg.

## Numerical and physical checks

- With the projected primary, doubling 64 to 128 modes per sector at fixed 32,768 steps and 4,096 panels per half segment changes the gate and dwell fractions by less than 0.00008. Doubling steps again changes them by less than 0.00001. The 64-mode spatial check doubles panels from 2,048 to 4,096. The real force needs the extra time refinement. The phase-zero primary dwell changes by 0.0072 on the initial 16,384 to 32,768 comparison and by under 0.002 on the last doubling at 128.
- Continuous DOP853 evolution in B's frame with analytic forces gives projected storage 0.941769 and real storage 0.990317 at 64 modes per sector. The real B impulse ratio is 0.824420. Against the respective 32,768 and 65,536 step results, the three gate differences are below 0.00001 and 0.0005. The two integrators share the modal inputs. The independent boundary calculation checks those separately.
- The archive's `errors` array gives maximum sampled absolute departures in action, canonical momentum and energy corrected for background work. Entry one measures physical variation for the real force. Entry two stays below $10^{-8}$ and entry three below $2\times10^{-5}$. The `joint` flag tests only reunion occupations and impulses. It makes no action-conservation or dwell claim.

### Positive excitation energy without assuming conserved action

This bound assumes exchange interactions at the hard source and converter. It does not extend directly to the real network of #406. Its converter loses positive moving-frame energy at v = 0.90667. The [passive replacement](passive_converter.md) admits a separate energy estimate with all three forces real.

Bootstrap $|p_B|\le5.11$ through η = 5.29. For the prepared masses and scale factor the convex lower bound on the proper rate is $r=0.03738$ rounded down. Follow the [earlier square completion](reciprocal_storage.md) for the source and hard band. The hard pivot $D_h=904-21-97.4^2 I/(0.06r)$ exceeds 779. Drop the nonnegative soft diagonal. For soft harmonics the remaining cost is at least $d_j=|j|-26.2^2/D_h>30$. Weighted Cauchy gives a cost of at least $P|B|^2$ with $P=(\sum |w_j|^2/d_j)^{-1}=113.73$ for the frozen catch weights. The real interaction costs at most $4|B|\sqrt{C\sum\omega_n|z_n|^2}$. Completing the last square leaves $P-4C/r>41$ using the primary C, the larger of the two calibrations. The finite spectra also satisfy this bound.

Thus total energy exceeds the unloaded mechanical baseline, hence bounds $|p_B|$. Energy starts below 5.10 and decreases on contraction through explicit scale dependence alone, so the bootstrap closes by continuity. This statement applies to the reduced Hamiltonian. A local gravitational stress tensor, a causal detached packet and a unique absolute coupling remain open.

## Reproduce

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLBACKEND=Agg
python -m experiments.closure_ledger.antipodal_network.rim_force_probe
python -m experiments.closure_ledger.antipodal_network.rim_force_checks
python -m experiments.closure_ledger.antipodal_network.plot_rim_force
python -m pytest -q tests/test_rim_force.py tests/test_handle_receiver.py tests/test_reciprocal_storage.py tests/test_itinerary_exits.py tests/test_two_mouth_boomerang.py tests/test_phase_matched_aperture.py tests/test_alice_handle_ports.py tests/test_klein_exact_neck_predictions.py tests/test_klein_splitting_law.py
~~~
