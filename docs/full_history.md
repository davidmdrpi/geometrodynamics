# Two-time matching with a continuous exterior field

**The passive model admits numerical histories that match both mouths and all 804 signed exterior amplitudes, provided an incoming field is allowed.** The two soft birth phases are held fixed. The first solution delivers 93.05% of B’s target soft impulse. A second solution enforces that target and closes to similar accuracy. Both require a substantial free wave and fail the clean-turnaround test.

[Protocol frozen before the search](https://github.com/davidmdrpi/geometrodynamics/commit/7cac89e5c26be8131ec7760221ac8e02d917c3e4) · [Numerical archive](../experiments/closure_ledger/runs/20261218_two_time) · [Prior projected phase test](reverse_preparation.md)

## What closes

| Quantity | B impulse left free | B impulse imposed afterwards |
| --- | ---: | ---: |
| Incoming exterior action | 0.377354 | 0.390272 |
| Homogeneous part of that action | 0.225493 | 0.228219 |
| Free exterior energy at birth | 0.007024 | 0.007928 |
| Hard phase entering contraction, rad | −0.877462 | −0.812139 |
| Hard action at π | 0.997586 | 0.998095 |
| Soft bank at π | 0.194799 | 0.147174 |
| Exterior at π | 0.278177 | 0.344342 |
| Auxiliary pair at π | 0.0000014 | 0.0001922 |
| Total oscillator action at π | 1.470563 | 1.489803 |
| Hard share of current action at π | 67.84% | 67.00% |
| A impulse / target | 100.00% | 100.00% |
| B soft impulse / target | 93.05% | 100.00% |
| Soft share of current action at fusion | 72.60% | 71.93% |

The unit bank mass constrains a frequency-weighted sum. It allows substantial low-frequency action alongside a nearly unit hard occupation. In the first history the other action at π is 0.472977 against the #406 ceiling of 0.005. In the second it is 0.491708. Both also fall short of 90% soft storage at fusion. Total oscillator action varies over the sampled first history from 1.3125 to 1.7741. All shares use the simultaneous total including the field and auxiliary.

A’s net impulse follows from the fixed endpoint momenta. B’s soft contribution is the integral of the soft force alone on contraction. The first value misses the 95% floor by 1.95 percentage points. The second value tests compatibility with that additional scalar constraint. Neither the recoil fit nor the birth angles constitute an independent prediction. The two different hard phases at identical birth angles demonstrate that the matching conditions used here leave phase freedom.

## Boundary data and transfer rule

Use the 0.802 orbit, four-carrier passive pole, real forces throughout, 64 modes in each rim sector and the original converter offset. Start at η = π/3 with both positions zero and momenta (−1.5958660972, +1.5958660972) in converter, bank order. The hard oscillator, overtones and auxiliary start empty. Set the two soft magnitudes by mass matching and fix their angles at 1.2257192714 and −3.0793617368 rad from the earlier projected calculation.

The converter and bank are physical B and A on expansion, A and B on contraction. At π require

$$
q_b-q_c=\pi,\quad (p_c,p_b)=(-u,u),\quad u=1.5681575847,\quad m_b=1,
\qquad f_j=(-1)^j\overline{f_{-j}}.
$$

The role exchange then keeps the physical worldlines and momenta continuous. At the handoff shift role positions by (+π, −π), negate role momenta, conjugate the entire bank and conjugate and swap the auxiliary pair. **Copy the actual exterior amplitudes unchanged**, even when the numerical symmetry residual is nonzero. Integrate forward to the fixed time 5π/3 and compare every component to translated time reversal of birth. For the exterior the comparison uses the signed-index rule above. The bank transfer is an assumed antipodal identification. The calculation provides no local dynamics for transferring the bank between mouths, and covers only the split-to-fusion interval.

There are 1,608 real exterior unknowns and 804 real exterior conditions at π. Four more equations set separation, both momenta and mass. After freezing the protocol we also required zero auxiliary velocity at π (two real equations), and projected the inputs onto the null space of six birth displacement overlaps. These are the complex hard and soft converter ports and the two real bank drives. They remove endpoint interaction energy without setting the traveling amplitudes to zero. The exploratory second solve adds the B soft impulse. No change was made to the geometry, frequencies, contacts or birth phases.

## Does the interval supply its own radiation?

Write the field in the free interaction picture referenced to π,

$$
a_j(t)=e^{i|j|(t-\pi)} f_j(t).
$$

For the actual source along a history, the retarded integral is $a(t)-a(t_b)$ and the advanced integral is $a(t)-a(t_f)$. Their half sum therefore leaves the constant homogeneous remainder

$$
h=\tfrac12[a(t_b)+a(t_f)].
$$

On a matched history the endpoint map is the real-linear involution $(Ja)_j=(-1)^j\overline{a_{-j}}$. Thus h is the J-even projection of the birth field. Its squared norm is **59.76%** of incoming action in the first case and **58.48%** in the second. The corresponding free energies are 0.004761 and 0.005281. This check uses the independently propagated final state.

As a control, zero just the even part of each birth vector and re-evolve the coupled system without refitting. The norm of the forbidden J-odd component at π rises to 0.19756 and 0.20407 respectively (three grids starting at 32,768). This removal also changes the port overlaps. It rules out simply dropping the remainder from these solutions. Existence of a different solution with h = 0 remains open. A direct next test would solve for the odd birth coefficients only, reporting the residual against each boundary condition and allowing the two birth phases to vary independently.

## Numerical checks

For one representative per signed pair (hard positive, soft negative) set $Q=f_j+\overline{f_{-j}}$, $P=-i(f_j-\overline{f_{-j}})$. In the free frame at π the J-odd quadrature is P for even j and Q for odd j. The CSVs give the odd and even complex quadratures divided by √2, so their squared norm equals exterior action.

The shooting code starts from zero incoming field. It uses a damped least-squares warmup penalizing incoming action, then removes that penalty. There is no minimum or uniqueness certificate. A centered difference of the inverse symplectic split flow supplies transposed derivatives. Rank-one secant updates reuse those derivatives. The extra recoil derivative uses a virtual translation of the bank soft port whose conjugate momentum accumulates the soft impulse. The physical offset for this translation is zero. The residual scales separation by 20, momenta by 40, mass by the inverse hard mass increment and the extra impulse by 100.

The original Python split map replays both arms of the 32,768-step discrete solution with maximum terminal error 3.08 × 10⁻¹⁰. For the continuous limit combine residuals on N, 2N and 4N steps with weights (1, −20, 64)/45. Raise N from 16,384 through 65,536. On doubling N again without refitting, the weighted residual norms are 2.69 × 10⁻⁹ and 2.96 × 10⁻⁸ or smaller. The archived discrete and extrapolated birth vectors differ.

Independent DOP853 propagation uses explicit signed forces in the moving bank frame. The table gives maximum absolute component errors, with complex errors measured by magnitude. These are numerical residuals, without rigorous error bounds.

| Case | Relative tolerance | Turnaround | Final boundary |
| --- | ---: | ---: | ---: |
| Free recoil | 1e−10 | 4.63e−8 | 1.84e−5 |
| Free recoil | 2e−12 | 1.63e−9 | 2.14e−7 |
| Free recoil | 1e−13 | 1.63e−9 | 4.50e−9 |
| Imposed recoil | 2e−12 | 1.90e−8 | 2.25e−7 |
| Imposed recoil | 1e−13 | 1.90e−8 | 1.03e−8 |

Over 257 samples per arm at the tightest tolerance, the largest component discrepancy between reflected trajectories is below 2.1 × 10⁻⁸ across both cases. Absolute total momentum is below 1.0 × 10⁻¹¹. The Hamiltonian includes free field energy, the auxiliary oscillator, interactions and both relativistic mouth energies with bank excitation in its mass. Integrating explicit scale-factor work gives maximum work-corrected error below 1.5 × 10⁻¹¹. The energy jump at the role exchange is below 7.3 × 10⁻¹².

## Reproduce

Run from the repository root. The first command after the environment setup replays the archived fields without a compiler. The optional search uses g++ on Linux. Floating-point differences can select nearby members of this underdetermined family. Use the stored inputs for direct numerical comparison.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -m experiments.closure_ledger.antipodal_network.full_history
python -m pytest -q tests/test_full_history.py
python -m experiments.closure_ledger.antipodal_network.history_shoot /tmp/two-time
python -m experiments.closure_ledger.antipodal_network.full_history /tmp/two-time
~~~

The archive includes the discrete seed, both continuous birth vectors, checks for both cases and a sampled history for free recoil. The two rows at π show the respective roles immediately before and after transfer.
