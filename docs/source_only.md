# Can the interval supply its own radiation?

**The two histories with no added homogeneous exterior wave lie on opposite sides of a numerical fold. The original calibration remains unresolved.** Both recoil ratios land inside the 5% band, although the predicted turnaround momenta miss the exact target. A quadratic fit to columns 2 through 5 of the [continuation data](../experiments/closure_ledger/runs/20261219_source_only/continuation.csv) puts the local minimum pole ratio near 4.00263073 at first phase 1.01234. The chosen ratio is only about $1.3\times10^{-6}$ above that estimate.

[Protocol](https://github.com/davidmdrpi/geometrodynamics/commit/9131c88bc1b4b0dca8bdf665ad27fbb1f59ca367) · [Preceding free-field calculation](full_history.md) · [Inputs and diagnostics](../experiments/closure_ledger/runs/20261219_source_only)

## What changed

The registered test fixes the passive pole at four times the carrier frequency. I found no converged solution there satisfying every target. I then varied the pole during grid refinement and selected **4.002632**, an increase of **0.0658%**, within a region with two solutions. This was an exploratory choice after seeing trial results, including recoil. Each change to the pole recomputes the spring and link to preserve the same response at the carrier. The subsequent [throat response calculation](converter_resonance.md) excludes this spring response for the inherited Alice rim with a passive massless elastic contact.

For both reported histories the final pole ratio is identical. The birth momenta, initial soft magnitudes, offset, orbit, simultaneous split and reflected final time are unchanged. Both angles are unknown. Neither impulse is in the equations defining these two roots. We let the common magnitude of the two opposite turnaround momenta emerge, as in the second test of the protocol. Both histories use the assumed antipodal transfer of the bank and converter pair. The exterior passes through π unchanged.

![Two crossings of the selected pole ratio and the current-action shares during history L](../experiments/closure_ledger/runs/20261219_source_only/source_only.png)

The blue curve on the left interpolates nearby continuation samples as a visual guide. L and R mark separately checked solutions. The right panel shows how the field carries most of the action twice. The total varies, so each share uses the simultaneous total.

| Independent two-arm replay | L | R |
| --- | ---: | ---: |
| First birth phase, rad | 1.00541814 | 1.01938025 |
| Second birth phase, rad | −3.37598845 | −3.37046964 |
| Hard launch phase entering contraction, rad | −1.90712202 | −1.91764613 |
| Common momentum magnitude at π | 1.56696750 | 1.56696752 |
| A total impulse / target | 104.2950% | 104.2949% |
| B soft impulse / target | 104.9353% | 104.9609% |
| Incoming exterior action | 0.470308 | 0.471475 |
| Homogeneous remainder, action | 4.74e−19 | 4.81e−19 |
| Largest final component error | 3.30e−9 | 3.34e−9 |
| Hard share at π | 63.16% | 63.12% |
| Soft share at fusion | 68.01% | 67.96% |

A’s ratio follows from its endpoint momenta. B’s soft impulse is independently integrated on contraction. R clears the 105% ceiling by **0.0391 percentage points**. The independent integration and extrapolated expansion impulse agree to better than 0.00001 percentage points. This comparison checks numerical accuracy at fixed parameters. It gives no margin against model changes.

The original exact momentum magnitude is 1.56815758. Both miss by about 0.001190, far above the numerical tolerance. The #406 clean midpoint and storage criteria also fail. L has 0.998857 hard action plus 0.582551 other action at turnaround, where the allowed other action is 0.005. Its sampled total ranges from 1.434 to 1.903.

### Recoil sensitivity along the fold

The [review follow-up](../experiments/closure_ledger/runs/20261219_source_only/fold_recoil.json) compares both sides at the same pole ratios. The [calculation](../experiments/closure_ledger/antipodal_network/fold_recoil.py) uses the expansion impulse, related to the contraction impulse by reflection on a closed history. It replays the six archived continuation samples and L and R. For the two intermediate ratios it interpolates each branch and reruns the dynamics on all six grids. The interpolated rows are approximate solutions with extrapolated square residual norms below $6\times10^{-9}$. Only the last row here has the independent two-arm checks above.

| Pole ratio | Left B / target | Right B / target |
|---|---:|---:|
| 4.0026310 | 104.94150% | 104.95312% |
| 4.0026318 | 104.93621% | 104.95965% |
| 4.0026320 | 104.93531% | 104.96087% |

The right side rises to **104.99204%** at its furthest archived point, ratio 4.002641089. The change from five to six grids at fixed input is below $10^{-9}$ percentage points throughout the twelve replays. This measures discretization sensitivity of the impulse alone. The branch beyond the samples and the location of a possible crossing of 105% remain unresolved. The pole was selected after seeing recoil. These checks use the fitted single spring throughout.

~~~sh
python -m experiments.closure_ledger.antipodal_network.fold_recoil
~~~

## How the source condition works

In the free frame at π define $a_j(t)=e^{i|j|(t-π)} f_j(t)$ and $(Ja)_j=(-1)^j\overline{a_{-j}}$. The actual source integrated from birth gives $a(t)-a(t_b)$. Its advanced integral from fusion gives $a(t)-a(t_f)$. Hence the extra homogeneous wave is

$$
h=\tfrac12[a(t_b)+a(t_f)].
$$

A matched history has $a(t_f)=Ja(t_b)$. Setting the J-even birth component to zero removes h exactly in the boundary ansatz. The incoming field is still substantial because the advanced integral includes later sources. We verify h a second way using the actual final field after independent forward propagation. The largest individual remainder is below $8.5\times10^{-11}$ in amplitude. This decomposition includes every interaction in the exterior equation, including scattering of the field itself. It applies on the split-to-fusion interval. It does not determine a retarded initial state before the split.

There are 804 real odd quadratures and two birth phases. At π, 804 real equations kill the odd field. Antipodal separation and unit bank mass supply the other two. J-odd birth implies equal occupations within each opposite-index pair, hence zero exterior momentum. J-even matching implies the same at π. Conserved momentum then makes the two mouth momenta opposite. Prescribing their magnitude adds one scalar condition. Counting equations alone cannot exclude a solution.

### Which continuity conditions pass?

- Physical mouth positions, momenta and bank mass match to within $10^{-12}$ at π in the independent runs. Every signed field amplitude obeys the reflected condition to within $2\times10^{-11}$. All bank, converter and field components are checked at fusion.
- As specified in the source-only protocol, the earlier extra constraints on initial contacts and auxiliary velocity are reported separately. Both fail. The largest birth port overlap is about 0.093 and the L birth interaction energy is $7.37\times10^{-5}$. The converter velocity reverses under the transfer rule. The maximum traveling-amplitude change is 0.02621 for L and 0.02648 for R. A requirement of continuous local converter velocity would reject both solutions.
- The bank conjugation and converter direction exchange are boundary assumptions. Neither the internal transfer nor uniqueness follows from the external wave equation.

## Tests at the original resonance

| Trial at 4.000000 | Result |
| --- | --- |
| Fit the original targets including momentum | Local least squares from zero incoming coefficients on 8,192 steps stalled with odd norm 0.02154. |
| Predict momentum | A 20,480-step root has odd norm below 5e−11. Replaying that same input with extrapolation raises it to 0.03385. This root fails refinement. |
| Match the field alone | A separate extrapolated field fit reaches odd norm 7.01e−8 but misses antipodal separation by 0.001932 rad and mass by 0.002564. |
| Restore the original pole at the L and R inputs | Odd norms rise to 0.04367 and 0.04376. These controls do not re-optimize the input. |

The search also explored small changes to birth momentum, time and converter offset during continuation. None of these changes is retained. A different branch at the original pole remains possible. The search was local and does not supply a global lower bound.

## Numerical checks and reproduction

Starting with the discrete square root, continue the pole as the time grid changes, using one birth angle as a local coordinate. Near the turn in the relation between angle and pole, inverse interpolation gives two candidate phase pairs. Refine the signed-field equations by Newton steps and rank-one secant updates. The archive preserves continuation points and the last two pre-root iterates on each side. The search involved trial steps and restarts. The commands below verify the saved solutions and reproduce the final inverse steps. The optional cold corrector rebuilds a dense numerical Jacobian from the local continuation seeds and is substantially slower. It does not repeat the exploratory search from scratch.

For the split-map check extrapolate residuals to zero squared step size on 49,152, 65,536, 98,304, 131,072, 196,608 and 262,144 steps. L’s odd norm with the first four, five and all six grids is 2.79e−8, 1.12e−10 and 5.93e−11. R gives 2.80e−8, 1.07e−10 and 4.09e−11. Separate DOP853 integration in the moving bank frame at relative tolerance $10^{-13}$ gives maximum absolute momentum below $4.1\times10^{-13}$ and work-corrected energy error below $3.6\times10^{-12}$ over 257 samples per arm. These are measured errors.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLBACKEND=Agg
python -m experiments.closure_ledger.antipodal_network.source_shoot /tmp/roots.csv
python -m experiments.closure_ledger.antipodal_network.source_only --split
python -m experiments.closure_ledger.antipodal_network.plot_source_only
python -m pytest -q tests/test_source_only.py tests/test_full_history.py
~~~

Omit the first command and the `--split` flag for a compiler-free replay. The split solver uses g++ on Linux. Add `--cold` to the first command for the optional local fit. Each column of `states.csv` holds the 804 odd reals in the [earlier convention](full_history.md), followed by two absolute phases. Columns are L, R, the coarse square root, the original-target trial and the field-only trial. The other two input files append the pole ratio to each column. The two samples at π in `shares.csv` straddle the internal transfer.
