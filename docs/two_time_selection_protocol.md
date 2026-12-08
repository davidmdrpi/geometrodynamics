# Pre-registration: does a two-time single-record constraint on #382's splitter give Born frequencies?

Commit this file, `experiments/closure_ledger/antipodal_network/two_time_selection_settings.py`
and `experiments/closure_ledger/runs/20261201_two_time_selection/frozen_settings.json` before
any selection is evaluated at a registered setting.

* **Baseline.** #382 at `985489f`, with the hidden-port extension committed at `9389c0a`.
* **Development.** Only angle π/8 and σ² = 0.3 were used, in `tests/test_two_time_selection.py`.
  That covered the w = 0 reproduction of #382, energy accounting and grid convergence.

## Question

#382 drives two matched assemblies through a splitter from one source port. Given the
source, its history is unique: a balanced split gives two records or none. In a closed
two-time history, the splitter's second (orthogonal) input port carries whatever field
arrives from the rest of the history. That amplitude, w, is not fixed by the local
source.

The question: if the global final condition is **exactly one pointer record**, does
selecting histories over w give single-record frequencies equal to the Born weights?

## Model

* **Energies.** The model is #382's, unchanged, with a second input amplitude w at the
  orthogonal port (same carrier and envelope). Each load energy is
  E_i = ω_obs · v†M_i v, with v = (√J, w) and ω_obs = 8/(1 + z). The record is the #367
  barrier, energy 2, after an ideal lossless handoff. Ties within 10⁻⁹ of the barrier
  count as no crossing.
* **Born weight.** p_Born = E_L/(E_L + E_R) at w = 0, frozen in the settings file. It is
  cos²χ for equal arms.
* **The grid.**
  * configurations: (36,36) antipodal, (12,12) open, (4,4) identity and (4,36) antipodal,
    all with a long packet (duration 2048);
  * χ/π ∈ {0, 1/12, 1/6, 1/4, 1/3, 5/12, 1/2};
  * z ∈ {0, 3} and J ∈ {1, 2, 4}.
* **Selection S1, measure-weighted.** w is drawn from a phase-invariant prior, either a
  circular Gaussian with ⟨|w|²⟩ = σ², or a ring, |w|² = σ² with uniform phase. Here
  σ² ∈ {0.05, 0.1, 0.25, 0.5, 1, 2, 4}. Histories without exactly one record are
  excluded. For each cell, report:
  * the acceptance P_acc;
  * P(L | single);
  * the mean admitted hidden action;
  * the fraction of admitted records made by an arm whose source-only energy is below
    the barrier, which are records powered by the hidden port.
* **Selection S2, least action.** The admitted history with the smallest hidden action
  |w|² is selected. This is the variational rule of #367.

## Gates and predictions

* **V, validation.** At w = 0 the forms reproduce #382's partition to 10⁻¹². For every
  registered configuration and angle, the four energy forms sum to the identity to
  10⁻¹².
* **N, numerics.** Doubling the phase and radial grids changes every reported
  probability by at most 2×10⁻³. Doubling the least-action grid changes no selected arm,
  and changes the minimal actions by at most 1%.
* **H, Born from S1 (the test).**
  * A prior and σ² **pass** if, in every cell with P_acc ≥ 0.05, |P(L | single) − p_Born|
    ≤ 0.02.
  * The hypothesis is supported if **any** registered prior and σ² passes. That allows
    one tuning parameter, held fixed across configurations, angles, redshifts and
    actions.
* **D, prediction for S2.** In every cell with |p_Born − ½| > 10⁻⁹, least action
  selects the arm with the larger p_Born. So S2 is deterministic: frequencies are 0 or
  1, not Born. Ties at a balanced split are reported.

## Verdict rules

* **UNRESOLVED_NUMERICALLY** if V or N fails.
* **CONFIRMED** (two-time single-record selection yields Born frequencies on this
  splitter) if H passes for some registered prior and σ².
* **COUNTEREXAMPLE** if no registered prior and σ² passes H.

D is reported separately as a registered prediction.

**Expectation, written before the run and not gated.**
* At small σ², records come mainly where the source alone is near the barrier, so
  P(L | single) approaches a step at p_Born = ½.
* At large σ², the hidden port dominates, so P(L | single) tends to a χ-independent
  value set by how strongly w couples to each load.
* A threshold record weights outcomes by the tail of an energy distribution, not by the
  energy itself, so I expect H to fail.

## Scope

* This is a classical, linear, prescribed-port model: #382's assemblies, splitter and
  seam, plus a hidden input of the same carrier and envelope.
* The priors are inputs. The global constraint is applied as postselection on the free
  data. It is not derived from an action or a boundary-value problem on the full closed
  history.
* No pointer couples back into the field.
