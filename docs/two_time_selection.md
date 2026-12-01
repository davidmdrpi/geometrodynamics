# A two-time single-record constraint on #382's splitter does not give Born frequencies: result

This tests `docs/two_time_selection_protocol.md`, frozen at `4aa166e`.
* **Archive.** `experiments/closure_ledger/runs/20261201_two_time_selection/`, which holds
  `frozen_settings.json`, `probe.json` and `probe.md`.
* **Code.** The extension `two_time_selection.py` (`9389c0a`), the settings (part of the
  freeze) and the runner `two_time_selection_run.py` (`72f4b6c`).
* **A failed first run.** The first registered run computed every cell but failed while
  writing `probe.json`, on a numpy bool. Nothing was written or seen. The fix (`5774e3b`)
  changes only the JSON encoder, and it was pushed before the re-run reported here.

## Verdict

**`UNRESOLVED_NUMERICALLY`, as the registered rules require.** Gate N failed, in one
narrow place.

| gate | result |
|---|---|
| V, validation (w = 0 reproduces #382; the four forms sum to the identity) | pass, worst 1.7×10⁻¹⁵ |
| N, numerics | **fail**: probabilities stable to 2.5×10⁻⁴ (tolerance 2×10⁻³) and no least-action selection changes, but 3 least-action magnitudes move by up to 2.6% (tolerance 1%) |
| H, Born frequencies from measure-weighted selection | **fail** for every registered prior and σ²; the best maximum deviation is 0.25, against 0.02 |
| D, least action selects the larger-weight arm (registered prediction) | **fail** in 17 of 150 cells |

**What the N failure covers.**
* All three cells are (4,36) antipodal near a balanced split. The minimal hidden action
  there is tiny, |w|² = 0.0015–0.04, so a radial step of about 0.001 is a few percent of
  r². The registered tolerance was relative, and it is unsuited to values that small.
  That is a flaw in my protocol design.
* A finer grid (24000 radial points, plus 30000 within |w| ≤ 0.3) converges them:
  0.001522 → 0.001466, 0.006088 → 0.005865 and 0.040027 → 0.039397. In each cell the
  selected arm is unchanged at every resolution. This check is post hoc and does not
  change the label.
* The N failure touches neither the probabilities nor any selected arm.
* H fails by more than 100 times both its tolerance and the probability error. So a
  re-registered least-action grid would leave H's outcome unchanged. Only the ledger
  label would change, to `COUNTEREXAMPLE`.

## What the selection does

**Measure-weighted selection (S1) gives a step, not Born.** Here is P(L | single) for the
(36,36) antipodal assembly at z = 3, J = 2 with a Gaussian prior. The (12,12) open
assembly behaves the same way.

| χ/π | 0 | 1/12 | 1/6 | 1/4 | 1/3 | 5/12 | 1/2 |
|---|---|---|---|---|---|---|---|
| Born weight p_Born = cos²χ | 1 | 0.933 | 0.750 | 0.500 | 0.250 | 0.067 | 0 |
| σ² = 0.05 | 1.000 | 1.000 | 0.999 | 0.500 | 0.001 | 0.000 | 0.000 |
| σ² = 0.5 | 1.000 | 0.999 | 0.846 | 0.500 | 0.154 | 0.001 | 0.000 |
| σ² = 4 | 1.000 | 0.744 | 0.541 | 0.500 | 0.459 | 0.256 | 0.000 |

* **Small priors.** Records form only where the source alone is near the barrier, so the
  arm with the larger share almost always records.
* **Large priors.** The hidden port dominates, and the frequencies flatten toward ½.
* **No single σ² lies in between.** At σ² = 0.5 the χ = π/6 value is close-ish (0.85
  against 0.75), but χ = π/12 is already saturated (0.999 against 0.933).
* **The ring prior** behaves the same way.
* **The best result.** The best registered setting misses Born by 0.25 somewhere in the
  grid. At high σ² the largest deviations reach 1: at χ = 0, z = 3, J = 1, the source
  alone gives L 1.993 < 2, and the single records that are admitted fall in R.
* **This was the expectation registered before the run.** A threshold record weights
  outcomes by the tail of an energy distribution, not by the energy share.

**The records are powered by the hidden port.**
* At a balanced split the source alone never gives a single record, so 100% of admitted
  records draw their energy from w.
* At σ² = 4, 26–51% of admitted records off balance are hidden-powered.
* The global constraint does not distribute the source's redshifted energy. It imports
  energy through the free port, which is the energy-accounting counterpart of the
  postselection.

**Least action (S2) is deterministic, and it follows the hidden-port coupling rather
than the Born weights.** D held in 133 of 150 cells. Its 17 failures share one cause:
the arm that is cheapest to drive through the hidden port wins.
* **At χ = 0 and π/2, z = 3, J = 1** (all four configurations), the source alone leaves
  the illuminated arm just below the barrier (1.993 < 2), and w cannot reach that arm.
  The minimal-action history therefore records in the arm the source never reaches,
  where p_Born = 0, powered entirely by |w|² ≈ 1.0–1.34.
* **In the unequal (4,36) assembly** the 36-mouth arm absorbs hidden-port energy more
  efficiently. Least action picks it at χ = π/12 and π/6, where p_Born = 0.93 and 0.75
  favour the other arm. Near balance it picks the 4-mouth arm, where p_Born = 0.498.

In every cell S2 gives frequencies of 0 or 1.

## What it means

A single-record final condition, imposed on #382's classical splitter through the free
second input port, does not reproduce Born frequencies. This holds as a measure-weighted
postselection with a phase-invariant prior and one tuning parameter, and as a #367-style
least-action selection.
* **Exclusivity.** Selection can impose exclusivity, by construction.
* **Frequencies.** It cannot make the frequencies follow the energy shares. A threshold
  record turns the hidden-port distribution's tail into a step or a flat curve, and the
  records it admits are often powered by the hidden input rather than the source.
* **Where Born-like weights can come from.** In this class of model they would need a
  record whose probability is proportional to absorbed energy, like a rate detector, not
  a threshold. Equivalently, a measure would have to be tuned to the barrier, which is
  a different hypothesis.

## Scope

* This is a classical, linear, prescribed-port model: #382's assemblies, splitter and
  seam, plus a hidden input with the same carrier and envelope.
* The priors are inputs. The global constraint is applied as postselection on the free
  data. It is not derived from a boundary-value problem on the full closed history.
* No pointer couples back into the field. A self-consistent two-time history, in which
  the hidden input is itself determined by the outputs elsewhere in the closed history,
  is not tested.
