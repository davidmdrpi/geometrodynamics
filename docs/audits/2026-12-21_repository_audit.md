# Repository audit, 21 December 2026

Baseline: `7a0e488` (`main`). Environment: Python 3.13.18, NumPy 2.5.3, SciPy 1.18.1.

The [October foundation audit](../historical_foundation_claims_audit.md) covered the
event, Bell and statistics chain and explicitly left the mass, flavor and
thermodynamic claims unchecked. This audit concentrates on those, and on whether
published probe verdicts still hold at the current commit.

Reproduce sections 1, 2, 4 and 5 and the Compton identity in section 6 in a few seconds:

```bash
python scripts/audit_headline_claims.py
```

No package source, test or README line was changed.

## Status of the findings

Updated 21 December 2026. The numbered sections below describe the repository as audited,
before these changes.

| # | Status |
|---|---|
| 1 | Claims corrected. The ladder is labelled as a fit; no derivation has been found. |
| 2 | Claims corrected, and the offset is now an explicit parameter. The dependence on it is real and remains. |
| 3 | Fixed, after a correction to this audit (see the note at the end of section 3). Stale probe targets were updated, the rejected cutoff claim was withdrawn, and a weekly workflow compares probe verdicts with a baseline. |
| 4 | Fixed. The slope converges with the grid. It still depends on the wall offset and the mode normalisation. |
| 5 | Claims corrected. The pinhole is described as a sum of wall values. |
| 6 | Claims corrected in the README, claims ledger and main documents. |
| 7 | Fixed, except that the probe checks that always pass remain (a test stops their number growing) and the 216 MB of run archives stays in git. |

## Summary

| # | Finding | Severity |
|---|---|---|
| 1 | The lepton ladder is a fit. Substituting its "derived" inputs gives a 16% error in both mu and tau. | High |
| 2 | Two quark "derived residuals" match only at one arbitrary cutoff value. | High |
| 3 | Three published results are now rejected by the repository's own probes. CI does not run them. | High |
| 4 | The throat "charge" Q does not converge with grid size. | High |
| 5 | The "barrier maxima" behind the pinhole are not barrier maxima. | Medium |
| 6 | Several rows marked "Derived" or "Verified" are identities or contain their answer as an input. | Medium |
| 7 | Test coverage, compatibility and documentation problems. | Medium / low |

## 1. The lepton ladder is a fit, and its derivation does not reproduce it

README marks the ladder **Closed**, with "zero free parameters at scan time", and says
all four baseline parameters "are now identified" with geometric invariants. Putting
those identified values into the locked Hamiltonian, with nothing retuned:

| Inputs | mu error | tau error |
|---|---:|---:|
| Locked fit values | -0.04% | +0.12% |
| transport = 8 pi | +8.04% | +8.17% |
| resistance = 7 pi/100 | -6.44% | -6.35% |
| both | +0.59% | +0.65% |
| pinhole = sum of V_max (22.331) | +15.16% | +15.71% |
| all three | **+15.96%** | **+16.40%** |

- PR #271 reopened the pinhole because of its elasticity (-17.5). The same test was never
  applied to transport, whose elasticity is **+57.3**. Its "+0.13%, Verified" row
  therefore hides an 8% mass error. That error and the resistance error happen to cancel.
- mu/e is an input. `scripts/calibrate_muon_ratio.py` solves the resistance for the exact
  observed ratio, which is why the locked value is `0.217869435878`.
- With beta = 50 pi and action_base = 2 pi held, the remaining three knobs fit **40 of 40
  randomly chosen** (mu/e, tau/e) pairs to 0.1% (mu/e from 20 to 600, tau/mu from 5 to 40).
  Matching the two observed ratios is therefore not evidence for the model.
- Two further constants are not in the published ledger. The off-diagonal decay is
  `alpha_eff = 0.35 * 0.5 = 0.175` (`_build_generation_block`, `action_slope` default).
  README shows `alpha_eff` in the formula without its value. Its elasticity is -31.

**Recommended:** relabel as "Fitted", as the quark ladder already is; add
`alpha_eff` to the parameter count; report elasticity beside every "x% off" claim.

## 2. Quark transport and resistance depend on an arbitrary cutoff

The radial domain is cut at `r = 1 + 5e-4`. The horizon is at infinite tortoise distance,
so the "discrete spectrum" comes from that wall. `docs/hbar_origin_note.md` section 5 already
calls the cutoff-dependent omega "a regularization artefact". The quark
residuals use the same modes, and the dependence was not carried over to them:

| cutoff | omega(1,0) | transport (lock 0.54) | resistance (lock 0.14) | max quark error |
|---:|---:|---:|---:|---:|
| 2e-3 | 1.3296 | 0.979 | 0.259 | 40.3% |
| 1e-3 | 1.1780 | 0.727 | 0.192 | 21.2% |
| **5e-4 (hard-coded)** | 1.0558 | **0.544** | **0.140** | 3.8% |
| 3.52e-4 (README's "derived" cutoff) | 1.0025 | 0.472 | 0.119 | 4.2% |
| 1e-4 | 0.8468 | 0.291 | 0.067 | 23.7% |
| 1e-5 | 0.6553 | 0.135 | 0.026 | 38.8% |

The published +0.70% and -0.02% agreements exist only at `5e-4`. The repository also
claims a different cutoff, `7 pi/62500`, as the derived one. There the two residuals
miss by 13% and 15%. The two claims cannot both be used.

The Tangherlini fluctuation determinant, described as finite and scheme-independent, has the same
dependence: 1.586, 1.656 and 1.720 at cutoffs 5e-4, 1e-4 and 1e-5.

**Recommended:** reopen both rows, and state the cutoff wherever a radial eigenmode is used.

## 3. Published results the repository's own probes now reject

309 of the 382 `*_probe.py` files are not named in any test or workflow. All 309 were
run in an isolated copy and compared with their latest archived run.
- 302 finished cleanly, 3 exited with an error, and 4 exceeded a 9-minute limit
  (`alice_exchange`, `backreaction`, `klein_splitting_law`, `mouth_kick`), so those 4 are unverified.
- 274 have an archived run to compare against. In 266 of them no verdict or pass flag changed.
  (This comparison missed some output layouts. See the correction at the end of this section.)
- These are the ones that need attention:

| Probe | Published | At `7a0e488` | Cause |
|---|---|---|---|
| `inner_boundary_derivation_probe` | "Verified", bridge closes to 0.04% | **"Negative result"**, 0.14%, outside its own 0.1% tolerance | PR #271 operator change |
| `lattice_validation_probe` | determinant ratio 1.57437 | **DISCREPANCY**, 1.58606 | PR #271 operator change; the legacy operator still gives 1.57437 |
| `k5_origin_probe` | `K_5_FROM_BULK_DIMENSION` | **NO_CHAIN** | Matches source text of the old potential; its "D-2 = 3" coefficient belongs to the superseded operator |
| `tangherlini_dynamics_probe` | passing | **crashes**, `KeyError: 'nothing_was_changed'` | renamed key |
| `pde_ring_eigenhistory_probe` | passing | INCONCLUSIVE | 1.19e-10 against a 1e-10 gate; environment rounding |
| `sensitivity_jacobian_audit_probe` | passing | INCONCLUSIVE | rank changes only at the 1e-8 tolerance; environment rounding |

The first three are stale scientific statements: README still quotes 0.04% and 1.57437 without
a caveat. The last two are fragile thresholds, not evidence against the results.
`gamma_offset`, `pinhole_origin` and `transport_resistance_origin` also change
individual candidate flags, as expected from PR #271. `R_outer_self_consistency_probe`
now selects R = 1.2461 while its fixed prose still says 1.262.

`two_regions_probe` exits nonzero by design; its gate failure is documented.

**Recommended:** run every probe in a scheduled job and fail on a changed verdict.

**Correction after review, 21 December 2026.** The comparison above read only top-level
verdicts and lists of checks. A comparison of every verdict text and flag finds 10
differences in 276 comparable probes. Four were not listed above, and a fifth is harmless:

- `gamma_offset_probe` now reports that the lepton pinhole is **not** explained by a barrier
  sum. It used to report that it was. `docs/lepton_axioms.md` already withdraws that claim.
- `transport_resistance_origin_probe` now prefers 7π/100 to 4(ω(1,0) − 1) for the resistance.
- `throat_reflection_phase_probe` keeps its verdict, but γ/(2π) now misses the phase
  by 1.5%, outside the probe's 0.5% tolerance. It used to match to 0.17%.
- `pinhole_origin_probe` has a few candidates that moved across its 5% line. Its verdict stands.
- `history_action_probe` only gained a flag that an existing test already expects.

The first four use the radial operator that PR #271 changed.

## 4. The throat charge does not converge

`throat_du_dr` fits a line through the first grid points from `r = 1`, assuming u vanishes
linearly there. The wall is actually at `r = 1 + 5e-4`, and near it u is linear in the
tortoise coordinate, not in r. The eigenvalue converges and the charge does not:

| N | omega(1,0) | Q |
|---:|---:|---:|
| 40 | 1.055827 | 185.69 |
| 80 | 1.055827 | 52.02 |
| 160 | 1.055827 | 13.26 |
| 240 | 1.055827 | 5.91 |

- Tests check only `Q > 0`, so CI cannot see this.
- "Coulomb law from throat eigenmode: Verified" tests the sparse solver. The code
  imposes the `(1/r^2) d/dr(r^2 dA/dr)` equation and any Q reproduces Q/r. The r^2 flux
  law is an input; a static field on the 5D throat's S3 sections would carry r^3.
- The ratios `alpha_q(l)` do converge with N because the error cancels, but they
  depend on the cutoff (section 2).

**Recommended:** differentiate in tortoise coordinates from the actual wall, and add a
grid-refinement test.

## 5. The barrier maxima are wall values

For l = 1 to 5 the potential peaks at r = 1.342, 1.376, 1.391, 1.399 and 1.404. All lie outside
`R_OUTER = 1.26`. `V_max(l)` is therefore V at the outer wall, a direct reading of the
chosen radius. README's own exact result, a peak at r^2 = 9/5, already implies this.
The true peaks sum to 23.627, which would put mu at -45.5% and tau at -46.6%.

**Recommended:** rename the quantity and drop "barrier height" from the interpretation.

## 6. Labels that overstate what was shown

| README row | Status | What the code does |
|---|---|---|
| Compton closed-form resummation | Derived | F^2 is *defined* as Klein-Nishina divided by the model baseline, so it must reproduce Klein-Nishina. |
| F^2 and masses from one master integral | Derived | K^2 Q equals the same ratio identically. The helicity-flip amplitude is entered in closed form. |
| T from collective modes | Derived | omega_0 = 1/(4M) is "fixed by demanding" the Hawking temperature; the mode factor then cancels. |
| Core scale near the Planck length | Derived | Follows from an assumed density and an N set from the area law. |
| Quark CP phase, "calibration-free five-observable prediction" (PR #159) | DERIVED | Conflicts with the PR #273 row, "NOT a prediction". |
| v4 "net surplus +2" (PRs #163 and #164) | Realized | Refuted by PR #273. Still in README, THESIS and the comment above `LOCKED_QUARK_PARAMS_V4`. |
| CHSH = 2.824, "no imported quantum rule" | Closes operationally | Uses the singlet state and Born-distributed ensembles, which the October audit lists as inputs. |

`bell/bulk_identity.py` still opens by saying it "proves the Bell correlation law from pure
topology alone", which the October audit withdrew.

Retractions have generally been added as new rows while the old rows stay. A reader who stops at
the first matching row gets the retired claim.

## 7. Engineering

**Tests and CI**

- Full suite: 4559 passed, 1 failed, 1 skipped, 1 expected failure, in 21 minutes on 4 cores.
  CI on `main` is green.
- The failure is `test_waves_areal.py::test_the_tangent_frame_is_deterministic_and_not_svd_derived`.
  Python 3.13 dedents docstrings, so the test's `getsource(...).replace(doc, "")` no longer
  removes the docstring. The code is fine. CI covers 3.10 and 3.12, but
  `requires-python` admits 3.13.
- `antipodal_redshift_run.py:85` is a syntax error on the supported Python 3.10.
- 604 of 1723 probe check functions, across 206 files, return a literal `'pass': True` and contain no
  assertion. They cannot fail, so "9/9 passed" overstates what was tested.
- `moving_mouth_review_probe` fails under `python -m` because it imports a sibling by bare name.
- `parity_solvability.py` defines `killing_charges` twice; the first is dead code.
- `ci.yml` sets no `permissions` block. The release workflow does.

**Documentation and size**

- README is 704 KB. GitHub stops rendering at 500 KiB, so everything after that point,
  including Quick Start and the license, is not shown on the project page.
- README's quark table does not match the code. Charm, for example, is listed as 1290.92 MeV and
  computed as 1285.18 MeV. The 1.6% headline still holds.
- README calls plain `pytest` "fast" and offers `pytest -m ""` to add slow tests. Nothing
  deselects slow tests, so both commands run everything.
- 216 MB of run archives are tracked in git.

## What holds up

- The barrier constants (100/81 at r^2 = 9/5, and the integral l(l+2) + 3/2), the neck
  relation R_kk = -3/b^2, the vanishing handle curvature and the finite-mouth matching
  were re-derived symbolically here and agree.
- 266 of 276 comparable, untested probes reproduce their archived verdicts and flags. That is a
  strong record for code that CI never runs.
- All 746 relative links in the Markdown files resolve.
- The recent throat-dynamics work states its open convergence problems plainly in the changelog.
- The README's opening section is candid that quantum theory has not been derived. The
  problem is the older rows below it.

## Not covered

- The neck-evolution, R3 and aperture results were checked only through their existing tests.
- The Lean proof was not rebuilt.
- The neutrino and PMNS chain was rerun but not independently re-derived.
