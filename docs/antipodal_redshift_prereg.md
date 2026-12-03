# Pre-registration: does antipodal refocusing on a closed expanding universe deliver redshifted energy?

Publish this file, with `experiments/closure_ledger/antipodal_redshift_predictions.py`
and its output `experiments/closure_ledger/runs/20261130_antipodal_redshift/frozen_predictions.json`,
before any run at the registered emission times.

* **Baseline.** Branch `claude/hopeful-babbage-ps703o`, restarted from `main` at
  `14785ad`. Solver committed at `ca10d7c`.
* **Development.** Done only at η_e = 1.0 and with norm and quadrature checks. Those
  cases are in `tests/test_antipodal_redshift.py`. No registered emission time has been
  run.

## The question

A wave emitted at one mouth refocuses at the antipode of a closed space. If the space
has expanded in between, there are two possibilities for the energy delivered there:
* **Redshift branch.** It is the emitted energy times a_e/a_a, and the wave action is
  conserved. One emitted quantum arrives as one redshifted quantum.
* **E₀ branch.** The refocusing network returns the full emitted energy, for example as
  many soft quanta.

This test asks whether the exterior propagation and the antipodal refocus can, by
themselves, recover E₀.

## Model

* **The field.** A zonal scalar test field on S^d, with d = 3 (four-dimensional
  spacetime) and d = 4 (five). The background is ds² = a(η)²(−dη² + dΩ_d²) with the
  prescribed a(η) = 1 − cos η. That is closed dust in d = 3, and a kinematic background
  in d = 4.
* **The equations.** With φ = a^{−p}χ and p = (d − 1)/2, each zonal harmonic obeys
  χ_n'' + ω_n²χ_n = 0, with:
  * **conformal coupling:** ω_n² = (n + p)². This is the stand-in for four-dimensional
    Maxwell, since both are conformally invariant.
  * **minimal coupling:** ω_n² = n(n + d − 1) − (a^p)''/a^p. This is the non-conformal
    case, standing in for the five-dimensional exterior, where Maxwell is not conformal.
* **Emission.** A time-symmetric packet (χ' = 0) localized at the pole, with Gaussian
  weights in n. Emission is at η_e, and the refocus at the antipode is at η_e + π. The
  emission times are:

  | η_e | π/4 | π/3 | π/2 | 2π/3 |
  |---|---|---|---|---|
  | a_e/a_a | 0.1716 | 0.3333 | 1 | 3 |

  η_e = π/2 is the mirror-time control: there a_e = a_a, so both branches predict 1.
* **Packets.**
  * **Gated:** k0 = 12, width 3, n ≤ 64.
  * **Low-frequency:** k0 = 2, width 1, n ≤ 24. These cases are reported but not gated.
* **Observables at emission and at the refocus.**
  * the conformal-frame energy Ê, and the physical energy E_phys = Ê/a;
  * the adiabatic energy E_ad and the action J = Σ E_n/ω_n, over modes with ω_n² > 0,
    with the energy fraction of any excluded modes;
  * the canonical energy of the minimally coupled field;
  * the fraction of Ê within 0.8 rad of the pole or the antipode.

## Frozen predictions and gates

The predictions are in `frozen_predictions.json`. The tolerances are fixed in the
predictions script.

* **G1, conformal identity.** For d = 3 and 4, every η_e and both packets: Ê(absorb)/Ê(emit)
  = 1 and E_phys(absorb)/E_phys(emit) = a_e/a_a, each to within 10⁻⁹ relative.
* **G2, exact antipodal image.** For d = 3, conformal coupling and the gated packet, the
  antipodal cap fraction at the refocus equals the polar cap fraction at emission to
  within 10⁻⁸.
* **G3, adiabatic action.** For minimal coupling, d = 3 and 4, every η_e and the gated
  packet:
  * |J(absorb)/J(emit) − 1| ≤ 0.01;
  * |E_ad ratio / WKB prediction − 1| ≤ 0.005;
  * the excluded-mode energy fraction is at most 10⁻⁸.
* **G4, branch discrimination.** For every gated case, |E_phys ratio / (a_e/a_a) − 1| ≤ 0.10.
  At η_e = π/4, π/3 and 2π/3 the E₀ branch predicts 1, against 0.17, 0.33 and 3. A pass
  therefore excludes it. At π/2 both branches agree, so that case is a control only.
* **N, numerics.** For every gated case, n ≤ 96 and rtol = 10⁻¹⁰ change each gated
  ratio by at most 10⁻⁷ relative.

## Verdict rules

* **UNRESOLVED_NUMERICALLY** if N fails, or if G1 or G2 fails. Those two are
  identities, so a failure there means the solver is wrong.
* **COUNTEREXAMPLE**, to the redshift branch for this linear exterior, if N, G1 and G2
  pass but G3 or G4 fails.
* **CONFIRMED** if every gate passes.

The low-frequency packet is reported with the same observables. The expectation, not
gated, is that the minimally coupled deviations from the redshift law are larger than
for the gated packet, because the mode equation is no longer adiabatic there. That is
the classical counterpart of particle creation.

## Scope

* These are test fields on prescribed backgrounds, with scalar proxies for Maxwell.
* There are no mouths, throats, absorbers or wormhole network.
* A classical field has no quanta. Its counterpart to the number of quanta is the
  adiabatic action J.
* The test answers one question: can linear exterior propagation and antipodal
  refocusing alone recover E₀? It says nothing about energy exchange with dynamical
  throats.
