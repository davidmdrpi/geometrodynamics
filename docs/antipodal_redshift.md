# Antipodal refocusing on a closed expanding universe delivers redshifted energy: result

This tests `docs/antipodal_redshift_prereg.md`, frozen at `efbb5c1`.
* **Archive.** `experiments/closure_ledger/runs/20261130_antipodal_redshift/`, which
  holds `frozen_predictions.json`, `probe.json` and `probe.md`.
* **Code.** The solver `antipodal_redshift.py` (`ca10d7c`), the predictions
  `antipodal_redshift_predictions.py` (part of the freeze) and the runner
  `antipodal_redshift_run.py` (`439df8b`, committed before the run).

## Verdict

**`CONFIRMED`: the redshift branch.** Antipodal refocusing delivers the emitted energy
times a_e/a_a, and the adiabatic action is conserved. Nothing in the linear exterior
propagation recovers the emitted energy E₀.

| gate | result |
|---|---|
| G1, conformal identity (d = 3, 4; every η_e; both packets) | pass, worst 4.7×10⁻¹³ against 10⁻⁹ |
| G2, exact antipodal image (d = 3, conformal) | pass, worst 1.1×10⁻¹⁵ against 10⁻⁸ |
| G3, adiabatic action and WKB (minimal; d = 3, 4) | pass: J within 3.7×10⁻⁴ of 1, E_ad within 3.4×10⁻⁴ of WKB, against 0.01 and 0.005 |
| G4, redshift branch within 10% (every gated case) | pass, worst 2.7% |
| N, numerics (n ≤ 96, rtol 10⁻¹⁰) | pass, worst 1.4×10⁻¹¹ against 10⁻⁷ |

**Physical energy delivered at the antipode**, divided by the energy emitted, for the
gated packet (k0 = 12):

| η_e | a_e/a_a (redshift branch) | E₀ branch | d = 3 conformal | d = 3 minimal | d = 4 conformal | d = 4 minimal |
|---|---|---|---|---|---|---|
| π/4 | 0.1716 | 1 | 0.1716 | 0.1703 | 0.1716 | 0.1669 |
| π/3 | 0.3333 | 1 | 0.3333 | 0.3322 | 0.3333 | 0.3273 |
| π/2 (mirror time) | 1 | 1 | 1.0000 | 1.0000 | 1.0000 | 0.9865 |
| 2π/3 | 3 | 1 | 3.0000 | 3.0104 | 3.0000 | 2.9477 |

* **Refocusing.** In every gated case, 99.86–99.88% of the energy refocuses within
  0.8 rad of the antipode.
* **The four-dimensional conformal field** (the Maxwell stand-in) refocuses as the exact
  antipodal image of the emitted packet.

## What it means

**The energy follows the scale factor at emission and at absorption.**
* A wave emitted while the universe expands and caught at the antipode arrives with the
  emitted energy times a_e/a_a.
* Caught at the mirror time of a recollapse (π/2 → 3π/2), the same wave arrives with
  its full emitted energy. That is the only way to "recover E₀" here, and it is
  kinematic: the blueshift of the contracting phase undoes the redshift.
* Emitted during contraction (2π/3), it arrives blueshifted, by a factor of 3.

**The action is the conserved quantity.**
* For the conformal field this is exact.
* For the minimally coupled field, the non-conformal case that includes a
  five-dimensional exterior, the energy changes by a little more than the redshift: up
  to 2.7%, matching the WKB prediction to 3×10⁻⁴. The action J changes by at most
  3.7×10⁻⁴.
* The classical counterpart of "one quantum in, one quantum out" therefore holds.
  Nothing in the exterior wave converts one emitted unit of action into the ≈ 1+z units
  that the E₀ branch would need.

**Low frequency (k0 = 2, reported, not gated).** As expected, the minimally coupled
field departs further from the redshift law here, because the mode equation is no
longer adiabatic. This is the classical counterpart of particle creation.
* The delivered energy is 0.77–1.05 times the redshift law.
* The action changes by up to 35% (d = 4, η_e = π/4).
* Even this falls far short of the E₀ branch. At η_e = π/4, d = 4, the delivered
  energy is 0.131 of the emitted, against the 1 that branch requires. The departures
  also go in both directions.

**Two details.**
* In d = 4 the refocused packet is not an exact antipodal image. The low-frequency
  packet arrives more concentrated than it left (cap fraction 0.771 at the antipode,
  against 0.569 at emission).
* One reported, ungated entry is an artifact: J = 11318 for the low-frequency, d = 3,
  minimal case at π/2.
  * There the n = 0 mode has ω₀² = −(a''/a), which is exactly zero at π/2 and 3π/2.
  * Rounding makes ω₀² equal to −6×10⁻¹⁷ at emission, where the mode is excluded, and
    +1.8×10⁻¹⁶ at absorption, where it is included with ω₀ ≈ 10⁻⁸.
  * The excluded energy fraction, 9.5×10⁻⁵, is reported in the archive. The gated
    packet has no weight in that mode.

**The canonical energy** of the minimally coupled field, an extra observable, differs
from E_phys by up to about 10% for the gated packet and much more for the
low-frequency one. It does not change the branch decision.

## Scope

* These are test fields on a prescribed background, a(η) = 1 − cos η, with scalar
  proxies for Maxwell.
* There are no mouths, throats, absorbers or wormhole network.
* So the result settles the exterior part of the question only: linear propagation and
  antipodal refocusing deliver the redshifted energy with the action conserved.
* An E₀-recovering mechanism, if BAM has one, would have to come from energy exchange
  with dynamical throats or absorbers. That is not tested here, and it would then have
  to face the cosmological constraints (FIRAS, T(z)) directly.

**The receiver end, added after the verdict.** #381 and #382 take up the receiver half
of the question, with passive mouth assemblies on a single sewn harmonic. Their answer
agrees with this one.
* A matched receiver takes J·ω_obs, the redshifted energy. In #381's z = 3 budget the
  emitter supplies 8, the receiver gains 2 and the background does −6.
* With full (non-rotating-frame) coupling over a two-cycle contact, the action changes
  by about ±10%, from switching work. That is far from the factor 1 + z that recovering
  E₀ would need.
