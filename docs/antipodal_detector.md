# A classical detector that responds with the one-particle norm

22 December 2026. [Protocol](antipodal_detector_prereg.md) ·
[module](../geometrodynamics/waves/antipodal_detector.py) ·
[tests](../tests/test_antipodal_detector.py) ·
[previous step](antipodal_complex_structure.md)

**Result.** Let a small classical oscillator touch the bulk field at a point x and, half a
period later, at the antipode −x. On static R × S⁴ the pair of contacts sees the full complex
amplitude of the field at x. With suitable contacts it ends up holding classical action in
proportion to |⟨v, f⟩|², the squared one-particle amplitude for the detector's own state v.

On BAM's finite handle the error depends on the contact schedule. With equal kicks, the
registered case, the smallest response error falls as a^2.69 with mouth angle a. A registered
argument predicted 8/3. Three unequal contacts, proposed in review afterwards, are exact on the
round sphere and do much better on the handle, with an error falling as a^4.03.

**This is the quadratic form of the Born rule, not the Born rule.** The transfer is continuous.
There are no clicks, no probabilities and no ħ. The contact at the antipode and the detector
frequency are design choices, not consequences of general relativity.

## How it works

The [complex structure](antipodal_complex_structure.md) of the bulk field is a statement about
the antipode: φ(t+π, −x) = (Jφ)(t, x). An ordinary local detector sees φ at one moment, which
is one quadrature. Its response depends on the phase of the wave. The second contact supplies
Jφ, which is the other quadrature.

Take a detector oscillator q of frequency w_d and the coupling −g Q q, where Q = ∫hφ is the
smeared field. With w_d = 3/2 the detector obeys the same half-period rule as the field, and the
generator of a pair of weak contacts is

$$g\,\big[Q(f)\,q+Q(Jf)\,(Jq)\big].$$

This commutes with J, so to first order it exchanges norm between field and detector and
creates none. In the limit of many weak pairs with total angle Θ, the detector holds

$$\sin^2\!\Theta\;\frac{|\langle v,f\rangle|^2}{\langle v,v\rangle},\qquad v_j=h_j/\sqrt{\omega_j}.$$

Every map in the calculation is an exact linear canonical transformation.

Three quantities have to be kept apart:

- **Response error:** the largest deviation of the detector's final action from this formula, over
  all unit-norm field states at Θ = π/4. This is the registered quantity.
- **Action balance:** the largest mismatch between what the detector gains and what the field loses.
- **Energy:** the contacts are switched on and off, so they can do work even when action balances.

## Round S⁴, equal kicks

The last column is the largest change of the total action, also allowing an excited detector.

| Pairs m | response error | change of total action |
|---:|---:|---:|
| 1 | 0.117 | 0.836 |
| 8 | 0.0015 | 0.072 |
| 64 | 0.000024 | 0.0087 |

Two controls do not improve with more pairs. Touching the field twice at x, without the antipode, never gets below
0.57. A detector with w_d = 1/2 has the opposite sense of rotation, has error 0.25 at m = 64 and
amplifies: the total action grows several-fold.

**One pair is a reading, not an exchange.** A single weak pair already gives the right response, with
a relative error of about Θ²/3. But the total action then changes by as much as the detector took
up. With equal kicks the account balances only in the limit of many pairs, where the change falls
as 1/m. Unequal contacts do not need that limit, as shown below.

## Finite handle, equal kicks (registered test)

On the handle J is only approximate. Its phase errors add up over the m pairs, while the contact
error falls with m, so there is a best m. The protocol was committed in `5b45275`, before any
handle calculation with a detector.

| Prediction | Threshold | Outcome |
|---|---|---|
| D1. Best response error scales as a^(8/3) | exponent 2.4 to 2.95 | **2.69** |
| D2. Best number of pairs scales as a^(−4/3) | −1.6 to −1.05 | **−1.30** |
| D3. Smaller detectors do worse (a = 0.135) | strictly increasing | 0.0060, 0.0087, 0.0130, 0.0205 for widths 0.35 to 0.13 |
| D4. Antipode still needed (a = 0.09) | error > 0.3 for all m | at least 0.573 |

| a | best response error | best m | action balance there |
|---:|---:|---:|---:|
| 0.04 | 0.00023 | 29 | 0.014 |
| 0.06 | 0.00067 | 17 | 0.024 |
| 0.09 | 0.0020 | 10 | 0.041 |
| 0.135 | 0.0060 | 6 | 0.070 |

Gates: filled cap against the round sphere, 8e-12; mesh and cutoff, 2e-8; symplectic, 1e-13.

The response is much better than the balance. At a = 0.135 the field state matched to v gives the
detector 0.503 but loses only 0.433, so the kicks supply 0.070. At these optima the detector is an
accurate meter of the one-particle weight, not a clean absorber of it.

These numbers belong to the equal-kick schedule. They are not a limit set by the throat.

## Three unequal contacts (after registration)

*Exploratory. The schedule, the action balance and the correction above come from the
[review of PR 416](https://github.com/davidmdrpi/geometrodynamics/pull/416#pullrequestreview-6451652861).*

Contacts at x, −x, x at times 0, π, 2π with strengths tan(Θ/2), sin Θ, tan(Θ/2) replace the many
pairs. The two half-periods turn the middle contact into the conjugate shear, and three such shears
make an exact rotation by Θ. On round S⁴ the response error and the action balance vanish to
rounding (3e-16 and 5e-16). Without the antipode the response error is 0.49.

| a | response error | action balance |
|---:|---:|---:|
| 0.04 | 6.1e-6 | 3.1e-6 |
| 0.06 | 3.1e-5 | 1.6e-5 |
| 0.09 | 1.6e-4 | 8.0e-5 |
| 0.135 | 8.3e-4 | 4.2e-4 |

The exponents are 4.03 and 4.05. This matches the a⁴ error of the half-period rule itself at fixed
modes, since the schedule adds no error of its own. Smaller detectors again do worse: the response
error at a = 0.135 rises from 0.0008 to 0.0052 between widths 0.35 and 0.13. No optimum over all
schedules is claimed.

**The energy account does not close by itself.** For the state matched to v on round S⁴, the field
loses energy 1.106 and the detector gains 0.750, while the action lost and gained is 0.5 each. The
contacts carry off the remaining 0.356, because the field amplitude sits at frequencies above the
detector's 3/2. So this is a driven device, not an autonomous absorber.

## What this does not show

- **No events.** The detector's action grows smoothly. Nothing selects one outcome, and nothing
  makes the action arrive in units.
- **The weights are not position probabilities.** Detectors at different points are not
  orthogonal. For width 0.2 the overlap is 0.27 at separation 0.4 and 0.0016 at the antipode. The
  weights of a set of local detectors do not sum to one, as in quantum field theory itself, where
  local detectors have the same overlaps.
- **No autonomous absorber.** Switching the contacts does work on the system.
- **The detector is supplied.** So are the contact times and strengths. Something must carry it from x to −x in half a period, or connect
  both places. The bare neck between BAM's mouths [returns its state without the right
  phase](neck_detector.md) in the cases tested. A shared internal oscillator could do it, but no such coupling has been derived.
- **The frequency is chosen.** w_d = 3/2 (modulo 2) matches the field rule. Why a throat mode
  would have it is open.
- **Free field, conformal coupling, static background, k = 0 on the handle.** These are the
  assumptions of the previous step.
- **One detector.** Joint outcomes, and therefore Bell correlations, are not addressed.

## Next test

Can the throat replace the supplied detector? See [the neck of the handle](neck_detector.md). The neck
does not store a state. The universe returns it after half a period, but the packets tested do not
come back with the required phase. An internal oscillator at the throat works only when tuned.

## Reproduce

```bash
python -m experiments.closure_ledger.antipodal_detector_probe
```

```bash
python -m pytest -q tests/test_antipodal_detector.py
```
