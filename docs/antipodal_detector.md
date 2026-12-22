# A classical detector that absorbs with the one-particle norm

22 December 2026. [Protocol](antipodal_detector_prereg.md) ·
[module](../geometrodynamics/waves/antipodal_detector.py) ·
[tests](../tests/test_antipodal_detector.py) ·
[previous step](antipodal_complex_structure.md)

**Result.** Let a small classical oscillator touch the bulk field at a point x and, half a
period later, at the antipode −x. On static R × S⁴ the pair of contacts sees the full complex
amplitude of the field at x. Repeated weakly, it draws classical action from the field in
proportion to |⟨v, f⟩|², the squared one-particle amplitude for the detector's own state v. On
BAM's finite handle the best achievable error falls as a^2.69 with mouth angle a. A registered
argument predicted 8/3.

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
creates none. After m pairs with total angle Θ, the detector holds

$$\sin^2\!\Theta\;\frac{|\langle v,f\rangle|^2}{\langle v,v\rangle},\qquad v_j=h_j/\sqrt{\omega_j}.$$

Every map in the calculation is an exact linear canonical transformation.

## Round S⁴

The error is the largest deviation from this formula over all unit-norm states, at Θ = π/4.

| Pairs m | uptake error | change of total norm |
|---:|---:|---:|
| 1 | 0.117 | 0.836 |
| 8 | 0.0015 | 0.072 |
| 64 | 0.000024 | 0.0087 |

Two controls do not improve with more pairs. Touching the field twice at x, without the antipode, never gets below
0.57. A detector with w_d = 1/2 has the opposite sense of rotation, has error 0.25 at m = 64 and
amplifies: the total norm grows several-fold.

**One pair is a reading, not an exchange.** A single weak pair already gives the right uptake, with
a relative error of about Θ²/3. But the total norm then changes by as much as the detector took up.
The account balances only for many pairs, where the change falls as 1/m.

## Finite handle (registered test)

On the handle J is only approximate. Its phase errors add up over the m pairs, while the contact
error falls with m, so there is a best m. The protocol was committed in `5b45275`, before any
handle calculation with a detector.

| Prediction | Threshold | Outcome |
|---|---|---|
| D1. Best error scales as a^(8/3) | exponent 2.4 to 2.95 | **2.69** |
| D2. Best number of pairs scales as a^(−4/3) | −1.6 to −1.05 | **−1.30** |
| D3. Smaller detectors do worse (a = 0.135) | strictly increasing | 0.0060, 0.0087, 0.0130, 0.0205 for widths 0.35 to 0.13 |
| D4. Antipode still needed (a = 0.09) | error > 0.3 for all m | at least 0.573 |

| a | best error | best m |
|---:|---:|---:|
| 0.04 | 0.00023 | 29 |
| 0.06 | 0.00067 | 17 |
| 0.09 | 0.0020 | 10 |
| 0.135 | 0.0060 | 6 |

Gates: filled cap against the round sphere, 8e-12; mesh and cutoff, 2e-8; symplectic, 1e-13.

The best error is the interesting quantity. On a handle, a longer exchange is not a better one.
A finite throat limits how well any detector of this kind can realise the one-particle weight, and
the limit gets worse for detectors that resolve finer detail.

## What this does not show

- **No events.** The detector's action grows smoothly. Nothing selects one outcome, and nothing
  makes the action arrive in units.
- **The weights are not position probabilities.** Detectors at different points are not
  orthogonal. For width 0.2 the overlap is 0.27 at separation 0.4 and 0.0016 at the antipode. The
  weights of a set of local detectors do not sum to one, as in quantum field theory itself, where
  local detectors have the same overlaps.
- **The detector is supplied.** Something must carry it from x to −x in half a period, or connect
  both places. An antipodal pair of BAM mouths with a shared internal oscillator is a natural
  candidate, but no such coupling has been derived.
- **The frequency is chosen.** w_d = 3/2 (modulo 2) matches the field rule. Why a throat mode
  would have it is open.
- **Free field, conformal coupling, static background, k = 0 on the handle.** These are the
  assumptions of the previous step.
- **One detector.** Joint outcomes, and therefore Bell correlations, are not addressed.

## Next test

Replace the supplied detector by the throat. The neck has its own modes, and both mouths touch the
exterior at antipodal points. The question is whether a neck mode coupled at both mouths obeys the
half-period rule by itself, or whether the required frequency has to be tuned. If it must be tuned,
the detector remains an addition to the geometry.

## Reproduce

```bash
python -m experiments.closure_ledger.antipodal_detector_probe
```

```bash
python -m pytest -q tests/test_antipodal_detector.py
```
