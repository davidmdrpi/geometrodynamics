# The neck of the handle is not the antipodal detector

22 December 2026. [Protocol](neck_detector_prereg.md) ·
[module](../geometrodynamics/waves/neck_detector.py) ·
[tests](../tests/test_neck_detector.py) ·
[previous step](antipodal_detector.md)

**Result.** The [antipodal detector](antipodal_detector.md) is an added oscillator. BAM's own neck
joins two antipodal mouths, so it could have taken that role for free. It cannot, for this geometry
and a free conformal scalar. A disturbance in the neck is gone after a time of about 2b, where b is
the neck radius, and what returns half a period later has a negative norm instead of the positive
one that quantum theory needs. An internal oscillator at the throat can exchange action with a mode
of the universe, but only if its frequency is tuned to that mode.

**Two of the three registered predictions failed as written.** Both missed on a number, not on
direction. The protocol allowed the conclusion "ruled out" only if N1 and N2 passed, so the
statement above rests on the measured values and was drawn after the run.

## Registered test

Predictions and thresholds were committed in `4991d95`, before the run.

| Prediction | Threshold | Outcome |
|---|---|---|
| N1. No memory | decay rate 0.45/b to 0.65/b, k = 0 to 3 | 0.526, 0.507, 0.503, 0.502: in range |
| | survival over half a period < 1e-6 at a = 0.3 | 6e-9: in range |
| | within 10% of the leading WKB value | **failed** for k = 0: 24% off |
| N2. Wrong phase | defect 1 to 3 at a = 0.1, 0.15, 0.2, 0.3 | **failed** at a = 0.1: 3.07, 3.00, 2.92, 2.73 |
| | outside control < 0.01 for a ≤ 0.2 | 1e-6, 3e-5, 3e-4: in range |
| N3. Tuning | half width 1.8Ω to 2.2Ω | passed: 2.00Ω for both modes |

- **N1** failed because the WKB estimate is poor for the lowest resonance. The computed value is
  ωb = 0.997 − 0.526 i, against 1.35 − 0.56 i. The decay, which is what matters here, is as
  predicted.
- **N2** failed because the rule is broken more than I allowed for. The defect is 0 if the rule
  holds, 2 for random phases and 4 if every phase is −i.

**The first run was unresolved.** Its resonance solver missed gate G1 (2.4e-5 against 1e-6) because
of rounding. I replaced the solver by an inward integration and changed no prediction or
threshold. G1 is now 8e-13, G2 7e-7 and G3 4e-15. Both archives are kept. The same two predictions
fail in both.

## Why the neck cannot remember

The neck is the top of a potential barrier, not a well. Its resonances have frequency close to
(k+1)/b and lose amplitude at about 1/(2b). At a = 0.1, b is 0.01, so the memory is some 150 times
shorter than half a period.

## Why the phase is wrong

*Exploratory, after the run.* The table gives z = P exp(−iπω), the factor from half-period
antipodal transport, at a = 0.1. The rule needs z = i.

| ωb | modes even under P | modes odd under P |
|---:|---:|---:|
| 0.2 | −0.02 + 1.00 i | 0.01 + 1.00 i |
| 0.6 | −0.41 + 0.91 i | −0.05 + 1.00 i |
| 1.0 | −1.00 − 0.00 i | −0.16 + 0.99 i |
| 1.5 | −0.24 − 0.97 i | −0.31 + 0.95 i |
| 3.0 | 0.53 − 0.85 i | −0.54 + 0.84 i |

Odd modes vanish at the neck centre and hardly notice it. Even modes enter the neck, and their phase
turns through −1 near the first resonance towards −i. A disturbance released at rest and symmetric
about the neck centre contains only even modes. Its norm after transport is −0.53, −0.50, −0.46 and
−0.36 for the four mouth angles, where the rule requires +1.

There is a simple picture for short waves. On S⁴ a wave that enters the cap around a pole goes
through and reaches the antipode after half a period. On the handle it leaves through the other
mouth and comes back to where it started. Reading at the antipode is then the wrong place to look.

## What an internal oscillator can do

A constant coupling at both mouths needs no switching, so it is not driven like the three-contact
detector. It still has two limits:

- **It must be tuned.** The uptake exceeds one half only within 2Ω of the mode. A full exchange takes
  π/(2Ω), so half width times exchange time is π. A slower exchange needs a more exact frequency.
- **It selects a frequency, not a place.** It takes up the action of one mode and not the local
  packet that the contact detector sees.

Nothing in the model fixes the oscillator's frequency. The neck's own scale is 1/b, far above the
low modes, where the half-period rule holds best.

## What this does not exclude

- Other necks. A long or flat-bottomed throat could trap modes. This one is fixed by matching to S⁴.
- Fields with mass, charge or spin, and a throat with its own matter shell.
- Nonlinear throats. Everything here is linear, and a linear system cannot select one outcome. The
  question of discrete events is untouched.

## Next test

The detector problem now splits in two. The first part is a throat with a real trapped mode, and
whether anything ties that mode's frequency to the size of the universe. The second is
nonlinearity, without which there are no discrete events. The second is the more important one for
the Born rule. A minimal test is a throat with two stable states and a random background field:
does its switching rate follow |⟨v, f⟩|², and do two such throats ever switch together on a
one-particle wave? Classical threshold detectors are known to have trouble with the second part.

## Reproduce

```bash
python -m experiments.closure_ledger.neck_detector_probe
```

```bash
python -m pytest -q tests/test_neck_detector.py
```
