# The neck of the handle returns its state with the wrong phase

22 December 2026. [Protocol](neck_detector_prereg.md) ·
[module](../geometrodynamics/waves/neck_detector.py) ·
[tests](../tests/test_neck_detector.py) ·
[previous step](antipodal_detector.md)

**Result.** The [antipodal detector](antipodal_detector.md) is an added oscillator that keeps its
state for half a period. BAM's own neck joins two antipodal mouths, so it could have taken that role
for free. Three separate things were measured, for this geometry and a free conformal scalar:

1. **Decay.** The amplitude of an isolated neck resonance decays on a timescale of about 2b, where b
   is the neck radius. The neck has no trapped mode that could store a state.
2. **Return.** On the closed handle the state comes back. The wave leaves through both mouths, is
   refocused by the universe, and 96% to 99.996% of its energy is in the neck again after half a
   period.
3. **Phase.** It does not come back as the half-period rule requires. The phase correlation, which
   is +1 if the rule holds, is −0.36 to −0.53 for the registered packet and +0.69 for a wider one.

So neither packet obeys the rule, but the neck is **not ruled out** as a detector. The registered
criterion for that was not met: two of the three predictions failed as written. An internal
oscillator at the throat can exchange action with a mode of the universe if it is tuned to it.

**Corrected after review.** The first version said that the neck cannot act as the detector, because
its state is gone and returns "with a negative norm". It treated the decay of one resonance of the
isolated neck as if it described the closed handle, and it gave a phase the name of a norm. The
[review of PR 417](https://github.com/davidmdrpi/geometrodynamics/pull/417#pullrequestreview-6453004243)
found both errors.

## Registered test

Predictions and thresholds were committed in `4991d95`, before the run.

| Prediction | Threshold | Outcome |
|---|---|---|
| N1. Decay (registered as "no memory") | decay rate 0.45/b to 0.65/b, k = 0 to 3 | 0.526, 0.507, 0.503, 0.502: in range |
| | single-resonance survival over half a period < 1e-6 at a = 0.3 | 6e-9: in range |
| | within 10% of the leading WKB value | **failed** for k = 0: 24% off |
| N2. Wrong phase | defect 1 to 3 at a = 0.1, 0.15, 0.2, 0.3 | **failed** at a = 0.1: 3.07, 3.00, 2.92, 2.73 |
| | outside control < 0.01 for a ≤ 0.2 | 1e-6, 3e-5, 3e-4: in range |
| N3. Tuning | half width 1.8Ω to 2.2Ω | passed: 2.00Ω for both modes |

- **N1** failed because the WKB estimate is poor for the lowest resonance. The computed value is
  ωb = 0.997 − 0.526 i, against 1.35 − 0.56 i. The decay rates are as
  predicted.
- **N2** failed because the rule is broken more than I allowed for. The defect is 0 if the rule
  holds, 2 for random phases and 4 if every phase is −i.

**The first run was unresolved.** Its resonance solver missed gate G1 (2.4e-5 against 1e-6) because
of rounding. I replaced the solver by an inward integration and changed no prediction or
threshold. G1 is now 8e-13 and G3 4e-15. G2 at first covered only the packet
in the neck. It now includes the outside control, and its largest change is 0.0028 against a limit
of 0.01. All archives are kept. The same two predictions fail in each.

## Decay and return

The neck is the top of a potential barrier, not a well. With outgoing waves its resonances have
frequency close to (k+1)/b and lose amplitude at about 1/(2b). At a = 0.1, b is 0.01. The survival
figure in N1 extrapolates one such resonance. It says nothing about what the
closed handle sends back, and it is not the time a packet needs to clear the neck. That is set by
the neck's half-length S = sin a cos a. The registered packet still has 82% of its energy inside at
time S and at most 3.3% at 2S, for all four mouth angles. At time 2b, 93% is inside at a = 0.3 and
more than 99.99% at the smaller angles.

*Exploratory, after review.* The registered packet evolved on the closed handle, from rest,
with modes up to 8/b:

| a | neck energy at π/2 | neck energy at π | field at the centre, φ(π)/φ(0) |
|---:|---:|---:|---:|
| 0.1 | 2e-11 | 99.996% | −0.38 |
| 0.15 | 6e-11 | 99.90% | −0.45 |
| 0.2 | 1e-10 | 98.67% | −0.51 |
| 0.3 | 5e-7 | 96.43% | −0.62 |

A separate finite-difference calculation gives the same energy fractions at π. The values at π/2
depend on the cutoff: at a = 0.1 they are 1e-8, 2e-11 and 8e-14 for modes up to 6/b, 8/b and 10/b.
That the neck is nearly empty does not depend on it, so this is refocusing and not storage.

## The phase on return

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
about the neck centre contains only even modes.

The **phase correlation** is the norm-weighted mean of Im z. Each |z| is 1, so the one-particle norm
itself is conserved. The correlation says whether transport acts as `i` on the packet. If it is
negative, the transport fails the positivity test for a complex structure on that state. Its sign
depends on the packet:

| Packet at a = 0.1 | phase correlation | neck energy at π |
|---|---:|---:|
| registered, exp(−(s/b)²) | −0.53 | 99.996% |
| wider, exp(−(s/3b)²)(1 − s²/S²)², S = sin a cos a | +0.69 | 99.93% |

For the registered packet at a = 0.15, 0.2 and 0.3 it is −0.50, −0.46 and −0.36. The wider packet
has lower frequencies, where even modes are closer to `i`.

There is a simple picture for short waves. On S⁴ a wave converging on a pole passes through a focus
and picks up a phase there. On the handle it enters one mouth, leaves by the other and returns to
the neck without that focusing phase. The energy comes back, but the `i` does not.

## What an internal oscillator can do

A constant coupling at both mouths needs no switching, so it is not driven like the three-contact
detector. It still has two limits:

- **It must be tuned.** The peak uptake exceeds one half only within approximately 2Ω of the shifted
  resonance. For the lowest mode the crossings are at −1.98Ω and +2.02Ω from the bare mode. A full exchange takes
  π/(2Ω), so half width times exchange time is about π. A slower exchange needs a more exact frequency.
- **It selects a frequency, not a place.** It takes up the action of one mode and not the local
  packet that the contact detector sees.

Nothing in the model fixes the oscillator's frequency. The neck's own scale is 1/b, far above the
low modes, where the half-period rule holds best.

## What this does not exclude

- This neck, with a packet whose phase correlation is close to +1, or with a contact scheme that
  uses the phase it does return.
- Other necks. A long or flat-bottomed throat could trap modes. This one is fixed by matching to S⁴.
- Fields with mass, charge or spin, and a throat with its own matter shell.
- Nonlinear throats. Everything here is linear, and a linear system cannot select one outcome. The
  question of discrete events is untouched.

## Next test

The detector problem now splits in two. The first part is whether the returning state can serve
at the second contact: which packets come back with phase correlation near +1, and does a coupling
to them reproduce the weight |⟨v, f⟩|²? The second is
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
