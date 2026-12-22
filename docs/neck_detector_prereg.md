# Protocol: can the neck of the handle act as the antipodal detector?

Registered 22 December 2026, before any calculation of the neck's resonances, of a packet that
starts in the neck, or of a constant coupling on the handle.

## Question

The [antipodal detector](antipodal_detector.md) is an added oscillator. It must keep its state for
half a period, obey the half-period rule, and touch the field at x and at −x. The neck of BAM's
handle joins two antipodal mouths, so it is the natural candidate. Can it do the job without
anything being added or tuned?

## Already derived, not predictions

- In units of b, the neck's radial potential for S³ harmonic k is
  `((k+1)² − 1/4)/(s²+1) + (3/4)/(s²+1)²`. It is a barrier with its top at the centre, not a well.
  The neck can have damped resonances but no trapped mode.
- Leading WKB at the barrier top gives `(ωb)² = (k+1)² + 1/2 − (i/2) √(4(k+1)² + 5)`, so for k = 0
  `ωb ≈ 1.35 − 0.56 i`.
- Far above the barrier a wave crosses the neck without the focusing phase it would pick up at a
  pole of S⁴. Then `z = P exp(−iπω)` tends to ±1 instead of i, and `|z − i|²` to 2.
- An oscillator with a constant weak coupling exchanges action with one resonant mode at rate Ω.
  At detuning δ the largest transfer is `4Ω²/(4Ω² + δ²)` (Rabi). This was checked on round S⁴.

## Registered predictions

- **N1, no memory.** For k = 0 to 3 the lowest resonance has a decay rate (of the amplitude)
  between 0.45/b and 0.65/b, and lies within 10% of the WKB value. At a = 0.3, the widest mouth used,
  less than 1e-6 of the k = 0 amplitude would then survive half a period.
- **N2, wrong phase.** The disturbance `φ = exp(−(s/b)²)`, released from rest in the neck, breaks
  the half-period rule at order one. The norm-weighted mean of `|z − i|²` lies between 1 and 3 at
  a = 0.1, 0.15, 0.2, 0.3. A control packet outside, `exp(−((χ−1)/0.35)²)`, stays below 0.01
  for a ≤ 0.2.
- **N3, tuning.** Give the throat an internal oscillator, coupled equally and constantly at both
  mouths with profile `exp(−(χ/0.35)²)`, at a = 0.1. For Ω = 0.01 the uptake from each of the two
  lowest P-even modes exceeds one half only within a half width of 1.8Ω to 2.2Ω around the mode.

If N1 and N2 pass, the bare neck is ruled out as the detector for this field and geometry. If N3
passes too, an internal oscillator works only when its frequency is tuned to a mode of the
universe to within about its coupling rate.

## Numerical gates

- G1: the resonance solver reproduces the Pöschl–Teller resonance to 1e-6, and the neck resonances
  change by less than 1e-6 between scaling angles 0.9 and 0.7.
- G2: the N2 numbers change by less than 1% when the mesh is bisected and when the cutoff goes from
  6/b to 8/b.
- G3: the constant-coupling maps are symplectic to 1e-8.

A failed gate means unresolved. A failed prediction is reported as failed. Anything added after the
run is labelled exploratory.

## Not tested

Discrete events, probabilities and ħ. All systems here are linear, and a linear system cannot
select one outcome. Necks of other shapes and fields with mass are also outside this test.
