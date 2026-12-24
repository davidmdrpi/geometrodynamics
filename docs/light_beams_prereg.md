# Protocol: can the neck carry charges that still work the flux detector?

23 December 2026, before any run at the registered mouth angles. [Module](../geometrodynamics/waves/light_beams.py),
[probe](../experiments/closure_ledger/light_beams_probe.py), [tests](../tests/test_light_beams.py).

## Question

In [charge_clock.md](charge_clock.md) two clouds of charge move a wave's action into the throat's holonomy without
outside help. Gravity was left out there. At the Kaluza–Klein coupling the clouds' energy inside the neck would have a
gravitational radius of 2.1 to 2.4 b, far too much for a neck of radius b. Is there a design with r² well below b²
that still transfers most of the action, with gravity in the model?

## Why less charge alone does not help

Less charge weighs less and takes proportionally longer. Without gravity that would still work: for light-like clouds
of width 0.5 with r²/b² between 0.20 and 0.32, the calculation of PR 425 gives best shares of 0.79 to 0.90. But energy
in the neck also delays whatever passes the neck. The clouds always pass it. The waves are spread over the volume and
are delayed less. At a = 0.08 and r²/b² = 0.2 such clouds fall behind the waves by about 0.007 per round trip, for 1,200
round trips. They already move at the speed of light and cannot catch up.

The same delay can be used. On the bare handle, light comes back too early for the two lowest odd waves. Two waves
always refocus completely, after their beat period 2π/(ω₁ − ω₀), and this is longer than a round trip of light by a
gap of 0.8 to 1.2 a³. One particular energy closes the gap. So the timing itself fixes how heavy the charges must be,
and that turns out to be light.

## Model

As in PR 425: a closed Hamiltonian for a neutral conformal scalar of both parities, the loop flux, its holonomy and
every shell of charge, with Z(φ) = exp(gφ) and everything S³-symmetric. Three things are new.

1. **Beams instead of clouds.** Two light-like beams run round the loop in opposite directions. Each fills the whole
   loop with the same energy u per length. Its charge per length is (u/r)(1 + cos(πx/L))/2 around a crest. Such a
   beam reads only the two lowest odd waves. The energy per charge at the crest is r = 5.
2. **Gravity of even beams.** The handle that carries them is a static solution of Einstein's equations. Waves and
   beams move on that solution.
3. **Gravity of the uneven part**, to first order. It pulls the beams together with the energy −λ∮E²/ρ³ ds, where
   E(s) is the uneven part of the energy between the neck and s. It also shifts the waves, and they push back. λ = 1/8 is
   the gravitational radius squared per energy at the Kaluza–Klein coupling.

What holds the neck open is unknown, so its response is an assumption:

- it keeps every sphere at its place and at its radius;
- its energy changes only by the work of stretching along s;
- a stretch by the factor exp(l) adds the pressure (e + p) l exp(−2l) along s, where e and p are its energy density and
  pressure without the beams. At the centre of the neck Einstein's equations allow nothing else, given the first two
  points. Elsewhere it is a choice.

A closed space has no total energy. What the beams hold is therefore taken evenly from the matter that fills the volume.

Still supplied by hand: this support, Z, the detector's restoring force, light-like charges, the beams' energy, and a
start in step with the packet.

## Fixed beforehand

The packet has the shape that one round trip reads, and the action J = κb²/8, where κ is the angle by which one round
trip turns the detector. That is 0.012 to 0.020 b³, a small packet. M* = π/2κ round trips make a full transfer. The
energy u closes the gap. The detector's frequency w follows from the two waves' phases. All of this is calculated from
the static handle, and nothing is searched.

| a | b | gap | u | r²/b² | stretch at the centre | κ | M* | w | calculated share at M* |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.24 | 0.05650 | 0.01162 | 0.01050 | 0.102 | 2.9% | 0.00920 | 170.7 | 2.4979 | 0.988 |
| 0.21 | 0.04346 | 0.00822 | 0.00612 | 0.075 | 2.1% | 0.00539 | 291.4 | 2.4988 | 0.982 |
| 0.18 | 0.03205 | 0.00547 | 0.00336 | 0.055 | 1.5% | 0.00299 | 525.3 | 2.4994 | 0.972 |

The calculated share comes from a trip-by-trip calculation (`calculated_shares`) that does not integrate in time. Each
round trip is one exchange by the angle κ. Between trips every pair of shells pushes and delays each other, and each
wave turns by its own phase.

I chose the design on practice handles with a = 0.16 to 0.30. At the three angles above only static numbers and the
trip-by-trip calculation are known. There has been no simulation in time. A full rehearsal of the probe at a = 0.16, 0.20
and 0.25 passed every check below, so I expect the same here.

## How the numbers are taken

- Every run lasts M* round trips of its own design, rounded: 171, 291 and 525. The runs without gravity have their own
  M*: 188, 311 and 550.
- The share is the action in the holonomy's oscillator over J, taken after each round trip, when both crests are at the
  equator. "Best share" is the largest of these values.
- r²/b² counts the beams' energy inside |s| < b. It is taken at the start and after each round trip, as the largest
  value while the beams, in the shape they have then, pass the neck once.
- Energies are compared between the start and M*, separately in each run. No other run is subtracted.
- An energy error of 10% (P5) leaves the charges, the packet and the detector as designed.
- P1 to P3 use the packet phases 0 and π/2, and each run must pass. The other runs use phase 0.
- The ripple of P7 is measured in the right-moving beam. The other beam starts as its mirror image.

## Gates

G1 and G2 are checked at all three angles.

- **G1.** Odd and even frequencies of the bare handle below 12 agree with `handle_spectrum` on a bisected mesh to 10⁻⁷.
- **G2.** Two calculations of how even beams delay the five lowest odd waves agree to 10⁻³. One uses the waves' stress
  tensor, the other the spectrum of the loaded handle.
- **G3.** At a = 0.18, half the time step, twice the shells and a bisected mesh each change the share at M* by less
  than 0.005.

If a gate fails, the verdict is unresolved.

## Predictions

| | Prediction at all three angles | At a = 0.25, 0.20, 0.16 |
|---|---|---|
| P1 | The detector holds at least 0.95 of the action after M* round trips, and the share stays within 0.02 of the calculated one after every round trip | 0.981, 0.974, 0.963; off by at most 0.008 |
| P2 | r²/b² never exceeds 0.13 | 0.119, 0.072, 0.047 |
| P3 | At M* the odd waves have lost what the detector holds, within 0.01 J. Total energy closes to 0.01 of the detector's energy gain | at most 0.0004 and 0.0006 |
| P4 | Without the beams' gravity, and with the detector tuned anew, the share never passes 0.4. It stays within 0.02 of the calculation | 0.38, 0.26, 0.18 |
| P5 | With 10% too little or too much energy the best share is still at least 0.9, and the share stays within 0.02 of the calculation | 0.95, 0.93, 0.90 with too much, more with too little |
| P6 | A packet out of step by a quarter of a round trip never passes 0.6, by half a round trip never 0.06. Both stay within 0.02 of the calculation | 0.57 at all three; 0.047, 0.034, 0.026 |
| P7 | With the mass of Kaluza–Klein particles, a ripple in the beams grows at the calculated rate within 10%. Without mass the same ripple never exceeds 1.1 times its start | 2%, 4%, 7% too slow; 1.00 |

P1 and P2 together answer the question. P3 checks the books. P4 tests the reason: the beams' own weight keeps them in
step. P5 asks how exactly the energy has to be right. P6 is a control.

P7 is about the carriers. Particles whose charge comes from Kaluza–Klein reduction have a mass of at least √(8/3) = 1.63
per charge in these units. To keep step they need far more energy per charge, here r = 40. Then a faster shell overtakes a
slower one, gravity pulls both together, and ripples grow. The run starts with 12 ripples in the loop, made by shifting
the shells by up to 10⁻⁶. It has no charge, so that only gravity acts. The rate is a fit to round trips 46 to 90. The
calculated rates are 0.061, 0.057 and 0.048 per round trip, and a full transfer would take 1,700 to 7,900 round trips.
If P7 passes, these particles cannot be the carriers.

| P1 | P2 | Reading |
|---|---|---|
| Passes | Passes | In this model a design exists that the neck can carry and that transfers nearly all of the action. |
| Fails | Passes | Light enough, but the beams or the detector lose step. |
| Passes | Fails | The transfer works, but the beams bunch up in the neck. |
| Fails | Fails | The design does not survive smaller necks. |

If P3 fails, P1 cannot be used. If P4 fails while P1 passes, the transfer works for another reason than the one given.

## What a success would not show

- That the neck is stable. The support is assumed to hold every sphere. Whether anything does so is the open problem of
  [neck_restoring.md](neck_restoring.md).
- Where the charges come from. They need almost no mass, and nothing here supplies them.
- That a wave packet as short as in PR 425 can be absorbed. The packet here has two waves and is as wide as the space.
  The contacts are no longer brief: the exchange goes on all the time.
- That little energy is involved. The beams hold 7,000 to 22,000 times the energy that the detector gains.
- Anything beyond the S³-symmetric motion of a classical model. The transfer is reversible, with no discrete events,
  probabilities or ħ.

## Added after review

24 December 2026. The three points above about the support imply something that I had not seen. Its extra pressure along s
jumps at the mouth. Einstein's equations then need a thin layer on that sphere, with a pressure along the sphere and no
energy. The probe always included it, so no number changes. [light_beams.md](light_beams.md) gives its size and compares a
support without a layer.
