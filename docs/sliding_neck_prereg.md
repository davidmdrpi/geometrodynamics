# Protocol 2: do the light beams survive when the neck can slide?

24 December 2026, before any run at the three mouth angles below. [Module](../geometrodynamics/waves/light_beams.py),
[probe](../experiments/closure_ledger/sliding_neck_probe.py), [tests](../tests/test_sliding_neck.py). The first test is
in [light_beams_prereg.md](light_beams_prereg.md).

## Why a second test

The first test passed. While it ran I found that its model leaves something out. The detector takes energy from one beam
while it gives energy to the other. The beams then differ by up to 2%, and more energy passes the neck one way than the
other. The first model has no gravity for this difference.

Einstein's equations do not allow a neck at rest to let net energy through. With fixed radii ρ(s) and the stretch A
along s, the ts equation reads 3 ρ′ (dA/dt) / (Aρ) = net flow. At the centre ρ′ = 0. So once the net energy Q has passed,
the neck has moved in its support, by λQ/(2b).

This matters. The end that the energy entered has become heavier and the other end lighter. That pulls still more
energy the same way. Whether the difference grows depends on how firmly the support pushes the neck back.

## The added part

D(s) is the energy difference between the neck and s, less the net energy that has passed the neck. To first order the
new energy is

−λ ∮ D²/ρ³ ds + k λ ⟨D⟩² ∮ ds/ρ³

with ⟨D⟩ the mean over the neck with weight ρ⁻⁴. The first term is gravity and the second the support. Net energy also
sets the clocks at the two ends of the loop apart, and light gains or loses that time in each round trip.

k is the push of the support over the pull of gravity. Suppose that the support moves through the neck as a whole and
that its tension falls with the radius as radius⁻ⁿ. Einstein's equations then give **k = π(1 + n)/16**. Gravity wins for
n < 4.1. In [neck_restoring.md](neck_restoring.md) the same n decides whether the neck keeps its radius (n > 2).

| n | k | |
|---:|---:|---|
| 2 | 0.59 | the neutral support of neck_restoring.md |
| 6 | 1.37 | tension set by a conserved radial flux there |
| 15 | 3.14 | a much firmer support |

The mean is my choice. If D is the same all over the neck, the result is Einstein's. If it is not, the exact form
depends on how the support works inside. I tried two others at a = 0.25, the value at the centre and the weight ρ⁻³.
The detector's frequency then has to be tuned anew, and after that the packet loses the same 0.97 to 0.98.

Everything else is as in the first test, including its assumptions. Still left out is the weight of the electric field.
Its part of D would be below 1% of the beams' part for n = 6 and up to 6% for n = 15.

## Fixed beforehand

Beams, packet and M* are those of the first test, at three new angles. The packet has phase 0.

| a | b | u | r²/b² | κ | M* |
|---|---:|---:|---:|---:|---:|
| 0.26 | 0.06609 | 0.01469 | 0.124 | 0.01287 | 122 |
| 0.22 | 0.04762 | 0.00736 | 0.083 | 0.00647 | 243 |
| 0.19 | 0.03567 | 0.00414 | 0.061 | 0.00367 | 428 |

**The detector is retuned.** The beams' difference loads the detector and changes its rhythm. `tune` runs the beams
alone for M*/2 round trips, excites the detector weakly and measures its phase over 30 round trips. Its own frequency is
then changed until that phase is the one the waves need, in four rounds. The packet is not used. In practice the
frequency rises by 0.2 to 0.5% for n = 6 and by 2% for n = 15.

I found all of this in exploratory runs at a = 0.16 to 0.30, some of them at the angles of the first test. Not every case
worked there:

- For n = 5 (k = 1.18) and k = 2 the transfer failed. The beams' difference then swings in time with the detector. So
  k > 1 is needed, but is not enough.
- At a = 0.16 with n = 6 the beams fell apart after 700 of 813 round trips. With n = 15 they just lasted.

## Gate

**G4.** At a = 0.19 and n = 6, half the time step and twice the shells each change the packet's loss at M* by less than
0.02. Both use the frequency that was tuned with the usual step and shells. G1 and G2 of the first test cover the
static parts.

## Predictions

| | Prediction at all three angles | At a = 0.25 and 0.20 |
|---|---|---|
| S1 | n = 2: without charge, a difference of 10⁻¹⁰ grows at the rate of `runaway` within 25%, about 50 times per round trip. With charge and packet the beams differ by half their energy within 10 round trips | 13% and 10% too slow; 4 round trips |
| S2 | n = 6 and n = 15: after M* round trips the packet has lost at least 0.90 of its action | 0.972 and 0.949; 0.978 and 0.948 |
| S3 | In the runs of S2, after every round trip, mirrored shells differ by at most 0.15 of the mean energy and r²/b² is at most 0.15 | at most 0.05 and 0.12 |
| S4 | n = 15 with the detector not retuned: the packet has never lost more than 0.10, counted after every round trip | 0.014 and 0.002 |
| S5 | In the runs of S2 the total energy closes to 0.02 of the detector's energy quantum wJ | at most 0.002 |

S1 and S2 answer the question. If both pass, the neck's support has to resist sliding, and with a support that does so
the design still works in this model. The packet's loss is used because the detector shares its action with the beams'
difference. In practice the detector alone showed 0.6 to 0.7 of J for n = 6 and 0.9 to 1.1 for n = 15.

`runaway` treats the neck as a point. This should make the calculated rate too high by the order of the rate times b.

## What a success would not show

- That such a support exists, or that it moves through the neck as a whole. If it yields, k is another number.
- That k above 1 is always enough.
- Anything that the first protocol already excludes.

## Added after the first run crashed

24 December 2026, 00:23 UTC. The first run of the probe stopped with an overflow after four minutes and saved nothing. I
saw no result. A run can break up within one round trip, and the numbers then overflow. The code now ends such a run and
counts the beams as broken up, with the round trips completed until then. This applies to every run: S2 and S3 fail if a
run with n = 6 or n = 15 breaks up. No prediction, limit or setting has changed.

## Added after review

24 December 2026, 02:34 UTC. The [review](https://github.com/davidmdrpi/geometrodynamics/pull/426) found three gaps.

- **S1.** An overflow alone counted as a break-up. The code now looks at the beams after every time step and records when
  mirrored shells first differ by half their energy. An overflow without that crossing makes the verdict unresolved.
- **S4.** A run that stopped early could pass. It now needs all M* round trips.
- **The support.** Its extra pressure along s jumps at the mouth, so it includes a thin layer there.
  [light_beams.md](light_beams.md) has the details.

The probe was run again with these checks. No prediction, limit or setting has changed.
