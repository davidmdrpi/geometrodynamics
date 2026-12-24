# Protocol: a neck whose support follows from an action

24 December 2026, before any transfer was run on the three necks below. Modules:
[neck_support.py](../geometrodynamics/bulk/neck_support.py), [mirror_neck.py](../geometrodynamics/waves/mirror_neck.py).
[Probe](../experiments/closure_ledger/neck_support_probe.py), tests [1](../tests/test_neck_support.py) and
[2](../tests/test_mirror_neck.py).

## Question

In [light_beams.md](light_beams.md) the exchange works if the neck's support resists sliding, that is for k > 1. That
support was assumed. Does the exchange also work with a support that follows from an action?

## Why this neck

I first calculated k for supports with an action, on a neck that energy can pass.

| Support | k | |
|---|---:|---|
| Ghost scalar | 1/2 | exact, for every static massless scalar. Its radius is unstable too |
| Fluid of negative density with a radial flux | 0.81 to 0.92 | for every speed of sound I tried |
| Brane of negative tension with a radial flux | below 1 | the clock lag is 1/f at the brane, always positive |

With each of them the beams run apart. So this test uses a neck that cannot slide, because no net energy can pass it.

**The neck is a mirror.** The points s and −s are the same place. Light that comes in turns round and goes out again.
The neck is therefore an end of space and not a passage. On the loop everything looks as before, with two equal halves.

BAM's own map identifies (s, Ω) with (−s, −Ω). As long as everything is the same all over the S³ this makes no
difference. It does for the neck's shape, and P7 compares the two.

## The model

- **Support.** A brane of negative tension sits on the mirror, and a three-form has the flux q through every sphere.
  Around an empty neck f = 1 − m/R² + q²/R⁴ − R²/2.
- **Gravity.** Between the neck and the mouth Einstein's equations are solved exactly for everything that is the same all
  over the S³. The radius of the neck, the light, and the weight of the electric fields all take part.
- **Beams.** Charged light goes in and out at a constant rate, as in light_beams.md. Resting charge in the volume cancels
  its charge.
- **Fields.** There are two Maxwell fields. One changes its sign at the mirror and is the detector. The other carries the
  field of the beams. An odd scalar φ couples them.
- **Held fixed.** The volume outside the mouth, with its dust, does not move. The packet's own weight is left out.

## Fixed beforehand

q²/b⁴ and u/b² are chosen. u is the energy of each beam per optical length, that is per light travel time. The radius b
follows: light and the two lowest waves have to come back together. The crest of a beam has six units of energy per
charge.

| | q²/b⁴ | u/b² | b | mouth | detector frequency | M* |
|---|---:|---:|---:|---:|---:|---:|
| A | 0.42 | 1.0 | 0.11717 | 0.4258 | 2.51294 | 176 |
| B | 0.44 | 0.8 | 0.12348 | 0.4370 | 2.51350 | 198 |
| C | 0.47 | 1.2 | 0.13522 | 0.4665 | 2.51359 | 108 |

M* is the calculated number of round trips for a full transfer, rounded. The packet consists of the odd waves that the
beams read, in the proportions in which they read them. Its action is J = 0.01 b³ on the whole loop if not said
otherwise. The detector's frequency is the one that is calculated to be best if beams and neck never change.

**What I have already seen.** I ran transfers on other necks, with q²/b⁴ = 0.36, 0.38, 0.40, 0.45 and 0.48. The whole
probe also ran on two of them, and the last column below shows the result. At 0.36 the neck opened after two round trips.
On A, B and C I calculated what the table shows and pushed the radius by 1% without charges. In eight round trips it
never went beyond the push. Some of P7's counts for A are already in the tests. I ran no packet on these necks.

## Gates

- **G1.** The static neck and the energy function of the moving one are calculated in different ways. At rest, light must
  have speed 1 within 10⁻⁹, and the force on the brane must be below 10⁻⁵.
- **G2.** On neck A each of these changes the detector's share at M* by less than 0.005: half the time step; twice the
  shells with half the width; a finer mesh; a thinner layer of coordinates that moves with the brane.

## Predictions

| | Prediction for A, B and C | On 0.45 and 0.40, u/b² = 1 |
|---|---|---|
| P1 | After M* round trips the detector holds at least 0.95 of J, for the phases 0 and π/2 | 0.993, 0.992; 0.961, 0.959 |
| P2 | In these runs the radius never moves by more than 0.5% of b, and after every round trip each shell has its first energy within 25% | 0.2%; 13% |
| P3 | At the end of these runs detector and waves hold J within 0.01, and the total energy has changed by at most 0.01 of wJ, with w the detector's frequency | 0.0012; 0.0002 |
| P4 | A packet that comes half a round trip late: the detector ends with at most 0.25 | 0.16; 0.13 |
| P5 | A packet with J = 0.3 b³: the detector ends with at most 0.9. Without the weight of the two electric fields it ends with at least 0.98. If a neck leaves its radius before M*, the last full round trip counts for the 0.9 | 0.63 and 0.996; 0.05 and 0.996 |
| P6 | With q²/b⁴ = 0.28 but the same b and u, a push of 10⁻⁴ b grows at the calculated rate within 10%, fitted between 5·10⁻⁴ b and 0.02 b. There are no charges in this run | 4% and 3% faster |
| P7 | The empty antipodal neck has one growing shape each for k = 3, 5 and 7. The empty mirror neck has none for k = 2 to 9, and none for the vector harmonics l = 2 to 6 | the same |

P1, P2 and P7 answer the question. If P1 or P2 fails, this support does not carry the exchange. P4 and P5 test two
explanations: that the return of the waves matters, and that only the weight of the electric field limits the packet.
P6 and P7 are about the support itself.

For P4 the calculation gives 0.146, 0.154 and 0.170. For P6 the calculated rates are 3.45, 3.25 and 3.09. In both, the
beams never change.

P7 counts the modes that go as e^(σt/b) with σ between 0.005 and k + 2 and an oscillation up to 1.2 (k + 2). A mode that
oscillates counts as 2. For this the neck stands alone in flat space, without beams. k = 1 is left out, because there the
neck can also drift as a whole.

## What a success would not show

- **That the brane exists.** Negative tension is supplied, and so are the two Maxwell fields and the massless charges.
- **That the volume holds.** By itself its dust would not stay at rest.
- **A passage.** Nothing gets through a mirror neck.
- **That the neck keeps its shape under the beams.** P7 is for the empty neck. The transfers keep everything the same all
  over the S³.
- **A lasting record.** After M* the exchange runs backwards, as before.
- **Freedom of size.** The radius has to be right. For a neck 10% too wide or too narrow the calculated share is 0.45 to
  0.69.
