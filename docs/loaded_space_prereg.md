# Protocol: does a closed space hold a wave packet, if its two fluxes are set for this packet?

30 December 2026, before any packet was followed in the spaces A to F below, and before one was followed in the space
of the earlier tests with changed fluxes.
[Space at rest with a packet, and its motion](../geometrodynamics/waves/loaded_space.py),
[probe](../experiments/closure_ledger/loaded_space_probe.py), [tests](../tests/test_loaded_space.py).

## Question

A wave packet in the closed space goes back and forth between a wave that fills the space and a detector on the two
necks. But the space only holds tiny packets ([vortex_packet.md](vortex_packet.md#after-the-first-exchange)). Let b be
the radius of a neck. With the action 0.01 b³ the neck opens or the circle runs away within a few exchanges, and with
0.001 b³ the circle runs away after about 8. With 0.0001 b³ all looked well for 14, and later runs ended after 27 to 34.

These tests start from a space that is at rest when it is empty. The total energy of a closed space is zero. So the
space itself has to swing from the start, to balance the energy of the packet. Here I turn this around. I set the two
magnetic fluxes so that the space is at rest **with** the packet inside. All couplings stay the same, and the fluxes
change by 2% at most.

- Does such a space hold the packet for 100 exchange times?
- How large can the packet be, and how well does it have to fit?
- Does anything else grow there that BAM's antipodal rule allows?
- Does the sign of a small packet show at the neck in these spaces too?

I expect that the space holds packets about 1000 times larger than before, but only if they fit to about 1%.

## The model

It is that of the [earlier tests](vortex_packet.md) without any new term: gravity in six dimensions, a three-form flux
q, a Maxwell flux Φ, the field n that follows the position on the sphere, the vortex field, a scalar wave, and the
detector's electric flux. κ = 3/16. Lengths are in units of the sphere's radius at the equator. Sphere and circle stay
round while a packet is followed.

**The packet** consists of the two lowest common swings of wave and detector, with the frequencies ω₁ < ω₂. If each of
them has half of the action, the action goes from the wave to the detector and back. One way takes the exchange time
T = π/(ω₂ − ω₁).

**At rest with the packet.** I average the packet's stress over its fast oscillation. For each action J₀ Einstein's
equations for a space at rest then give the two fluxes. The circle at the equator keeps its size. One of the equations
is not needed for this, so it checks the result.

## What the calculation at rest tells beforehand

1. **The size of the packet.** At fixed fluxes and fixed action the space has two slow swings. The slower one has
   negative energy and the faster one positive energy. Both only swing if J₀ lies between J_min and J_max. Below J_min
   one of them grows without swinging. At J_max their frequencies meet, and above it both grow together. If J_min is
   not zero, the *empty* space falls apart, and the packet holds it together.
2. **How well it has to fit.** With the same two fluxes there is a second state at rest. Its circle is larger, and its
   action J₁ is a little larger. A packet with more than J₁ can push the space over this state. So J₁ − J₀ is the
   tolerance. It is only 0.2 to 2.6% of J₀.
3. **A start without a push.** Put all of the action into the wave and leave the detector empty, up to 0.2%. For one
   action J_m close to J₀ this start needs no slow velocity. I call this packet *matched*. It would be lost if J_m
   differed from J₀ by more than the tolerance.

## Fixed beforehand

I chose b, Q = q²/b⁴, the mass M of the vortex field, and the share of the second flux. The share lies inside the
window of the [last protocol](vortex_shapes_prereg.md) on A, D and F, and above it on B, C and E. J₀ is in the middle of
its range. "Old" is the space of the earlier tests. All other numbers come from the calculation at rest. Actions are in
units of b³.

| | b | Q | M b | Share | J_min to J_max | J₀ | J₁ − J₀ | Change of q and Φ | (J_m − J₀)/(J₁ − J₀) | T | Slow swings |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Old | 0.10 | 0.70 | 3 | 0.5200 | 0 to 0.1133 | 0.057 | 0.000546 | −0.06%, −0.31% | −0.01, +0.01 | 19.99 | 9.3 and 5.6 T |
| A | 0.10 | 0.72 | 3 | 0.4881 | 0 to 0.1594 | 0.080 | 0.000700 | −0.08%, −0.49% | −0.01, +0.02 | 19.87 | 10.1 and 5.5 T |
| B | 0.10 | 0.78 | 3 | 0.4144 | 0.0598 to 0.3376 | 0.199 | 0.000571 | −0.19%, −1.78% | −0.12, +0.00 | 19.57 | 13.8 and 5.5 T |
| C | 0.10 | 0.83 | 3 | 0.3328 | 0.0239 to 0.2642 | 0.144 | 0.001141 | −0.13%, −2.00% | −0.02, +0.01 | 19.43 | 14.6 and 5.8 T |
| D | 0.10 | 0.76 | 4 | 0.4038 | 0 to 0.2114 | 0.106 | 0.001552 | −0.10%, −0.90% | −0.00, +0.02 | 19.67 | 10.7 and 5.4 T |
| E | 0.15 | 0.77 | 3 | 0.4298 | 0.0474 to 0.2222 | 0.135 | 0.000235 | −0.19%, −1.71% | +0.04, +0.28 | 13.22 | 13.7 and 5.5 T |
| F | 0.07 | 0.77 | 3 | 0.4046 | 0 to 0.2542 | 0.127 | 0.003335 | −0.09%, −0.77% | −0.01, +0.00 | 27.91 | 10.4 and 5.6 T |

J_m belongs to the phases 0 and π/2 of the wave at the start.

**The runs** follow the full round equations. A packet is *lost* if the circle at the equator changes by 20%
(|Δ ln W| ≥ 0.2), or if the equations can no longer be solved. The run ends there. Each packet is followed on two grids,
40 points with time steps up to 0.20 and 48 points with time steps up to 0.15.

| Run | Start | Longest time |
|---|---|---|
| Matched | J = J_m, phases 0 and π/2 | 100 T |
| Another size | J₀ plus 1.5, plus 0.25 or minus 0.25 times J₁ − J₀, phase 0. A slow swing pays for the difference, the slower one for a surplus and the faster one for a deficit, in both directions | 1.5 periods of the slower swing, 14 to 22 T |
| Outside the range | Fluxes set for 1.1 J_max, and on B, C and E also for J_min/2. Matched, phase 0 | 100 T |
| Control | The same action J₀ on Old, A, D and F, but with **unchanged fluxes**. So the space is at rest when it is empty. Phase 0, the slower swing pays for the packet, in both directions | 100 T |

**The scan of shapes** is that of the [last protocol](vortex_shapes_prereg.md) on A to F without a packet: degrees k = 0
to 8 on the sphere and m = 0 to 4 waves around the circle, even and odd. A change counts as allowed if BAM's rule
allows it without or with half a turn of the circle. I use only the first of the two ways, because they agreed in all
cases. "Growing" means a rate above 0.001. For k ≤ 5 and m ≤ 2 I also look for changes that the rule
allows and that swing slower than the frequency 1.5. A packet shifts the space a little, and only a slow change could
start to grow by this.

**The sign test** is that of [incoming_neck.md](incoming_neck.md) with the same launch and the same window in time, now
on A to E without the packet of above. A small packet runs from the equator's side to the neck. Two such packets differ
only in the sign of the electric velocity. Either the magnetic field pays for their energy, or the radial metric factor
does. The test asks if the radius of the neck changes in opposite directions for 5 time samples in a row, each clearly
above the difference between two grids. On F the second launch would take half of the magnetic energy from a part of its
shell, so I leave F out.

**What I have already seen.**

- **Five other spaces** with b = 0.1 and M b = 3. I found the rules above with their help. They are (Q, share) =
  (0.80, 0.3862), (0.70, 0.5308), (0.85, 0.2895), (0.80, 0.3668) and (0.70, 0.5448).
- **One matched packet was lost**, on the last one with J₀ = 0.15 b³, after 22 and 23 T. There J_m − J₀ is −0.7 and
  +1.2 times J₁ − J₀. The third rule comes from this.
- **Near the ratio 2:1 of the two slow swings the tolerance is smaller.** On (0.85, 0.2895) with J₀ = 0.1 b³ a packet
  with a surplus of 0.25 (J₁ − J₀) was lost after 27 to 31 T. This is later than the end of these runs here. D is close
  to 2:1.
- **A rehearsal** of the whole probe on the first four of them. The last column below shows the results. A first
  rehearsal had two runs that ended at different times on the two grids, after the circle had changed by 18%. The cause
  was a numerical damping that was too strong there. I changed it, and five grids then agreed. After this I tightened
  the limits of G3 and G4.
- **The sign test** on the old space, on (0.80, 0.3668), (0.85, 0.2895) and (0.70, 0.5308), and on one with b = 0.15,
  Q = 0.77 and the share 0.4046.
- **On A to F, and on the old space with changed fluxes,** I only calculated the table above and the starting data. No
  packet was followed there, and I did not scan the shapes of A to F.

## Gates

- **G1.** The equation that is not used holds within 10⁻⁷, for the empty space and for the space with its packet. In the
  second case the unit is the energy of the packet.
- **G2.** The probe finds the range within 0.002 b³ and J₁ − J₀ within 1% of the table.
- **G3.** Both grids tell the same story. If a packet stays, it stays on both, and at all times the circle agrees within
  0.002 and the detector's part of the action within 0.01. If it is lost, the two times agree within 5%.
- **G4.** The energy constraint holds within 10⁻⁵/b² in all runs, as the median over the grid points.
- **G5.** In the scan all false changes that grow are found among the solutions. None is missing.
- **G6.** In the sign test the neck is quiet before the packet arrives, and the errors stay small, with the limits of
  [that test](incoming_neck_protocol.md).

## Predictions

| | Prediction | In the rehearsal |
|---|---|---|
| **P1** | **On all seven spaces both matched packets stay for 100 T. The circle changes by less than 5%. In every stretch of 2.2 T the detector has at least 0.9 of the action at some time, and at most 0.1 at another** | All eight stayed. The circle changed by 1.7% at most, and the detector had at least 0.954 and at most 0.004 |
| P2 | Every packet outside the range is lost before 100 T. With unchanged fluxes the packet is lost within 1 T | Lost after 19 to 39 T, and with unchanged fluxes after 0.5 to 0.7 T |
| P3 | With a surplus of 1.5 (J₁ − J₀) the packet is lost within 1.5 slow periods. With plus or minus 0.25 (J₁ − J₀) it is still there | Lost after 3 to 9 T. The others were still there, and the circle had changed by up to 10% |
| P4 | Without a packet one round change grows on B, C and E, and nothing else that BAM's rule allows. On A, D and F nothing grows that it allows. No other change that it allows swings slower than 1.5 | The same |
| P5 | If the metric pays, the two signs move the neck in opposite directions for at least 5 samples in a row, on all five spaces. If the magnetic field pays, they never do so for 5 | 16 or 17 samples, and 0 to 2 |

P1 answers the first question, P2 and P3 the second, P4 the third and P5 the fourth.

If a gate fails, there is no verdict. If the gates hold and a prediction fails, the verdict is that the prediction
failed.

## What a success would not show

- **That the packet stays for ever.** 100 T are 7 to 11 periods of the slower swing. The two slow swings have energies
  of opposite sign, so together they could still grow later.
- **That a space with a packet keeps its shape.** With a packet I only follow round motion. The scan of shapes is about
  the empty spaces.
- **Why the fluxes fit.** I set them by hand for each packet. Nothing here chooses them.
- **That a wave from outside is caught.** The packet is there from the start. The small packets of the sign test are
  not kept.
- **Anything about** larger packets than J_max, records, discrete events, probabilities or ħ. Everything here is
  classical.
