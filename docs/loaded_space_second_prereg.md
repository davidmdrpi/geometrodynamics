# Second protocol: do the vibrations of a closed space decide whether it keeps its wave packet?

30 December 2026, after the [first registered test](loaded_space_prereg.md) failed, and before any packet was followed
on the spaces of the table below. [Space at rest with a packet, and its motion](../geometrodynamics/waves/loaded_space.py),
[probe](../experiments/closure_ledger/loaded_space_vibrations_probe.py), [tests](../tests/test_loaded_space.py).

## Why a second test

In the first test I set the two magnetic fluxes of seven closed spaces so that each space is at rest **with** a wave
packet inside. I predicted that all seven keep this packet for 100 exchange times T. Two of its six gates and four of
its five predictions failed, so it has no verdict. That stands, and the report will say so. The most important failure:

- Six of the seven spaces kept their packet for 100 T. **Space E lost it after 8.6 T.**
- On space F the packet stayed, but the detector only got 0.89 of the action and not 0.9.

Afterwards I found the cause. The pressure of the packet also oscillates, with the frequencies 2ω₁, ω₁ + ω₂ and 2ω₂. A
closed space has fast vibrations of its own, in which it stays round. On E one of them has the frequency 3.027, and
ω₁ + ω₂ is 3.046. So this vibration takes action from the packet, and the packet no longer fits. This explanation came
after the result. The present test asks if it predicts something.

## The rule

Two numbers follow from the calculation at rest, without any evolution.

- **What the vibrations can take, x.** I treat each vibration as a swing that is quiet at the start and is driven by
  the packet's pressure. The lowest order gives the most action that it reaches. For each unit of its own it takes two
  units from the packet. x is the sum over all vibrations with frequencies between 0.5 and 5, in units of the packet's
  action. Near a resonance x is larger than 1. Then it only says that there is a resonance.
- **What the space tolerates, t.** This is (J₁ − J₀)/J₀ from the first protocol. J₁ belongs to a second state at rest
  with the same two fluxes, and a packet with more action than that can push the space over it.

The rule compares them. Let S be x/t, or 1/t if x is larger than 1. **A small S means that the space keeps its packet,
and a large S means that it loses it.** So a resonance alone does not decide. If the space tolerates enough, it keeps
the packet in spite of it.

## What I have already seen

Here are all matched packets that I have followed in a space where they fit at the start. They belong to 30 cases, most
of them later than the first test. In seven of them I changed the mass of the wave. In each case I followed two packets
with different phases for up to 100 T, and in about half of the cases only on one grid.

| S | What happened |
|---|---|
| Up to 22 | 18 of 18 cases kept both packets. Six belong to the first test, four to its rehearsal, and eight came later. I followed one of them for only 60 T |
| 38 and 56 | Both cases kept them. The first one has an exact resonance (x = 36) and t = 2.6% |
| 85 | One packet was lost after 91 T, the other one stayed |
| 91 to 574 | 9 of 9 cases lost both, after 8.6 to 73 T. The two slowest have S = 91 and 93 |

So the limit lies somewhere between 56 and 91. I found the rule with these cases, so they do not test it.

I also saw that the detector misses about what the vibrations can take. In the 15 cases with x between 0.02 and 0.15 that
kept both packets, 1 − (its largest part of the action) was 0.5 to 0.9 x. With x = 0.005 it was 0.012, so something else
takes about 0.01.

**A rehearsal** of the whole probe on eight of these cases gave the known results. The two grids agreed within 0.0001
for the circle and 0.002 for the detector. After it I raised the allowance in P4 below from 0.01 to 0.02.

**On the spaces below I only calculated the table.** I chose them from about 60 for which I had such numbers. None of
them has an S between 37 and 150.

## Fixed beforehand

b is the radius of a neck, Q = q²/b⁴, M is the mass of the vortex field, and Φ² is the share of the second flux. J₀ is in
the middle of its range. Actions are in units of b³.

| | b | Q | M b | Φ² | Mass of the wave | J_min to J_max | J₀ | t | x | S | T |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| K1 | 0.05 | 0.75 | 3 | 0.44 | 1.5 | 0 to 0.4016 | 0.201 | 1.43% | 0.0049 | 0.3 | 39.21 |
| K2 | 0.06 | 0.75 | 3 | 0.44 | 1.5 | 0 to 0.3317 | 0.166 | 1.39% | 0.0153 | 1.1 | 32.71 |
| K3 | 0.085 | 0.74 | 3.5 | 0.44 | 1.5 | 0 to 0.2074 | 0.104 | 1.59% | 0.0609 | 3.8 | 23.22 |
| K4 | 0.09 | 0.86 | 3 | 0.27 | 1.5 | 0 to 0.1666 | 0.083 | 4.71% | 0.0182 | 0.4 | 21.47 |
| K5 | 0.11 | 0.80 | 3 | 0.38 | 1.5 | 0.0320 to 0.2736 | 0.153 | 0.45% | 0.0819 | 18 | 17.78 |
| R1 | 0.14 | 0.74 | 3 | 0.44 | 1.5 | 0 to 0.0465 | 0.023 | 6.38% | 6.17 | 16 | 14.20 |
| R2 | 0.075 | 0.75 | 3 | 0.43 | 1.5 | 0 to 0.1675 | 0.084 | 3.91% | 1.49 | 26 | 26.22 |
| R3 | 0.145 | 0.75 | 3 | 0.43 | 1.5 | 0 to 0.0809 | 0.040 | 2.77% | 3.73 | 36 | 13.70 |
| L1 | 0.13 | 0.77 | 3 | 0.42 | 1.5 | 0 to 0.2088 | 0.104 | 0.36% | 0.573 | 161 | 15.18 |
| L2 | 0.14 | 0.80 | 3 | 0.38 | 1.5 | 0.0308 to 0.2125 | 0.122 | 0.38% | 165 | 265 | 14.11 |
| L3 | 0.135 | 0.76 | 4 | 0.41 | 1.5 | 0 to 0.1813 | 0.091 | 0.65% | 1.80 | 153 | 14.66 |
| K5, heavier wave | 0.11 | 0.80 | 3 | 0.38 | 1.53 | 0.0314 to 0.2683 | 0.150 | 0.45% | 33 | 221 | 17.81 |
| L2, lighter wave | 0.14 | 0.80 | 3 | 0.38 | 1.3 | 0.0353 to 0.2440 | 0.140 | 0.38% | 0.0128 | 3.4 | 13.82 |

- **K1 to K5** have no strong resonance.
- **R1 to R3** have one, but they tolerate 2.8 to 6.4%.
- **L1 to L3** have one and tolerate less than 0.7%.
- **Two controls** have the space of K5 or L2, but another mass of the wave. K5 gets a resonance by this, and L2 loses
  its own. In BAM the mass is 1.5, because the wave couples conformally. So these two are no models of BAM. They show
  whether the space decides alone or together with the frequencies of the wave.

**The runs** are those of the matched packets of the first test: the full round equations, all of the action in the wave
at the start, the phases 0 and π/2, and up to 100 T. A packet is *lost* if the circle at the equator changes by 20%, or
if the equations can no longer be solved. Each packet is followed on two grids. For b < 0.07 they have 56 and 64 points
and time steps up to 0.20, because fewer points do not resolve such a small neck. The others have 40 points with 0.20
and 48 points with 0.15, as before.

## Gates

- **G1.** The equation that is not used holds within 10⁻⁷, for the empty space and for the space with its packet.
- **G2.** The probe finds the range within 0.002 b³, t within 1% and x within 5% of the table.
- **G3.** Both grids tell the same story. If a packet stays, it stays on both, and at all times the circle agrees within
  0.002 and the detector's part of the action within 0.01. If it is lost, the two times agree within 10%.
- **G4.** The energy constraint holds within 10⁻⁵/b² in all runs, as the median over the grid points.

## Predictions

| | Spaces | Prediction |
|---|---|---|
| **P1** | K1 to K5, and L2 with the lighter wave | Both packets stay for 100 T. The circle changes by less than 5%. In every stretch of 2.2 T the detector has at least 0.9 of the action at some time, and at most 0.1 at another |
| **P2** | L1 to L3, and K5 with the heavier wave | Both packets are lost before 100 T |
| **P3** | R1 to R3 | Both packets stay for 100 T, but the detector does not always get 0.9 of the action |
| **P4** | As in P1 | The part of the action that the detector misses is between 0.4 x and x + 0.02 |

P1 and P2 test the rule. P3 decides between this rule and a simpler one, in which every resonance loses the packet.

If a gate fails, there is no verdict. If the gates hold and a prediction fails, the verdict is that the prediction
failed.

## What a success would not show

- **What happens for S between 37 and 150,** or if the packet does not fit at the start.
- **That a packet stays for ever.** 100 T are 7 to 12 periods of the slower swing.
- **That a space with a packet keeps its shape.** I only follow round motion. Bumps and waves have vibrations of their
  own, and the packet could drive these as well.
- **Why the fluxes fit.** I set them by hand for each packet.
- **Anything about** catching a wave from outside, records, discrete events, probabilities or ħ.
