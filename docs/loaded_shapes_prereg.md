# Protocol: do bumps or gravitational waves grow in a closed space with a wave packet inside?

2 January 2027, before any bump or wave was followed with a packet inside on nine of the 15 spaces: A, B, D, K2 to K5, R2
and "L2 lighter".
[Equations and time steps](../geometrodynamics/bulk/loaded_shapes.py),
[probe](../experiments/closure_ledger/loaded_shapes_probe.py), [tests](../tests/test_loaded_shapes.py).

## Question

A closed space can hold a large wave packet for at least 100 exchange times T, if its two magnetic fluxes are set for
it ([loaded_space.md](loaded_space.md)). In 15 cases it did. But in all of these runs the sphere S³ and the circle stayed
round, because nothing else was allowed. A round packet can't push a single bump. Its pressure oscillates, though. Two
bumps or two gravitational waves together could take energy from it, even where none of them grows in the empty space.
Then the result would only hold for a perfectly round space.

- Does a small bump or wave grow, if BAM's antipodal rule allows it?
- What protects the space, if none does?

I expect that nothing grows, and that a gap between two frequencies is the reason.

## The model

It is that of the earlier tests, with all couplings unchanged: two magnetic fluxes H and F, the wound field n in the
volume, a vortex φ on each neck, the wave χ and the two-form C, whose slowest oscillation is the detector. The round space
with its packet moves by the full equations. All of the action is in the wave at the start, with the phase 0.

**Small changes.** All fields may change, and all changes are coupled. That makes 64 components at every point, and six
more for a helper field that changes nothing. A change has the degree k on the sphere, m waves around the circle, and a
spin J. J = k/2, k/2 − 1 and k/2 − 2 are bumps, currents and gravitational waves on the sphere, and mixtures of them with
all other fields. The equations are linear in the changes. So this is a test for the first instants of a growth, and not
for large bumps.

**BAM's rule.** The antipodal map allows the sign (−1)^k, as in [vortex_shapes.md](vortex_shapes.md). For m = 1 I look at
both signs, because a second version of the map allows the other one.

**What counts as growth.** The vibrations of the space at rest with the packet's mean pressure serve as units, those
below the frequency 5.2. After each exchange time I calculate two numbers.

- **The factor** is the largest one by which any sum of these vibrations has grown. It is 1 if nothing happens.
- **The partner part** is the largest part with the opposite sign of the frequency. The equations conserve the product
  of two changes, so no change can grow for long without this part. If there is only one pair, a partner part p belongs
  to the factor p + √(1 + p²).

Changes of coordinates and potentials, and violated conditions, are no motions of the space. A damping makes them die
out, and it leaves the true changes alone.

**Left out.** For k = 1 there is a uniform turn of the field n, and for k = 2, J = 0 one of n and the space together. Both
are symmetries and cost nothing.

## Simple theory beforehand

The pressure of the packet oscillates with 2ω₁, ω₁ + ω₂ and 2ω₂, where ω₁ and ω₂ are the two frequencies of the packet.
A pair of changes can take energy from it if the sum of their frequencies is one of these. The slowest bump that the rule
allows has k = 1, and its frequency is close to 2. So every pair needs about 4 or more, and the packet offers 3.3 at most.

At second order in the packet the frequencies 4ω₁ to 4ω₂ come in, about 5.6 to 6.6, and there are pairs that fit. But
this effect is weaker by another factor of the packet's pressure.

**A control.** The gap can only protect the space if this kind of growth is real and if the calculation can find it. So I
also shake a space by hand, close to twice the frequency of a bump. For a shaking of a given size the first order gives
the rate q of the growth. At a distance d from the exact frequency the rate is √(q² − d²/4), and there is none for d > 2q.

## Fixed beforehand

These are the 15 cases in which the space survived both packets in the earlier tests. b is the radius of a neck and J₀
the action of the packet.

| | b | J₀/b³ | T | ω₁, ω₂ | The packet offers up to (2ω₂) | Missing to 4 |
|---|---:|---:|---:|---:|---:|---:|
| old | 0.1 | 0.057 | 19.99 | 1.432, 1.589 | 3.18 | 0.82 |
| A | 0.1 | 0.080 | 19.87 | 1.432, 1.590 | 3.18 | 0.82 |
| B | 0.1 | 0.199 | 19.57 | 1.431, 1.592 | 3.18 | 0.82 |
| C | 0.1 | 0.144 | 19.43 | 1.430, 1.592 | 3.18 | 0.82 |
| D | 0.1 | 0.106 | 19.67 | 1.431, 1.591 | 3.18 | 0.82 |
| F | 0.07 | 0.127 | 27.91 | 1.449, 1.562 | 3.12 | 0.88 |
| K1 | 0.05 | 0.201 | 39.21 | 1.463, 1.543 | 3.09 | 0.91 |
| K2 | 0.06 | 0.166 | 32.71 | 1.456, 1.552 | 3.10 | 0.90 |
| K3 | 0.085 | 0.104 | 23.22 | 1.440, 1.576 | 3.15 | 0.85 |
| K4 | 0.09 | 0.083 | 21.47 | 1.436, 1.582 | 3.16 | 0.84 |
| K5 | 0.11 | 0.153 | 17.78 | 1.425, 1.602 | 3.20 | 0.80 |
| R1 | 0.14 | 0.023 | 14.20 | 1.410, 1.631 | 3.26 | 0.74 |
| R2 | 0.075 | 0.084 | 26.22 | 1.446, 1.566 | 3.13 | 0.87 |
| R3 | 0.145 | 0.040 | 13.70 | 1.407, 1.636 | 3.27 | 0.73 |
| L2 lighter | 0.14 | 0.140 | 13.82 | 1.213, 1.440 | 2.88 | 1.12 |

"L2 lighter" has another mass of the wave, so it is no model of BAM but a control.

- **Followed for 100 T:** (k, 2J) = (1, 1), (2, 0), (2, 2), (3, 1), (3, 3) and (4, 0), all with m = 0. Apart from the
  uniform turns these are all kinds with m = 0 that have a vibration below 4.2 on the two spaces that I know best.
- **Followed for 25 T:** m = 1 with (k, 2J) = (0, 0) and (1, 1), each even and odd. Their slowest vibrations lie above
  3.8, so that two of them need more than 7.
- **Only at rest:** the next nine kinds, among them m = 2.
- **Two ways.** 52 points, 24 functions for each component and steps of 0.4 are the first way. The second has 60 points, 28
  functions, steps of 0.3, another gauge and another damping. I use it on A, K1, K5 and R2 for 25 T. Spaces with
  b < 0.075 get 8 more points in both.
- **The control** shakes the circle of A at the distances 0, q and 3q, and K5 in another way and for k = 2.

## What I have already seen

- **The same spaces without bumps.** That is how the 15 cases were chosen.
- **On C, R3 and K1** I developed the calculation, and I followed bumps on them with the packet inside. On C and R3 I
  saw k = 1 for 100 T and several other kinds for 10 to 100 T. On K1 I saw k = 1 for up to 60 T with an older time step.
  Nothing grew. With the final code the largest factor was 1.05 and the largest partner part 0.07.
- **On old, F and R1** I followed k = 1 with early versions that still had mistakes. Nothing physical seemed to grow
  there. On E, which loses its packet and is not in this test, such a version blew up, and I did not look into it again.
  So the six spaces old, C, F, K1, R1 and R3 are not new. **The nine others are.**
- **At rest** I saw slow vibrations on old, C, D, E, F, K1, K2, K4, R1, R3 and "L2 lighter". The slowest bump was between
  1.994 and 2.000 each time. I also saw the rate of P4 on old, C, K1, R1 and R3, where it was 1.11 to 1.17 times b.
- **The shaking** on A, K5 and C. The rates agreed with the simple theory within 1%, and the distance 3q gave
  3% of q instead of nothing.
- **Three mistakes on the way**, all found by comparing ways of calculating and by exact solutions. First, the
  conditions of the massive field C were wrong. This needed the helper field. Second, a version with only the slow
  vibrations drifted and showed a false growth by a factor of 6 on K1. The present one keeps all functions. Third, the
  errors of the time step fed a false change of coordinates on C. It looked like a growth by a factor of 2.6 after 100 T.
  A uniform turn of n is an exact solution, and it showed the error. With a time step of sixth order the error is about
  100 times smaller, and this growth is gone.

On the other spaces I calculated only the table above and what is listed here.

## Gates

- **G1.** The 15 spaces are at rest with their packets. What is left over is below 10⁻⁷.
- **G2.** In the control the changes grow with the rate of the simple theory, within 0.1 q.
- **G3.** The product that the equations conserve changes by 0.05 at most. A wave of unit action has the product 1.
- **G4.** The two ways agree within 0.03 for the factor and 0.02 for the partner part.

The tests of the equations come before the gates: any change of coordinates solves them, the difference of two runs of
the full round equations does too, and an older independent code gives the same vibrations of the empty spaces.

## Predictions

| | Prediction |
|---|---|
| P1 | At rest with the packet's mean pressure no change grows that the rule allows, and all vibrations have positive energy |
| P2 | The slowest of them has a frequency between 1.99 and 2.00 on all 15 spaces. Twice this value is more than 0.5 above everything that the packet offers |
| **P3** | **With the moving packet inside, no kind grows. The factor stays below 1.2, and the partner part below 0.2** |
| P4 | Without the rule the two necks fall towards each other (k = 1, even). On the 15 spaces without their packets the rate is 1.0 to 1.3 times b |

P3 answers the first question, and P2 with the control the second. P4 shows that the calculation finds a growth that is
known. If a gate fails, there is no verdict. If the gates hold and a prediction fails, the verdict is that the prediction
failed.

## What a success would not show

- **That the space is stable.** This is about small changes, 100 exchange times, one phase of the packet, and k ≤ 4 and
  m ≤ 1. Large bumps are not covered, and faster vibrations only as far as the slow ones excite them.
- **Slow growth.** A factor of 1.2 in 100 T could hide a growth that matters after 1000 T.
- **That the packet keeps its action.** On R1 to R3 a round vibration takes much of it for some time.
- **That the fluxes fit by themselves.** I still set them by hand for each packet.
- **Anything about** catching a packet, records, discrete events, probabilities or ħ.
