# Protocol: does the closed space keep its shape, if each neck carries a vortex?

28 December 2026, before the spaces A, B, C and E to H below were looked at.
[Space at rest and simple theory](../geometrodynamics/bulk/two_flux_space.py),
[its changes](../geometrodynamics/bulk/closed_shapes.py),
[probe](../experiments/closure_ledger/vortex_shapes_probe.py), tests of the [space](../tests/test_two_flux_space.py)
and of [its changes](../tests/test_closed_shapes.py).

## Question

Two magnetic fluxes hold a closed space with two necks at rest ([second_flux.md](second_flux.md)). But one small
change grows there that BAM's antipodal rule allows. It is mostly the size of the extra circle. A field whose phase
runs once around the circle can hold it. Many later tests use this field, from [vortex_push.md](vortex_push.md) on, and
nearly all of them the same space. The sphere and the circle always stay round in them. Nobody has looked at bumps on
the sphere, or at waves around the circle.

- Does one of them grow? If BAM's rule allows it, the later results hold only for a perfectly round space.
- Which changes does the rule exclude, and why do they grow?
- Does the new field have to be heavy?

I expect that nothing grows that the rule allows, if the field is heavy enough. Without the rule the two necks should
fall towards each other.

## The model

It is that of the [last protocol](second_flux_prereg.md) with one more field, the complex scalar φ:

```text
∫ √−g [ R/(2κ) − Λ/κ − H²/12 − F²/4 − (f²/2) (∂n)² − (|∂φ|²/2 + U)/κ ],      U = M² (|φ|² − v²)² / (8v²),

ds² = −N² dt² + dℓ² + W² dθ² + R² dΩ₃²,      φ = g(ℓ) e^(iθ)
```

- **A vortex on each neck.** The phase has no value where the circle closes. So φ vanishes there.
- **At rest.** I choose the neck's radius b, the first flux q²/b⁴, the mass M, and the second flux P²/b⁴. For the
  second flux I give its share, which is P²/b⁴ over the value that one neck in flat space needs without the new field.
  The new field supplies the rest, so its strength v follows, and so do Λ and the strength κf² of the field n.
- **Units.** At the equator R = 1 and N = 1.

**Small changes** go as e^(qt + imθ) and as functions of degree k on the sphere. There are 48 unknowns at each point,
two of them for φ. One is its strength and one its phase. All fields change at once. A change grows if the real part of
q is positive. False changes are known beforehand and are taken out, as in the last protocol.

**BAM's rule.** The antipodal map takes each point of the closed space to the opposite one, and it changes the sign of n
and of the second flux. φ stays as it is. In a second version the map also contains half a turn of the circle. Then φ
changes its sign as well. "Even" and "odd" say what happens if only the two halves are exchanged. The rule allows the
sign (−1)^k, and with half a turn (−1)^(k+m).

## What one neck in flat space tells beforehand

Far from one neck in flat space the clocks run at the rate 1 − A/R², and the circle has the radius L (1 − C/R²). These
numbers and their slopes give four predictions. Nothing is fitted. Lengths are in units of b. From here on the first
flux only appears as Q = q²/b⁴, and q is a rate.

1. **The two slow changes.** The new field gets stronger in a longer circle. With x = 1/(M L)² its energy in the volume
   goes as a⁴ (1/L − x/L³), where a is the radius of the volume. Without the field m is the firmness of the last
   protocol. With e = 6 (C − A), s = e/(2 − 4x) and the field's energy E = s (1 − x):

   ```text
   64 λ² + (24 m' + 64 e) λ + 16 e² − m' (16 Λ + 8E) = 0,      λ = q²/b²,      m' = m + s (2 − 12x),
   Λ/b² = 3 (A + C) + e/4 + s (3x − 1)/2 − E,      (3 − κf²)/b² = Λ/b² + E/2
   ```

   If the share of the second flux lies in a window, both only swing. Above the window one of them grows. Below it the
   two grow together, as a pair that also oscillates.

2. **The necks fall towards each other** (k = 1, even, four directions). Two bodies at opposite places of a round S⁴
   feel no force, but each of them is pulled on if it leaves its place. For this change

   ```text
   λ = 3A/4 + (3C/4) (3A + 9C)/(9A + 3C) + 3Q/(6A + 2C) − (3P²/4)/(6A + 2C)
   ```

   The four terms come from the clocks, the circle, the first flux and the second flux. P is measured with clocks far
   from the neck. Only the last term pushes the necks apart.

3. **The second flux moves from one neck to the other** (k = 0, odd). Here Φ is the flux through the surface that is
   formed by circle and distance. At fixed L and q

   ```text
   λ = −(3/2) L dP/dΦ
   ```

   This has either sign. If one neck needs less field for more flux, the change grows.

4. **A wave around the circle** (m = 1). The phase runs faster on one side and slower on the other. On a long tube of
   the radius W

   ```text
   λ W² = √(4m² + y²) − m² − y,      y = M²W²/2 − 1,      here with λ = q²
   ```

   For m = 1 it grows if M W < √5 = 2.236, and for higher m only at smaller M W. This is a known instability of
   patterns with a phase (Eckhaus), here in its form for a ring of finite length.

BAM's rule excludes the second and the third change in both versions. It does not exclude the fourth, because such
waves exist with both signs.

## Fixed beforehand

I chose b, Q and M b. The share is in the middle of the window for A, B, C and F, and a little below the middle for E. G
lies above the window, and H below it. All other numbers come from one neck in flat space. D is the space of the later
tests.

| | b | Q | M b | Share | Window | Λ/b² | (3 − κf²)/b² | Slow changes, λ/b² | Falling, λ/b² | Shift, λ/b² | M W | λW² for m = 1 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| A | 0.07 | 0.68 | 3.5 | 0.5436 | 0.527 to 0.560 | 2.217 | 2.332 | −0.067, −0.387 | 1.219 | +0.509 | 4.67 | −0.800 |
| B | 0.12 | 0.74 | 5.0 | 0.4166 | 0.393 to 0.440 | 2.327 | 2.446 | −0.071, −0.410 | 1.310 | −0.405 | 7.80 | −0.932 |
| C | 0.16 | 0.78 | 2.4 | 0.4132 | 0.392 to 0.434 | 2.421 | 2.529 | −0.062, −0.354 | 1.344 | −0.553 | 4.05 | −0.727 |
| D | 0.10 | 0.70 | 3.0 | 0.5200 | 0.503 to 0.538 | 2.255 | 2.371 | −0.068, −0.382 | 1.247 | +0.222 | 4.17 | −0.744 |
| E | 0.04 | 0.66 | 1.7 | 0.7460 | 0.744 to 0.752 | 2.217 | 2.312 | −0.065, −0.194 | 1.137 | +1.925 | 2.02 | **+0.215** |
| F | 0.04 | 0.66 | 2.1 | 0.6635 | 0.655 to 0.672 | 2.200 | 2.303 | −0.051, −0.299 | 1.161 | +1.416 | 2.58 | −0.260 |
| G | 0.08 | 0.75 | 4.0 | 0.4639 | 0.387 to 0.434 | 2.364 | 2.470 | **+0.066**, −0.528 | 1.308 | −0.294 | 6.21 | −0.891 |
| H | 0.08 | 0.75 | 4.0 | 0.3567 | 0.387 to 0.434 | 2.336 | 2.462 | **−0.238 ± 0.187i** | 1.331 | −0.629 | 6.55 | −0.902 |

**The scan.** On A to D I look at k = 0 to 8 and m = 0 to 4, on E and F at k and m up to 2, and on G and H up to 1, each
even and odd. The momenta −m need no scan of their own, because the space at rest looks the same if the circle, the
phase and the potential of the second flux are turned round. Each case is calculated in two ways: with the free number
c = 1 and 40 functions for every unknown, and with c = 3 and 50 functions. "Growing" means a rate above 0.001 on A to
D, and above 0.002 on the others. Oscillations that are faster than √(12² + m²/W²) are not looked at.

*Slower growth.* The longest later test with a wave took the time 280. In this time a slower change on D grows by less
than a factor 1.4. Pushes without a wave were followed for up to 25 times as long. There it could matter.

**What I have already seen.**

- **D completely**, with the same scan down to the rate 0.002, and for k ≤ 5 and m ≤ 2 down to 0.001. Nothing grew that
  the rule allows. D is in the test so that its numbers are in the archive in the same form. It says nothing new.
- **Other spaces** with b from 0.05 to 0.2, Q from 0.6 to 0.9 and M b from 1.3 to 10, most of them for low k and m
  only. I found the four predictions with their help.
- **A rehearsal** of the whole probe on seven other spaces in place of the new ones: (b, Q, M b, share) = (0.06, 0.69,
  3.2, 0.5323), (0.11, 0.73, 4.5, 0.4375), (0.15, 0.77, 2.6, 0.4174), (0.04, 0.67, 1.7, 0.7259), (0.04, 0.67, 2.1,
  0.6433), (0.09, 0.74, 4.5, 0.4743) and (0.09, 0.74, 4.5, 0.3673). All gates and predictions passed. The last column
  below shows the results. After this I tightened the limits of P1, P4, P5 and P6, and I widened that of G5 from 10⁻⁴
  to 5·10⁻⁴. The worst value there was 7·10⁻⁵. I also halved the rate that counts as growth on A to D. In the rehearsal
  it was 0.002, and the numerical errors of changes that should not move at all were below 0.0005 there for b ≥ 0.06.
- On the new spaces I calculated only the table above.

## Gates

- **G1.** One of Einstein's equations is not used to find the space. It holds within 10⁻⁸/b². So does a relation that
  follows from two others, within 10⁻⁸.
- **G2.** An exact space is known, R × S² × S³ with radius 0.5 for S² and 0.25 for S³, in which φ is zero, at the top
  of its potential. With M = 11 many harmonics of φ grow there, and one change of the two radii. For k and m up to 2 the
  code finds exactly these above the rate 0.02, and their rates within 10⁻⁶.
- **G3.** In all cases all false changes that grow are found among the solutions. None is missing.
- **G4.** In all cases both ways find the same growing changes, and the rates agree within 0.001 (1 + |q|).
- **G5.** A separate derivation in another gauge covers only changes that keep the sphere and the circle round. It gives
  the same slow changes and the same growth, within 5·10⁻⁴ (b² + |λ|).

## Predictions

| | Prediction | In the rehearsal |
|---|---|---|
| P1 | All eight spaces exist. Λ/b² and (3 − κf²)/b² agree with the table within 3% | +0.2 to +2.0%; +0.2 to +1.8% |
| P2 | On A, B and C both slow changes only swing. Their frequencies agree with those of the table within 15% | −8.8 to +4.5% |
| **P3** | **On A, B, C and D nothing grows that BAM's rule allows, in both versions** | the same |
| P4 | Without the rule only the second and the third change of the simple theory grow. The necks falling together (k = 1, m = 0, even, with four directions) grows on all four, and its λ agrees with the table within 7%. The shift (k = 0, m = 0, odd) grows on A and D, and not on B and C. Its λ/b² agrees within 0.10 | −0.9 to −3.7%; +0.014 to +0.058 |
| P5 | On E waves with m = 1 grow that the rule allows, in both versions, and nothing else that it allows. On F nothing grows that it allows. For the softest wave λW² agrees with the table within 0.01 | −0.0035 and −0.0026 |
| P6 | On G one round change grows without oscillating, and on H two that oscillate. Nothing else grows that the rule allows. Their λ agree with the table within 10% | 1.9 and 2.9% |

P3 answers the first question, P4 the second and P5 the third. P2 and P6 test the window.

If a gate fails, there is no verdict. If the gates hold and a prediction fails, the verdict is that the prediction
failed.

## What a success would not show

- **That the space is stable.** This is only about small changes, about growth above 0.001, and about k ≤ 8 and m ≤ 4.
  On D one of the two slow changes has negative energy, and a finite push can make both grow
  ([vortex_push.md](vortex_push.md)).
- **That a moving or a collapsing space stays round.** The later tests also follow the space while its neck opens and
  collapses. Here the space is at rest.
- **Anything about the wave and the detector.** They are not in this test.
- **That the necks could not leave their places.** Only BAM's rule excludes this, and I impose the rule.
- **Why the strengths fit.** The fluxes, the two fields and Λ are supplied, and the share has to lie in the window.
- **Anything about** discrete events, probabilities or ħ.
