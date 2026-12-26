# Protocol: two fluxes in place of the dust

26 December 2026, before the three necks below were looked at.
[Space](../geometrodynamics/bulk/two_flux_space.py), [its changes](../geometrodynamics/bulk/closed_shapes.py),
[probe](../experiments/closure_ledger/second_flux_probe.py), tests of the [space](../tests/test_two_flux_space.py) and
of [its changes](../tests/test_closed_shapes.py).

## Question

In [kept_action.md](kept_action.md) the neck keeps the action of a wave, in a closed space that I had balanced by
hand. Around each neck there was a shell of dust, and the cosmological constant ended at this shell. Some matter of
this kind is needed. The first flux, the wound field and a cosmological constant cannot hold such a space alone. The
review of that test suggested a second magnetic flux.

- Can two fluxes, the wound field and one cosmological constant that is the same everywhere hold a closed space with
  two necks at rest? There would be no dust, no strings and no edge.
- Which small changes of this space grow? I look at the metric, both fluxes and the wound field at once.
- Which of them does BAM's antipodal rule exclude?

I expect that such spaces exist, and that the rule leaves one growing change. It should be mostly the size of the
circle, and not that of the volume.

## The model

Everything follows from one action in six dimensions:

```text
∫ √−g [ R/(2κ) − Λ/κ − H²/12 − F²/4 − (f²/2) (∂n)² ]
```

H is the three-form of the first flux, which goes through every sphere S³. F is a Maxwell field. Its flux, the second
one, goes through the surface that is formed by the circle and the distance from the neck. The field n has five
components with n² = 1.

```text
ds² = −N² dt² + dℓ² + W² dθ² + R² dΩ₃²,      n = (cos χ, sin χ Ω)
```

- **Two necks.** At both ends of ℓ the circle closes smoothly, and the sphere has its smallest radius b.
- **One equator.** It is in the middle. There R = 1, which is the unit of length, and N = 1. Both halves are alike.
- **The wound field** goes once around the closed space.
- **At rest.** I choose b and the first flux q²/b⁴. The second flux P²/b⁴, Λ, the strength κf² and the value of χ on
  the neck then follow. So for a given Λ and κf² the two fluxes have to fit each other, as the matter in [Einstein's
  static universe](https://en.wikipedia.org/wiki/Static_universe) has to fit Λ. I do not explain why they should.

**Small changes** go as e^(qt + imθ) and as functions of degree k on the sphere. There are 46 unknowns at each point:
21 for the metric, 15 and 6 for the potentials of the two fluxes, and 4 for n. A change grows if the real part of q is
positive.

**False changes.** Coordinates and potentials are not unique. So I add a gauge condition that contains a free number
c. No real change depends on c. The false ones are known beforehand. They are changes of the coordinates alone, and
violations of the condition. I calculate both separately and take them out.

**BAM's rule.** The antipodal map takes each point of the closed space to the opposite one. It exchanges the two
necks and the two halves, and Ω becomes −Ω. The space at rest does not change if n becomes −n and the Maxwell field F
also changes its sign, as under charge conjugation. BAM's rule allows only changes that this map leaves as they are.
In a second version the map also contains half a turn of the circle. I call a change even or odd by what happens if
only the halves are exchanged, with the change of sign of F and χ → π − χ. The rule allows the sign (−1)^k, and with
half a turn (−1)^(k+m).

**One neck in flat space.** For small necks only two things should move slowly: the radius a of the volume and the
radius L of the circle in it. Far from one neck in flat space N = 1 − A/R² and W = L (1 − C/R²). A space at rest needs
A = C, which fixes the second flux, and Λ = 6C. Let m = L d(3A + 9C)/dL for fixed fluxes. Then the slow changes have

```text
q⁴ + (3m/8) q² − mΛ/4 = 0,      and the circle grows by 8q²/m per cent if the volume's radius grows by one per cent.
```

## Fixed beforehand

I chose b and q²/b⁴. All other numbers here come from one neck in flat space.

| | b | q²/b⁴ | P²/b⁴ | Λ/b² | Rate q of the change that grows | The circle grows by, for 1% of the volume's radius |
|---|---:|---:|---:|---:|---:|---:|
| A | 0.060 | 0.62 | 2.029 | 2.261 | 0.0456 | 4.82% |
| B | 0.085 | 0.74 | 1.750 | 2.493 | 0.0665 | 5.14% |
| C | 0.130 | 0.67 | 1.917 | 2.358 | 0.1014 | 4.75% |

I look at k = 0 to 8 and m = 0 to 4, even and odd. Each case is calculated in two ways: with c = 1 and 36 functions
for every unknown, and with c = 3 and 46 functions. "Growing" means a rate above 0.01. Oscillations that are faster
than √(12² + m²/W²) are not looked at, with W at the equator.

**What I have already seen.** I ran the whole probe on three other necks, (b, q²/b⁴) = (0.05, 0.60), (0.105, 0.70) and
(0.16, 0.65). All gates and predictions passed there. The last column below shows the results. After this I added the
numbers in P1 and lowered the limits of P5 from 10 and 20% to 6 and 15%. The error of P5 grows as b² ln(1/b), and
these limits are for necks up to C. The widest of the other necks misses them. Before that I had looked at two more
necks with k up to 4 and m up to 2, on one of them also at some higher k and m, and at many necks for changes that
keep the sphere and the circle. On A, B and C I calculated only the table above.

## Gates

- **G1.** One of Einstein's equations is not used to find the space. It holds within 10⁻⁸/b². So does a relation that
  follows from two others, κ ∫ N W R³ (ρ + p) dℓ = N(0) b³ from the neck to the equator, within 10⁻⁸. Here ρ is the
  energy density and p the pressure along the circle.
- **G2.** The same code finds what is known exactly for a product of two spheres, with radius 0.5 for S² and 0.25 for
  S³, the same two fluxes and no field n. Only one change grows there, with k = m = 0. It is even, and its rate is
  2.466412. The code finds this rate within 10⁻⁶, and nothing else above 0.02 for k up to 4 and m up to 2.
- **G3.** In all cases all false changes that grow are found among the solutions. None is missing.
- **G4.** In all cases both ways find the same growing changes, and the rates agree within 0.001 (1 + |q|).

## Predictions

| | Prediction | On the other necks |
|---|---|---|
| P1 | The spaces A, B and C exist. P²/b⁴ agrees with the table within 8%, and Λ/b² and (3 − κf²)/b² both agree with Λ/b² in the table within 3% | −1.0 to −6.7%; 0.1 to 1.3%; 0.2 to 1.9% |
| P2 | With BAM's rule exactly one change grows on each neck, in both versions of the rule. It has k = m = 0 and is even | the same |
| P3 | Without the rule exactly five more grow. One has k = m = 0 and is odd. The other four belong together and have k = 1 and m = 0, and are even | the same |
| P4 | The change that grows in P2 does not oscillate. If the volume's radius grows by 1%, the circle grows by at least 3%, and the neck's radius changes at most half as much as the circle. The volume's radius and the circle are read at the equator | 5.2 to 5.6%; 0.20 to 0.40 |
| P5 | Its rate agrees with the table within 6%, and the growth of the circle within 15% | −1.5 to −6.2%; 3.8 to 17.4% |
| P6 | With too little flux, b = 0.085 and q²/b⁴ = 0.40, a change that the rule allows, with k = m = 0, grows at least at the rate 0.2/b | 0.276/b |

P1 to P3 answer the questions. P4 and P5 say what the last growing change is, and P6 shows a limit.

If a gate fails, there is no verdict. If the gates hold and a prediction fails, the verdict is that the prediction
failed.

## What a success would not show

- **That the space lasts.** One change still grows. If P5 holds, it grows by a factor e in the time 1/q, that is
  within 22, 15 and 10 on A, B and C. One exchange of the last test took longer.
- **Why the two fluxes fit** Λ and the strength of the wound field.
- **What happens after a large change.** All this is about small ones.
- **That a wave can still give its action to the neck.** There is no wave and no detector in this test.
- **Anything about slower growth, faster oscillations, or higher k and m** than those above.
- **That these fields exist.** The two fluxes, the wound field and Λ are supplied.
- **Anything about** discrete events, probabilities or ħ.
