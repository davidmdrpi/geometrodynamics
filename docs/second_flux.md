# Can two magnetic fluxes hold a closed space with two necks?

26 December 2026. [Protocol](second_flux_prereg.md) · modules: [space at
rest](../geometrodynamics/bulk/two_flux_space.py), [its changes](../geometrodynamics/bulk/closed_shapes.py) · probes:
[registered](../experiments/closure_ledger/second_flux_probe.py), exploratory:
[1](../experiments/closure_ledger/second_flux_limits_probe.py),
[2](../experiments/closure_ledger/second_flux_vortex_probe.py) · tests: [1](../tests/test_two_flux_space.py),
[2](../tests/test_closed_shapes.py), [3](../tests/test_second_flux_probe.py)

**Result.** Yes, they hold it at rest. But the balance does not last, because one small change grows. In the [last
test](kept_action.md) I had balanced the closed space by hand, with dust around the necks and a cosmological constant
that ended there. The review of that test suggested a second flux instead. Now everything follows from one action, and
there is no dust. All four gates and all six registered predictions passed.

- **At rest.** Two magnetic fluxes, a field that is wound around the space, and one cosmological constant are enough.
  One neck in flat space tells their strengths beforehand, within 5% for the second flux and 1% for the constant.
- **BAM's antipodal rule matters here.** Without it six changes grow. The rule leaves one of them. The other five
  would grow 1.3 to 3.1 times as fast. I looked at the metric, both fluxes and the wound field at once.
- **The change that is left is mostly the size of the extra circle.** If the volume's radius grows by 1%, the circle
  grows by 5.0 to 5.3%.
- **It is faster than a transfer.** It grows by a factor e in the times 22, 15 and 10. On the necks of the last test
  it would grow by a factor e about two or three times during one exchange. So I have not added a wave here.
- **Growth on the exploratory backgrounds too.** I also looked at 56 spaces with b from 0.03 to 0.2, and in each of
  them at least one change grows that the rule allows. A [finer search](two_flux_krein.md) subsequently found narrow intervals between the sampled fluxes where both slow modes oscillate with opposite energies.
  At a 2:1 resonance the leading nonlinear equations allow simultaneous growth.
- **A lead.** A field whose phase runs once around the circle might hold it. It has positive energy and fits BAM's
  rule. If such a field takes over a part of what the second flux does, the full equations have a window without
  growth ([below](#what-could-hold-the-circle)). But there I looked only at changes that keep the sphere and the
  circle round.

*Not shown.* The fields are supplied, and I do not explain why the strengths of the two fluxes fit the other two
constants. All results are about small changes, apart from one estimate. No wave and no detector are in this test.
There are no records, discrete events, probabilities or ħ.

## How it works

Space has a sphere S³ of radius R, a circle of radius W, and the distance ℓ from the first neck. The circle closes
smoothly on both necks. There R has its smallest value b. At the equator, half way between the necks, R = 1, and this
is the unit of length.

| Field | What it does |
|---|---|
| First flux, through every sphere S³ | Keeps the necks open |
| Second flux, through the surface that is formed by circle and distance | Takes the place of the dust. With its field B it has ρ + p = B² along the circle, and the exact integral from the last test needs such matter |
| Field n with n² = 1, wound once around the space | Keeps the wide volume at rest |
| Cosmological constant Λ, the same everywhere | Pushes back against the weight of the necks |

**Two slow changes.** For small necks only the radius a of the volume and the radius L of the circle in it move
slowly. Far from one neck in flat space clocks run at the rate 1 − A/R², and the circle has the radius L (1 − C/R²). A
space at rest needs A = C. This fixes the second flux, and Λ = 6C. The other number is m = L d(3A + 9C)/dL for fixed
fluxes. It says how firmly the necks hold the circle. The squared rates λ = q² are the two solutions of

```text
λ² + (3m/8) λ − mΛ/4 = 0
```

Their product is −mΛ/4 and their sum is −3m/8. Λ is positive. In this leading approximation a nonzero m implies
growth. At m = 0 the equation gives a double zero. Finite-radius terms matter near that degeneracy.
See the [two-flux Krein window](two_flux_krein.md) for the full slow spectrum there.

**BAM's rule.** The antipodal map takes each point of the closed space to the opposite one, and it changes the sign of
n and of the second flux. This leaves the space at rest as it is. The rule allows only changes that also stay as they
are. The five changes that it excludes have the symmetry of the five shapes in which the wound field contracts to one
point. One goes along the line between the two necks, and four go sideways. The last test found these five without
gravity and without necks. With gravity they are slow. For q²/b⁴ = 0.65 their rates fall nearly in proportion to b, so
without necks they should not grow at all.

There are three versions of the map. It can be as above, or contain half a turn of the circle, or turn the circle
round and leave the second flux as it is. The registered test covers the first two. For the third one I checked on
another neck that the changes that grow do not turn over with the circle and the second flux. So this version excludes
the same five.

## The test

I had seen the same pattern on three other necks before I registered the predictions
([protocol](second_flux_prereg.md)). So this test asks if it also holds on necks that I had not looked at. The
registered probe has not been changed since. I only added functions for the exploratory part.

| | Limit | A | B | C |
|---|---|---:|---:|---:|
| b and q²/b⁴, chosen | | 0.060, 0.62 | 0.085, 0.74 | 0.130, 0.67 |
| Second flux P²/b⁴ | | 2.002 | 1.709 | 1.825 |
| Λ/b² | | 2.265 | 2.503 | 2.378 |
| Strength κf² of the wound field | | 2.9918 | 2.9819 | 2.9596 |
| Radius of the circle at the equator | | 0.0618 | 0.1048 | 0.1461 |
| Distance from the neck to the equator | | 1.596 | 1.623 | 1.634 |
| **P1.** P²/b⁴ against one flat neck | within 8% | −1.4% | −2.3% | −4.8% |
| — Λ/b² | within 3% | +0.2% | +0.4% | +0.9% |
| — (3 − κf²)/b² against Λ/b² of one flat neck | within 3% | +0.3% | +0.6% | +1.3% |
| **P2.** Growing changes with BAM's rule, without and with half a turn | 1, 1 | 1, 1 | 1, 1 | 1, 1 |
| **P3.** More without the rule: odd with k = 0, even with k = 1 | 1, 4 | 1, 4 | 1, 4 | 1, 4 |
| — their rates | | 0.137, 0.060 | 0.113, 0.092 | 0.228, 0.135 |
| **P4.** The circle grows by, for 1% of the volume's radius | ≥ 3% | 5.0% | 5.3% | 5.3% |
| — change of the neck's radius over that of the circle | ≤ 0.5 | 0.34 | 0.15 | 0.25 |
| **P5.** Rate q of the change that grows with the rule | | 0.0449 | 0.0656 | 0.0975 |
| — against one flat neck | within 6% | −1.6% | −1.4% | −3.9% |
| — the circle's growth against one flat neck | within 15% | +4.1% | +3.9% | +10.7% |
| **P6.** Too little flux, b = 0.085 and q²/b⁴ = 0.40: fastest rate times b | ≥ 0.2 | | 0.272 | |

The four changes with k = 1 belong together and have the same rate. If the circle grows, the neck becomes a little
narrower. The registered scan covers k = 0 to 8 on the sphere and m = 0 to 4 around the circle, both signs, in two
ways each.

**Gates.** All passed.

- **G1.** The equation that was not used to find the space holds within 1.2·10⁻¹⁰/b², and the exact relation within
  10⁻¹⁰. The limit was 10⁻⁸.
- **G2.** For the product of two spheres the code finds the one growing change, with the rate 2.466412, within 10⁻¹².
  The limit was 10⁻⁶.
- **G3.** All 1314 false changes that grow were found. None was missing.
- **G4.** Both ways gave the same growing changes in all cases.

## Limits

*Exploratory.*

**Other fluxes.** Rates divided by b, for b = 0.1. I also have them for b = 0.03, 0.05 and 0.2, and they follow the
same pattern.

| q²/b⁴ | 0.30 | 0.40 | 0.45 | 0.50 | 0.55 | 0.60 | 0.70 | 0.80 | 0.90 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| With BAM's rule, k = 0 even | 51, 0.87 | 27, 0.95 | 11, 1.08 | 0.90 ± 0.60i | 0.44 | 0.71 | 0.77 | 0.76 | 0.71 |
| Excluded, k = 0 odd | 51 | 27 | 12 | 4.95 | 3.27 | 2.47 | 1.57 | 0.97 | 0.33 |
| Excluded, k = 1 even | 0.57 | 0.76 | 0.83 | 0.89 | 0.94 | 0.98 | 1.06 | 1.11 | 1.16 |

- With q²/b⁴ of 0.45 or less the neck's radius runs away. These are the large numbers. On this neck the rate is 0.7/b
  for 0.2 and 0.1/b for 0.45. BAM's rule does not prevent this.
- At 0.50 and 0.53 two changes grow and oscillate. From 0.55 on it is one that does not oscillate. For b = 0.2 this
  begins at 0.60.
- On the three necks of the last test the rates are 0.065, 0.078 and 0.117. On neck A it is such a pair.

**Faster oscillations.** On A, B and C I also looked at oscillations up to the frequency 2/b, for k up to 2 and m up
to 1, on finer grids. On B I looked at k from 9 to 13 for m up to 2, and at m from 5 to 9 for k up to 3. No further
change grows. Growth that is slower than 0.01 would not have been seen anywhere.

**Other spaces, more shapes.** For (b, q²/b⁴) = (0.085, 0.55), (0.085, 0.90) and (0.2, 0.70) I looked at k up to 4 and
m up to 2. The same six changes grow, and no others.

**What does not grow but is not held either.** The action does not change if the field n is turned as a whole. So
nothing pushes back if it turns against the necks, and BAM's rule allows this.

**After a larger change.** For small necks that keep their fluxes and follow at once I calculated the motion for five
values of q²/b⁴ from 0.60 to 0.85. The time is counted in units of 1/q.

- If the circle is 1% too long at the start, it is twice as long after 4.5 to 4.6, and five times as long after 5.8 to
  5.9. The volume's radius has then grown by 10 to 15% and by 28 to 42%. Up to 3.4 times the length I followed the
  necks. They stay open, and their radius shrinks by at most 12%. Beyond this I assume that they go on pulling as
  before. Then the circle is twenty times as long after 7.4 to 7.7, and both go on growing.
- If the circle is 1% too short, it shrinks. For q²/b⁴ of 0.60, 0.67 and 0.70 it soon reaches 93, 84 and 79% of its
  length. For a shorter circle there is no neck at rest with these fluxes. I have not followed what happens then. For
  0.75 and 0.85 there is no such limit down to half of the length.

## What could hold the circle?

*Exploratory.* The two numbers of one neck also tell what other matter would do, if it takes the place of a part of
the second flux. Let its energy go as aˢ Lᵈ. Then nothing grows slowly if

```text
0 ≤ m ≤ X²/(16Λ − S),      X = s (1 − d) e,   S = s (2 − s) e,   e = its energy for a = L = 1
```

Here m contains the matter's own part, d (d − 1) e. So matter whose energy does not change with the volume (s = 0)
cannot help. This excludes dust and light around the circle. In the table are the shares of P² that may remain. The
other matter does the rest.

| q²/b⁴ | 0.55 | 0.60 | 0.65 | 0.70 | 0.75 | 0.80 | 0.85 | 0.90 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Field wound around the circle, s = 4, d = −1 | 0.894 to 0.896 | 0.691 to 0.708 | 0.553 to 0.586 | 0.446 to 0.490 | 0.357 to 0.409 | 0.280 to 0.335 | 0.210 to 0.264 | 0.144 to 0.191 |
| Branes that fill the volume, s = 4, d = 0 | 0.921 to 0.922 | 0.777 to 0.784 | 0.686 to 0.698 | 0.620 to 0.636 | 0.569 to 0.587 | 0.529 to 0.546 | 0.497 to 0.513 | 0.472 to 0.485 |

- **A field whose phase runs once around the circle** leaves the widest window. It is a complex scalar with a constant
  strength in the volume. If the circle grows, its energy falls, so it pushes the circle outwards. If the volume
  grows, its energy grows. Its energy density is positive. It keeps its sign under BAM's map. If the map contains half
  a turn, the field changes its sign, as n does. If it turns the circle round, the field goes over into its complex
  conjugate.
- **Branes** that fill the volume and sit at one place on the circle leave a narrower one. For strings in the volume
  it is only 0.001 wide.
- **The necks.** The phase has no value where the circle closes. So the field has to vanish on both necks, and each of
  them carries a vortex.
- **The full equations.** I put such a field into them, with the potential U = M² (g² − v²)²/8v² for its strength g.
  Then I looked at the changes that keep sphere and circle round. On all six spaces that I tried there is a window in
  which none of them grows:

| b | q²/b⁴ | M b | Share of P² without growth | Simple theory |
|---:|---:|---:|---:|---:|
| 0.05 | 0.70 | 3 | 0.504 to 0.538 | 0.446 to 0.490 |
| 0.10 | 0.70 | 3 | 0.506 to 0.539 | 0.446 to 0.490 |
| 0.15 | 0.70 | 3 | 0.507 to 0.539 | 0.446 to 0.490 |
| 0.10 | 0.70 | 5 | 0.470 to 0.509 | 0.446 to 0.490 |
| 0.10 | 0.70 | 10 | 0.456 to 0.498 | 0.446 to 0.490 |
| 0.10 | 0.80 | 3 | 0.329 to 0.375 | 0.280 to 0.335 |

The heavier the field, the closer the window comes to that of the simple theory, where the strength is the same
everywhere.

*This is a lead and not a result.* I have not looked at bumps, at waves around the circle, or at the field's phase.
The new field is one more supplied field, and its strength has to lie in the window.

## Checks of the model

- **The equations for the changes** agree with a direct numerical calculation from the full metric, both fluxes and
  the wound field, for arbitrary fields in a space that is not at rest.
- **A second derivation** in another gauge, only for changes that keep sphere and circle, gives the same growing
  changes.
- **The two numbers of one neck.** Its mass and its pull on the circle obey the first law within 2·10⁻⁶ on A, B and C.
  Nothing enforces this. The difference between the full space and the two numbers falls as b² ln(1/b).
- **The space with the new field** obeys the equation that was not used, and the exact relation, within 2·10⁻⁶. False
  changes have known frequencies there, and the calculation finds them within 10⁻⁶.

## What this means

| Ingredient | Last test | Here |
|---|---|---|
| Dust around the necks | Supplied | **None** |
| Cosmological constant | Ends around the necks | **The same everywhere** |
| Balance of the empty volume | Assumed, at every size | **Follows from Einstein's equations**, at one size |
| Matter | Chosen by hand | **From one action.** The two fluxes have to fit the two other constants |
| Both halves do the same | Assumed | **Follows from BAM's rule** |
| Changes that grow | Not examined | All small ones for k ≤ 8 and m ≤ 4. **One** with BAM's rule, six without it |
| Size of the circle | Held by assumption | **Not held.** This is what grows |
| Transfer of a wave to the neck | Yes | **Not tested here** |
| A record, discrete events, probabilities, ħ | Not addressed | **Not addressed** |

So BAM's antipodal rule does something for the space itself here, and not only for the waves in it. Without the rule
the closed space has five more ways to leave its balance.

## Next test

- **The circle.** Does a field that is wound around the circle hold the closed space against all small changes that
  BAM's rule allows? This needs its bumps and its phase, and waves around the circle.
- **Then a wave.** Does the detector on the neck still take the action of a wave in such a space? And can it keep the
  action? In the last test it could, because the volume grew.
- **The strengths.** Why should the two fluxes fit Λ and the strength of the wound field?

## Reproduce

```bash
OPENBLAS_NUM_THREADS=1 python -m experiments.closure_ledger.second_flux_probe
```

```bash
OPENBLAS_NUM_THREADS=1 python -m experiments.closure_ledger.second_flux_limits_probe
```

```bash
OPENBLAS_NUM_THREADS=1 python -m experiments.closure_ledger.second_flux_vortex_probe
```

```bash
python -m pytest -q tests/test_two_flux_space.py tests/test_closed_shapes.py tests/test_second_flux_probe.py
```

On four cores the probes take about 2.5, 4 and 0.7 minutes. The reported runs are
`20261226T060916Z_second_flux_probe`, `20261226T063610Z_second_flux_limits_probe` and
`20261226T063058Z_second_flux_vortex_probe`.
