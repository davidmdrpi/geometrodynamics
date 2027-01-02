# Does the closed space keep its shape, if each neck carries a vortex?

28 December 2026. [Protocol](vortex_shapes_prereg.md) · modules: [space at rest and simple
theory](../geometrodynamics/bulk/two_flux_space.py), [its changes](../geometrodynamics/bulk/closed_shapes.py) · probes:
[registered](../experiments/closure_ledger/vortex_shapes_probe.py),
[exploratory](../experiments/closure_ledger/vortex_shapes_limits_probe.py) · tests:
[1](../tests/test_vortex_shapes.py), [2](../tests/test_vortex_shapes_probe.py), [3](../tests/test_closed_shapes.py)

**Result.** Yes, against all small changes that I looked at, if three conditions hold: BAM's antipodal rule, a share
of the second flux inside a window, and a new field that is heavy enough. A field whose phase runs once around the extra
circle holds the size of this circle ([second_flux.md](second_flux.md)). Many later tests use it, and the sphere and the
circle always stay round in them. Here I looked at bumps on the sphere and at waves around the circle as well. All five
gates and all six registered predictions passed. One gate [passed only just](#one-gate-hung-on-rounding), and a more
precise second run passes it clearly.

- **With BAM's rule nothing grows.** This holds on three spaces that I had not looked at, and on the space of the
  later tests. In the scan the metric, both fluxes and both fields change at once, for bumps up to degree 8 and up to
  4 waves around the circle.
- **Without the rule the two necks fall towards each other.** This change grows by a factor e in the times 13.0, 7.4,
  5.5 and 9.0. The unit is the time that light needs for the radius of the closed space. On two of the four spaces the
  second flux also moves from one neck to the other. BAM's rule excludes both.
- **A simple calculation explains this.** The two necks pull on each other like two bodies on opposite sides of a
  sphere. One neck in flat space gives the squared rate within 4.2%. The same formulas also explain the five changes
  that the rule excluded in the [last test](second_flux.md).
- **The field must not be too light.** Let M be its mass and W the radius of the circle at the equator. For M W below
  √5 = 2.24 a wave around the circle grows, and BAM's rule allows it. The later tests start with M W = 4.21.
- **One of the later tests gets below this limit.** While the neck opens and collapses, M W falls to 0.89. A rough
  estimate says that the wave has almost no time at the equator. Nearer to the necks it does not exclude growth. So it
  is [still open](#do-the-later-tests-stay-round) if this collapse stays round.

*Not shown.* All this is about small changes of a space at rest. The fields and their strengths are supplied. No wave
and no detector are in this test. There are no records, discrete events, probabilities or ħ.

## The four things that can go wrong

Space has a sphere S³ of radius R, an extra circle of radius W, and the distance ℓ from the first neck. The circle
closes smoothly on both necks, and there R has its smallest value b. At the equator, half way between the necks,
R = 1. The new field φ = g(ℓ) e^(iθ) vanishes on both necks, because its phase has no value there. So each neck
carries a vortex.

I found four changes that can grow. One neck in flat space says beforehand when they do. Nothing is fitted. The
[protocol](vortex_shapes_prereg.md#what-one-neck-in-flat-space-tells-beforehand) has the formulas.

| Change | What happens | When it grows | BAM's rule |
|---|---|---|---|
| Size of volume and circle | A longer circle makes the necks pull harder, and the new field pushes back | If the share of the second flux lies outside a window | Allows it |
| Falling necks (k = 1, even) | Each neck leaves its place, and the pull of the other one grows | Always, on all spaces that I looked at | **Excludes it** |
| Shift of the second flux (k = 0, odd) | One neck gets more of the flux and the other one less | If a neck needs less field for more flux | **Excludes it** |
| Wave around the circle (m = 1) | The phase runs faster on one side and slower on the other | If M W < √5 | Allows it |

**Why the rule stops the fall.** Two bodies at opposite places of a sphere feel no force. But as soon as one of them
moves, the other one pulls it further. BAM's rule treats opposite points as one and the same. If one neck moves, the
other one has to move so that they stay opposite. Then the pull stays zero.

**The light field.** A phase that runs around a short circle costs much energy. For M W < √5 it costs less if the
phase runs unevenly. This is a known instability of patterns with a phase (Eckhaus), and √5 is its value for one turn
on a ring (Tuckerman and Barkley, Physica D 46, 57, 1990). In other systems the pattern can lose its turn in the end. I
have not followed this here.

## The test

I chose b, q²/b⁴ and the mass, and put the share of the second flux into the middle of the window. The share is P²/b⁴
over the value that one neck in flat space needs without the new field. D is the space of the later tests. I had
already looked at it, so it says nothing new.

| | Limit | A | B | C | D |
|---|---|---:|---:|---:|---:|
| b, q²/b⁴ and M b, chosen | | 0.07, 0.68, 3.5 | 0.12, 0.74, 5.0 | 0.16, 0.78, 2.4 | 0.10, 0.70, 3.0 |
| Share of the second flux, chosen | | 0.5436 | 0.4166 | 0.4132 | 0.5200 |
| Λ/b² | | 2.229 | 2.358 | 2.474 | 2.278 |
| M W | | 4.69 | 7.92 | 4.15 | 4.21 |
| **P1.** Λ/b² against one flat neck | within 3% | +0.5% | +1.3% | +2.2% | +1.0% |
| — (3 − κf²)/b² | within 3% | +0.4% | +1.2% | +2.1% | +0.9% |
| **P2.** Frequencies of the two slow changes | | 0.0194, 0.0424 | 0.0332, 0.0740 | 0.0341, 0.0931 | 0.0273, 0.0599 |
| — against one flat neck | within 15% | +7.2%, −2.5% | +3.7%, −3.6% | −14.1%, −2.2% | +5.0%, −3.1% |
| **P3.** Growing changes with BAM's rule, without and with half a turn | 0, 0 | 0, 0 | 0, 0 | 0, 0 | 0, 0 |
| **P4.** Rate q of the falling necks, without the rule | | 0.0769 | 0.1355 | 0.1816 | 0.1106 |
| — its λ = q² against one flat neck | within 7% | −1.1% | −2.7% | −4.1% | −1.9% |
| — shift of the second flux, λ/b² | | +0.528 | −0.364 | −0.488 | +0.252 |
| — its difference from one flat neck | within 0.10 | +0.019 | +0.042 | +0.065 | +0.030 |

Nothing else grows on A to D. P2 was registered for A, B and C.

The other four spaces test when the first and the last change grow. E and F have a light field, and E lies a little
below the middle of its window. G and H have a share above and below the window.

| | Limit | E | F | G | H |
|---|---|---:|---:|---:|---:|
| b, q²/b⁴ and M b, chosen | | 0.04, 0.66, 1.7 | 0.04, 0.66, 2.1 | 0.08, 0.75, 4.0 | 0.08, 0.75, 4.0 |
| Share of the second flux, chosen | | 0.7460 | 0.6635 | 0.4639 | 0.3567 |
| M W | | 2.02 | 2.59 | 6.26 | 6.60 |
| **P1.** Λ/b² against one flat neck | within 3% | +0.2% | +0.2% | +0.6% | +0.6% |
| — (3 − κf²)/b² | within 3% | +0.2% | +0.2% | +0.6% | +0.5% |
| **P5.** Softest wave with m = 1, λW² | | +0.212 | −0.263 | | |
| — its difference from a long tube | within 0.01 | −0.003 | −0.003 | | |
| **P6.** Growing round changes, rate q | | | | 0.0205 | 0.0148 ± 0.0413i |
| — λ against one flat neck | within 10% | | | 0.8% | 2.3% |

Of the changes that the rule allows, only waves with m = 1 grow on E, for all three degrees k that I looked at. On F
none of them grows, and on G and H only the round ones in the table do.

**One prediction was close to its limit.** On C the slower frequency is 14.1% below the simple theory, and 15% was
allowed. This frequency falls to zero at the upper end of the window, so small errors show most there. On E it is even
27% below, but E was not part of P2.

**Gates.** All passed.

- **G1.** The equation that was not used to find the space holds within 3·10⁻¹¹/b², and the exact relation within
  8·10⁻¹⁰. The limit was 10⁻⁸.
- **G2.** For the exact space the code finds all changes that have to grow, and no others, with rates within 10⁻¹⁰.
  The limit was 10⁻⁶.
- **G3.** All 3090 false changes that grow were found. None was missing.
- **G4.** Both ways gave the same growing changes in all cases, but [one was close](#one-gate-hung-on-rounding).
- **G5.** The separate derivation gives the same slow changes within 7·10⁻⁵. The limit was 5·10⁻⁴.

**The verdict** is `NO_SMALL_CHANGE_THAT_BAMS_RULE_ALLOWS_GROWS_ON_THESE_SPACES`.

## One gate hung on rounding

*Added on 29 December.* G4 passed only just. On B there is a case with k = 0 and m = 1 that BAM's rule allows with half
a turn. There the registered code gives growth at the rate 0.00085 in the second way, and 0.001 counts as growth. On A
to D no other rate below the limit was above 0.0006.

I then repeated the whole test with the oldest supported versions of NumPy and SciPy, and with the routines for an older
type of processor. First it stopped on B with an error, because rounding kept the solver for the space at rest just
above its limit. The tests on GitHub had met the same error. With a slightly wider limit it went through, but the rate
in that case was 0.00103. So G4 failed, and the verdict was `UNRESOLVED_GATE_FAILURE`. The other gates and all
predictions passed.

**This growth is a numerical error.** The first way gives 0.00001 or less for the same oscillation, and a real growth
does not depend on the free number c. Three oscillations nearly coincide here, with the frequencies 12.9642, 12.9644 and
12.9651. The last one is false, and only the second way has it. Then an error in the tenth digit is enough to make two
of them seem to grow.

**What I changed.** The gate and its limit are still the registered ones. The calculation is more precise in two places:

- The space at rest starts with one more term of the series around the neck, and its solver has to meet a limit that is
  30 times stricter.
- The columns of the matrix get the same size before they are mixed. Their sizes differ by a factor of up to 50,000, and
  the rounding errors of the largest ones had spread to all others.

In that case the rate is now at most 0.0003 on eight setups. In a scan of all cases on A to D, the largest rate that
does not count as growth is 0.0002. The complete test passes on three setups, and one of them is the setup on which it
had failed. One of these runs is archived. It gives the same numbers as the registered one, in all digits of the tables
above.

| Run | Verdict |
|---|---|
| `20261228T211124Z`, the registered one. All numbers in this report are from it | All gates and predictions pass |
| `20261229T000217Z`, with older libraries and routines | **G4 fails**, the rest passes |
| `20261229T002358Z`, more precise | All gates and predictions pass |

## Limits

- **What the scan covers.** On A to D these are k = 0 to 8, m = 0 to 4, and oscillations up to the frequency 12, or a
  little more for waves around the circle. On the others it is less, as fixed in the protocol. Some
  [more shapes](#exploratory-more-shapes-and-lighter-fields) are exploratory.
- **Slow growth.** Growth below the rate 0.001 would not have been seen on A to D. The longest later test with a wave
  took the time 280. In this time such a slow change grows by less than a factor 1.4. Pushes without a wave were
  followed for up to 25 times as long. There it could matter.
- **What does not grow but is not held either.** The action does not change if the field n is turned as a whole. So
  nothing pushes back if it turns against the necks, and BAM's rule allows this. It was the same without the vortex.
- **BAM's rule is imposed.** Without it the necks fall towards each other, on every space in this test.
- **The wave and the detector of the later tests** are not in this test, and neither are bumps of their own.
- **Finite pushes.** On D one of the two slow changes has negative energy ([vortex_push.md](vortex_push.md)). So a
  larger push can still end in a runaway.

## Exploratory: more shapes and lighter fields

**More shapes.** On A to D I also looked at k from 9 to 13 for m up to 2, at m from 5 to 8 for k up to 3, and at
oscillations up to the frequency 40 for k up to 2 and m up to 1. These are 296 more cases. No further change grows. In
the last two groups only growth above 0.01 counts. I raised this limit after a first run with 0.001. There the
numerical errors of false changes, which only oscillate, look like growth of up to 0.005. They have the frequencies of
false changes, and finer grids do not give a definite rate for them.

**A third version of the rule.** The antipodal map can also turn the circle round. On D the two changes that grow do
not turn over with the circle and the phase. So this version excludes them as well.

**How light may the field be?** I looked at 16 more spaces with b = 0.05, four for each of four fluxes. The wave grows
on exactly those with M W < √5. The nearest ones have M W = 2.14 and 2.37. The difference from the formula for a long
tube is at most 0.006.

| q²/b⁴ | M b | Share | M W | Softest wave with m = 1, λW² | Formula |
|---:|---:|---:|---:|---:|---:|
| 0.66 | 1.65 | 0.7657 | 1.950 | +0.295 | +0.300 |
| 0.66 | 1.75 | 0.7327 | 2.096 | +0.136 | +0.141 |
| 0.66 | 1.95 | 0.6869 | 2.381 | −0.119 | −0.115 |
| 0.66 | 2.05 | 0.6706 | 2.521 | −0.219 | −0.215 |
| 0.70 | 1.55 | 0.7260 | 1.973 | +0.268 | +0.273 |
| 0.70 | 1.65 | 0.6842 | 2.138 | +0.094 | +0.099 |
| 0.70 | 1.80 | 0.6394 | 2.378 | −0.117 | −0.112 |
| 0.70 | 1.90 | 0.6173 | 2.535 | −0.229 | −0.225 |
| 0.74 | 1.40 | 0.7237 | 1.904 | +0.348 | +0.354 |
| 0.74 | 1.50 | 0.6637 | 2.094 | +0.138 | +0.143 |
| 0.74 | 1.65 | 0.6025 | 2.367 | −0.108 | −0.103 |
| 0.74 | 1.75 | 0.5736 | 2.543 | −0.234 | −0.230 |
| 0.78 | 1.30 | 0.6962 | 1.927 | +0.321 | +0.327 |
| 0.78 | 1.40 | 0.6245 | 2.143 | +0.089 | +0.095 |
| 0.78 | 1.55 | 0.5538 | 2.452 | −0.172 | −0.167 |
| 0.78 | 1.65 | 0.5212 | 2.650 | −0.300 | −0.295 |

**The five changes of the last test.** Without the new field the falling necks and the shift of the second flux both
grow on its three necks. The simple theory gives the squared rate of the fall within 1.1% and that of the shift within
10%. I found the formulas after that test, so this is an explanation and not a prediction.

## Do the later tests stay round?

- **Near rest, yes.** Small bumps of the space and waves around its circle do not grow. So the runs with a wave could
  leave them out, as long as the space stays near its state at rest. With a packet of 0.0001 b³ it did so for 14
  exchanges, and with 0.001 b³ it did not ([longer runs](vortex_packet.md#after-the-first-exchange)). *Added later:*
  a round space [can survive much larger packets](loaded_space.md) if the two fluxes are set for them. Small bumps
  and waves [hardly grow there](loaded_shapes.md) within 100 exchange times.
- **While the neck opens and collapses, I do not know.** In [that run](vortex_opening.md) the circle at the equator
  becomes much shorter, and M W falls from 4.21 to 0.89. Then the wave around the circle could grow, and BAM's rule
  allows it.

*A rough estimate.* At every place and time I took the space as a long tube at rest, with the circle and the field of
that moment. Then I added up the rate of the softest wave over the time that a clock at that place shows. This begins
when the neck has opened to 1.14b, and it ends when it has fallen back to 3b. Two grids agree.

| Distance from the neck at rest, over b | 1.5 | 2.5 | 5 | 10 | equator, 16.4 |
|---|---:|---:|---:|---:|---:|
| Growth by a factor e, how many times | 5.5 | 3.7 | 2.0 | 0.6 | 0.2 |

At the equator the clock runs so slowly that only 0.16b of its time are left once the wave can grow. So hardly
anything happens there. At 1.5b a small wave could become more than 200 times as large. But the estimate cannot be
trusted near the necks. It would also let the vortex at rest decay, and the full calculation shows that it does not.
So it is open if a small wave or bump grows while the neck collapses. The [computer-assisted proof](vortex_enclosure.md)
of the last part of a collapse is for a round space, and it says so.

## What this means

| | Two fluxes alone, on A, B and C of the last test | With a vortex on each neck |
|---|---|---|
| Changes that grow with BAM's rule | One, the size of the circle | **None**, if the share lies in the window and M W > √5 |
| Changes that grow without it | Six | Four or five |
| Why the rule is needed | Not known | **The necks fall towards each other**, and the second flux can move |
| Supplied fields | Two fluxes and the field n | One more, with a mass and a strength that have to fit |
| Why the strengths fit | Not explained | **Not explained** |

So BAM's antipodal rule does two things here that the matter does not do. It keeps the two necks opposite each other,
and it keeps the second flux shared equally. The size of the circle is the work of the new field, and the rule does
not help with it.

## Next test

- **Does the collapse stay round?** Follow small waves and bumps while the neck opens and collapses. If one grows
  much, the end of the collapse is not the round one of the later tests.
- **The strengths.** Why should the second flux have the share that the window needs, and why should the new field be
  heavy enough?

## Reproduce

```bash
OPENBLAS_NUM_THREADS=1 python -m experiments.closure_ledger.vortex_shapes_probe
```

```bash
OPENBLAS_NUM_THREADS=1 python -m experiments.closure_ledger.vortex_shapes_limits_probe
```

```bash
python -m pytest -q tests/test_vortex_shapes.py tests/test_vortex_shapes_probe.py tests/test_closed_shapes.py
```

On four cores the probes take about seven and five minutes. The reported runs are
`20261228T211124Z_vortex_shapes_probe` and `20261228T214949Z_vortex_shapes_limits_probe`. Both are from before the
[more precise calculation](#one-gate-hung-on-rounding).
