# What holds the neck open?

24 December 2026, [corrected](#found-later) on 25 December. [Protocol](neck_support_prereg.md) · modules: [supports
and shapes](../geometrodynamics/bulk/neck_support.py), [mirror neck](../geometrodynamics/waves/mirror_neck.py) ·
probes: [registered](../experiments/closure_ledger/neck_support_probe.py),
[exploratory](../experiments/closure_ledger/neck_support_limits_probe.py),
[correction](../experiments/closure_ledger/neck_support_spring_probe.py) · tests: [1](../tests/test_neck_support.py),
[2](../tests/test_mirror_neck.py)

**Result.** The exchange works with a support that follows from an action, if the neck is a mirror and not a passage.
A brane of negative tension and a radial flux hold this neck open. Its radius, the beams, the waves and the detector
all move by their own equations. The detector ends with 98.2 to 99.4% of a small packet's action. Both gates and all
seven registered predictions passed.

**Corrected.** This model gives no weight to the energy of the detector's restoring force, and that breaks one of
Einstein's equations. With such a weight the detector ends with 85 to 94%, which is below the registered limit of 95%.
Tuned anew, it ends with more than 99%. Larger packets do much worse. See [Found later](#found-later).

- **On a passage, every support that I tried fails.** The [last test](light_beams.md) needed a support that resists
  sliding, with k above 1. A ghost scalar gives exactly 1/2. A fluid of negative density with a radial flux gives 0.82
  to 0.92. A brane of negative tension with a radial flux stays below 1 as well.
- **A mirror cannot slide.** Light turns round at the neck, so no net energy passes. BAM's antipodal neck, where (s,
  Ω) and (−s, −Ω) are the same point, has this property too.
- **BAM's antipodal neck loses its shape** with this brane, at least if it is empty and alone in flat space. There its
  bumps of degree 3, 5 and 7 grow. For a loaded neck I estimate a growth of 4 to 6-fold per round trip.
- **For the empty mirror neck I found no growing mode** in the registered window, for scalar harmonics of degree 2 to
  9 and vector harmonics of degree 2 to 6. On this neck (s, Ω) and (−s, Ω) are the same point. Whether it keeps its
  shape with the beams, over the whole exchange, is open.
- **The neck's radius has a positive inertia** once the constraints are solved. An [earlier report](neck_restoring.md)
  had left this open. For enough flux its stiffness is positive as well.
- **The exchange is cleaner than before.** Waves and detector together keep the packet's action within 0.1%, so the
  detector's share is now well defined. An uneven start does much less harm.
- **The detector has to be tuned for the size of the packet.** A full detector widens the neck, and that lowers its
  frequency. If it is tuned for small packets, it ends with only 0.28 to 0.75 of a packet of 0.3 b³. Tuned 0.18 to
  0.26% higher, it ends with 0.93 to 0.98 (exploratory). With the weight of the restoring force it takes less than
  0.1, and a new tuning no longer repairs this on necks A and B.

*Not shown.* The brane of negative tension is supplied. So are two Maxwell fields, massless charges, their energy and
the detector's frequency. The matter in the volume is held at rest by assumption. Nothing gets through a mirror neck.
The exchange is reversible, and there are no discrete events, probabilities or ħ.

## Supports of a passage

If net energy passes the neck, the neck slides in its support. The two beams stay together only if the support's push
beats the pull of gravity. The ratio of the two is k. In the last test the support was assumed. These follow from an
action or an equation of state:

| Support | k | A difference between the beams grows, per round trip |
|---|---:|---|
| Ghost scalar | 1/2 | 66-fold |
| Negative fluid with a radial flux, speed of sound² = 0.01 | 0.91 to 0.92 | |
| — 0.1 | 0.84 to 0.85 | |
| — 0.5 | 0.82 to 0.83 | |
| — 1 | 0.82 | 7-fold |
| Brane of negative tension with a radial flux | below 1 | 13 to 42-fold |

The first two growth rates are for the beams of the last test, the third is for those of this test. All are
calculated.

- **Ghost scalar.** The 1/2 is exact. It holds for every static massless scalar, whatever the sign of its energy,
  because R_tt = 0. The radius is unstable as well. It [runs away](focus_action_admission.md) by a factor e in the
  time 0.58 b.
- **Fluid and flux.** This is the five-dimensional form of a [wormhole that is stable in four
  dimensions](https://arxiv.org/abs/1312.6929). The two values of k are for a fluid that is held at the proper
  distance 6 b and 20 b from the centre.
- **Brane and flux.** After the energy Q has passed, the clock on the side where it came out runs slower. The
  difference is λQ/(fb²), with f at the brane and λ = r²/E. It always drives the beams apart.

This does not prove that no support can work.

**Two corrections to the last report.** Its support with n = 6 is not a conserved radial flux, as I had written. Such
a flux has e + p = 0 along s. Nothing in it can slide, so it cannot push back either. And the assumed support could
not consist of parts that move separately. By its rules a stretch by l changes its energy density by −(e + p)l and its
pressure by +(e + p)l. The square of its speed of sound is then −1, and every ripple in it grows.

## The mirror neck

The points s and −s are the same place. Light that comes in turns round and goes out again. On the loop everything
looks as before, with two equal halves. On BAM's antipodal neck light comes out at the opposite point −Ω instead. As
long as everything is the same all over the S³, this makes no difference, so the exchange is the same there.

- **What holds it.** Around an empty neck f = 1 − m/R² + q²/R⁴ − R²/2, with q the radial flux of a three-form. The
  brane sits where light can circle the neck. An empty neck keeps its radius if q² is above b⁴/3.
- **What moves.** Between the neck and the mouth Einstein's equations are solved exactly for everything that is the
  same all over the S³: the radius, the light, and the weight of both electric fields. The exception is the detector's
  restoring force, see [Found later](#found-later).
- **What is held.** The volume outside the mouth, with its dust. By itself that dust would not stay at rest.
- **What is left out.** The weight of the restoring force. Also the packet's own weight, and the gravity of uneven
  beams in the volume. In an earlier version of the model I added these two on two other necks. The best share changed
  by at most 0.0003 (not archived).
- **The equator** is a mirror too. The sphere there bends to neither side, so this mirror needs no matter.
- **The detector** is the line integral of its field from the neck to the equator. It needs no closed path. The field
  changes its sign at both mirrors, so a change of gauge vanishes there and does not alter the integral.

**Timing.** BAM's antipodal rule keeps the time, as in all these tests. After one round trip the two lowest odd waves
are back together, turned by about a quarter cycle. A detector with a frequency near 5/2 turns by the same angle.
Light is delayed at the neck. It returns together with these waves for one radius only. This b is 0.117 to 0.135 of
the volume's radius here. For a neck 10% wider or narrower the calculated share is 0.45 to 0.69.

## The inertia of the radius

The [report on the breathing neck](neck_restoring.md) asked how a real support responds to a change of the radius, and
whether the inertia is positive. There the motion was prescribed. Here the constraints are solved, and the energy
inside the mouth is an exact function of the radius and its momentum.

- **The inertia is positive,** at every flux for which such a neck exists.
- **The response is n = 6q²/b⁴** for the empty neck, where n = 2 is neutral. So the radius runs away for less flux
  than q² = b⁴/3 and swings for more.
- **A slow neck is possible.** Close to that value it swings as slowly as one likes. For b = 0.11 it swings at the
  detector's 5/2 if q²/b⁴ = 0.37. The necks of this test swing at 2.7 to 3.1.

This holds for motion that is the same all over the S³. The mixing of the radius with the conformal field, the other
problem in that report, is not part of this model.

## The test

The packet has the action J = 0.01 b³ if not said otherwise.

| | Limit | A | B | C |
|---|---|---:|---:|---:|
| q²/b⁴ and u/b², chosen | | 0.42, 1.0 | 0.44, 0.8 | 0.47, 1.2 |
| Neck radius b | | 0.1172 | 0.1235 | 0.1352 |
| Round trips M\* | | 176 | 198 | 108 |
| **P1.** Detector's share at M\*, phases 0 and π/2 | ≥ 0.95 | 0.983, 0.982 | 0.994, 0.993 | 0.991, 0.991 |
| **P2.** Radius moves by at most, over b | ≤ 0.005 | 0.0017 | 0.0011 | 0.0019 |
| — energy of a shell of light changes by at most | ≤ 0.25 | 0.128 | 0.126 | 0.121 |
| **P3.** Action left over, over J | ≤ 0.01 | 0.0009 | 0.0002 | 0.0003 |
| — energy left over, over wJ | ≤ 0.01 | 0.00005 | 0.0003 | 0.0002 |
| **P4.** Packet half a round trip late: share | ≤ 0.25 | 0.145 | 0.154 | 0.169 |
| — calculated beforehand | | 0.146 | 0.154 | 0.170 |
| **P5.** J = 0.3 b³: share | ≤ 0.9 | 0.283 | 0.549 | 0.751 |
| — without the weight of the electric fields | ≥ 0.98 | 0.996 | 0.994 | 0.997 |
| **P6.** Too little flux: growth rate of a push, measured | within 10% | 3.58 | 3.35 | 3.25 |
| — calculated | | 3.45 | 3.25 | 3.09 |
| **P7.** Empty antipodal neck: growing modes of degree 3, 5, 7 | 1 each | 1, 1, 1 | 1, 1, 1 | 1, 1, 1 |
| — empty mirror neck: scalar degree 2 to 9, vector degree 2 to 6 | none | none found | none found | none found |

- **Gates.** At rest light has the speed 1 within 10⁻¹⁴, and the force on the brane is below 5·10⁻⁷. On neck A half
  the time step, twice the shells, a finer mesh and another layer change the share by at most 0.0031. The limit was
  0.005.
- **P6.** The rates are 3 to 5% above the calculation, which leaves out what the reflected light does on its way out.
- **Both quadratures arrive.** On neck A the detector's energy ends at 0.90 wJ in the field and 0.09 wJ in the spring
  for one phase of the packet, and the other way round for the other phase.

**Changed after the review.** The run that is reported here is the registered one. The code that judges it has become
stricter. It now wants every neck, run, refinement and shape of the protocol, and a partial run gets no verdict. A
neck counts as lost only if its radius was seen to change by more than 0.3 b, and without a full round trip there is
no share. Numerical errors stop the probe. The registered run passes the stricter code as well, and a new run of the
changed probe gives exactly the same numbers.

**Where the energy goes.** Changes up to M\* for phase 0, over wJ. This is what the detector needs for all of the
action.

| | A | B | C |
|---|---:|---:|---:|
| Packet | −1.224 | −1.233 | −1.222 |
| Detector, with the change of the beams' own field | +0.984 | +0.994 | +0.992 |
| Beams | +0.244 | +0.241 | +0.229 |
| Gravity | −0.004 | −0.002 | +0.000 |
| **Sum** | +0.0000 | +0.0003 | −0.0002 |

The packet's waves are faster than the detector, so they give off more energy than it needs for the same action. The
beams take the rest. They hold about 1,600 to 2,200 wJ.

## Found later

I found this on 25 December, while I built the [next neck](smooth_neck.md). There I check Einstein's equations along
whole runs.

**The mistake.** I had put in the detector's restoring force by hand, and gave its energy no weight. When the detector
swings, energy goes back and forth between this force and the detector's field, which has weight. So the energy inside
the mouth changes although none flows in or out. Einstein's equation for the flow of energy forbids that.

**The repair.** A force that is put in by hand does not say where its energy is. I spread this energy like that of the
field. Then the energy inside stays constant. The spreading is an assumption, and these runs are exploratory.

| Detector's share at M\* | A | B | C |
|---|---:|---:|---:|
| J = 0.01 b³, as registered (P1) | 0.983, 0.982 | 0.994, 0.993 | 0.991, 0.991 |
| — restoring force with weight | 0.853, 0.853 | 0.929, 0.929 | 0.941, 0.941 |
| — with weight, detector tuned higher | 0.997 (by 0.08%) | 0.999 (by 0.06%) | 0.999 (by 0.08%) |
| J = 0.3 b³, as registered (P5) | 0.283 | 0.549 | 0.751 |
| — restoring force with weight | 0.095 | 0.036 | 0.005 |
| — with weight, best of four higher tunings | 0.155 (by 0.65%) | 0.393 (by 0.55%) | 0.815 (by 0.85%) |

- **P1 needs a new tuning.** Without it the shares are below the limit of 0.95. P2 to P5 also hold with the weight. P6
  and P7 have no detector in them.
- **Why.** A full detector slows itself, because its energy opens the neck a little and lets clocks there run slower.
  With the weight of the restoring force this effect is five to six times as strong. An action of b³ would lower the
  frequency by 11, 7 and 8% on A, B and C, instead of 2, 1 and 1%.
- **Larger packets.** An estimate with two coupled swings says that no tuning can bring a whole packet over if J is
  above about 0.08, 0.11 and 0.19 b³. In the registered model this limit is 0.43, 0.66 and 1.05 b³.

## Limits

*Exploratory*, except for the numbers of P1 and P5. All runs here use the registered model, without the weight of the
restoring force.

**Size of the packet.** Share at M\*:

| J / b³ | 0.01 | 0.03 | 0.1 | 0.3 | 0.3, radius held | 0.3, detector tuned higher |
|---|---:|---:|---:|---:|---:|---:|
| A | 0.983 | 0.958 | 0.794 | 0.283 | 0.993 | 0.928 (by 0.26%) |
| B | 0.994 | 0.984 | 0.911 | 0.549 | 0.991 | 0.962 (by 0.18%) |
| C | 0.991 | 0.984 | 0.946 | 0.751 | 0.994 | 0.980 (by 0.18%) |

The field of a full detector pushes the neck open, by about 1% for the largest packet. This lowers the detector's
frequency, and it falls out of step. If the radius is held, 99% arrives although the field still has its weight. A
detector that is tuned higher recovers most of the loss. So in this model the limit in P5 is mostly one of tuning. But
it also means that the exchange is linear only for small packets.

**An uneven start.** I changed the energy of every shell of light at random, with two draws each. A change of 1% gives
shares of 0.971 to 0.997, 3% gives 0.930 to 0.999, and 10% gives 0.675 to 0.962. A tiny difference between two runs
without a packet grows by a factor of 1.8 to 2.3 during one exchange. In the last test this factor was 24 to 6,000.

**Afterwards.** The exchange runs backwards. After 2M\* round trips the detector has at most 0.001 of the action, and
the waves have the rest.

**A push of the radius.** Without charges, A, B and C recover from a push of 5 to 9% of b. After a push that is 7%
larger the neck opens, even if the push was inward. Its radius then grows by more than 0.3 b within five round trips.

**Less flux.** The light on the brane weakens the hold. With u = b² the neck opens at q²/b⁴ = 0.36 during the second
round trip. At 0.37 it holds, but the share is only 0.58. At 0.38, 0.40, 0.45 and 0.48 it is 0.854, 0.961, 0.993 and
0.995.

**Finer shells.** With 256 shells of a quarter of the width, the shares of P1 are 0.979, 0.993 and 0.989.

## The shape of the neck

The transfers keep everything the same all over the S³. A real neck can also get bumps. P7 looks for modes that grow
as e^(σt) on an empty neck that is alone in flat space. It searches a finite window with σ above 0.005/b, which the
[protocol](neck_support_prereg.md) gives in full. The bumps of degree 1 are left out, because the neck can also drift
as a whole there.

**BAM's antipodal neck has growing ones.** Under (s, Ω) → (−s, −Ω) bumps of odd degree have opposite signs on the two
sides of the brane, so the brane bends. For degree 3, 5 and 7 this bending grows with σ from 0.060/b to 0.068/b. In
the round-trip time of the loaded necks that would be 4 to 6-fold. This is only an estimate, because neither the beams
nor the equator are in the calculation of σ. The likely reason for the growth is the negative tension. The brane's
motion then has negative energy, and when it radiates it swings more.

**For the mirror neck I found none,** for scalar harmonics of degree 2 to 9 and vector harmonics of degree 2 to 6. The
brane cannot bend there, because both of its sides are the same place.

**What this leaves open.** The registered window starts too high for the exchange. A mode just below 0.005/b could
still grow by 13 to 25 e-folds during M\* round trips. After the review I counted again from 0.0001/b, which is about
half an e-fold at most (exploratory). The mirror neck has no growing mode there either, with the outer boundary at 14
b and at 28 b. But all of this is for an empty neck in flat space. It does not show that a loaded neck in the closed
space keeps its shape.

**A way to keep BAM's map.** If Ω and −Ω are the same point as well, bumps of odd degree do not exist. The
identification of (s, Ω) with (−s, −Ω) then holds too. But this would change the whole space and not only the neck,
and no ordinary field of odd degree could exist in it. The [next neck](smooth_neck.md) keeps the map in another way.

That necks of this kind can keep their radius [was known](https://arxiv.org/abs/1411.5454). A [review of
2020](https://arxiv.org/abs/2002.02577) says that nobody had calculated their other shapes, and I found no later work.
On a passage with this brane the bumps of degree 2, 4 and 6 grow too (exploratory, q²/b⁴ = 0.42 and 0.47).

## Checks of the model

- **The equations for the shapes** solve the full equations of Einstein and of the three-form. The check uses the
  Riemann tensor of the perturbed metric from numerical derivatives and shares no algebra with the module.
- **The energy of the moving neck and the static neck** come from two separate calculations. They agree on the speed
  of light and on the force on the brane.
- **A thin shell of light that bounces off the brane** moves it as the junction condition says, within 0.5%. This
  check sees a mistake that an earlier version of the model had. It had left out the momentum of the light in the
  coordinates that move with the brane, and was off by more than 8%.

## What this means

| Ingredient | Status |
|---|---|
| Support of the neck | **From an action:** a brane of negative tension and a radial flux. The brane itself is supplied |
| Sliding | Cannot happen on a mirror |
| Radius | Positive inertia. Stable for enough flux, with the beams too |
| Shape | **Open for the loaded neck.** On the empty mirror neck I found no growing mode. BAM's antipodal neck has some |
| Transfer of the action | **Corrected:** 85 to 94% of a small packet, and more than 99% after a new tuning. Larger packets do much worse |
| Energy balance | Closes without an outside agent, to 0.0003 |
| Matter in the volume | **Held at rest by assumption** |
| Two Maxwell fields, the odd scalar, massless charges | **Supplied** |
| Radius, energy of the beams, detector's frequency | Have to fit each other. Supplied |
| A way through the neck | **None.** The neck is an end of space |
| Keeping the action | **No.** The exchange is reversible |
| Discrete events, probabilities, ħ | **Not addressed** |

## Next test

- **The shape of the loaded neck.** Do bumps grow while the beams run, in a space that ends at the equator? The cutoff
  has to follow from the length of the exchange. One e-fold in M\* round trips is σ = 0.0002/b to 0.0004/b. This also
  needs a model of how the beams and the volume's matter answer to bumps.
- **A mirror without negative energy.** If a small extra circle closes smoothly at the neck, space ends there without
  a brane, and a flux can hold it open. [Topological stars](https://arxiv.org/abs/2011.08851) are made like this in
  one dimension less. Does the exchange work on such a neck? [It does](smooth_neck.md), but the circle cannot be
  small.
- **The radius as the detector.** With this support a neck can swing at 5/2 with positive inertia. Does it still do so
  when the conformal field pulls on it?
- **The volume.** What keeps its matter at rest?
- **The charges.** Can short waves of a massless charged field take the place of the beams?

## Reproduce

```bash
OPENBLAS_NUM_THREADS=1 python -m experiments.closure_ledger.neck_support_probe
```

```bash
OPENBLAS_NUM_THREADS=1 python -m experiments.closure_ledger.neck_support_limits_probe
```

```bash
OPENBLAS_NUM_THREADS=1 python -m experiments.closure_ledger.neck_support_spring_probe
```

```bash
python -m pytest -q tests/test_neck_support.py tests/test_mirror_neck.py
```

On four cores the first probe takes about two minutes, the second about six and the third about three. The archived
runs are `20261224T071112Z_neck_support_probe`, `20261224T093923Z_neck_support_limits_probe` and
`20261225T063145Z_neck_support_spring_probe`. An older exploratory run is kept.
`20261224T073653Z_neck_support_limits_probe` has the same numbers, without the radius at which a neck was lost and
without the counts from 0.0001/b.
