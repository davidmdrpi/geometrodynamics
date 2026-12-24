# Can the neck carry the charges?

24 December 2026. Protocols: [light beams](light_beams_prereg.md), [sliding neck](sliding_neck_prereg.md) ·
[module](../geometrodynamics/waves/light_beams.py) · probes:
[first](../experiments/closure_ledger/light_beams_probe.py), [second](../experiments/closure_ledger/sliding_neck_probe.py),
exploratory: [limits](../experiments/closure_ledger/light_beams_limits_probe.py),
[checks](../experiments/closure_ledger/light_beams_checks_probe.py) · tests:
[first](../tests/test_light_beams.py), [second](../tests/test_sliding_neck.py)

**Result.** In this model yes, but only if whatever holds the neck open also resists being pushed along the handle. Then
two beams of charge that fill the whole handle draw 94 to 98% of a small wave packet's action out of the waves, and the
throat's holonomy responds strongly. The holonomy's own reading ends at 0.65 to 1.13 of the packet's action. This is not
an exact share, because the beams take part in its motion. At the Kaluza–Klein coupling the energy inside the neck has a
gravitational radius of 0.25 to 0.36 b. For the charge clouds of the [last test](charge_clock.md) it was 2.1 to 2.4 b.

- **The beams' weight keeps them in step.** Light goes round the handle slightly faster than the packet returns. The
  beams' own gravity delays them, and one particular weight makes up the difference. With their gravity switched off the
  detector never gets more than 22 to 36% of the action.
- **The first test passed all seven predictions, but its model had a gap.** I found that while the test ran. The
  detector gives energy to one beam and takes it from the other, so net energy passes through the neck. Einstein's
  equations do not let that happen in a neck at rest. The neck has to slide in its support.
- **The second test includes this, and all five predictions passed.** If the support's tension falls slowly when the
  neck widens (as radius⁻²), the beams run apart by a factor of almost 50 per round trip and break up in the fourth. If
  it falls quickly (radius⁻⁶ or radius⁻¹⁵), they stay alike within 6% and the packet loses nearly all of its action.
- **The condition on the support:** if it slides as a whole, its tension must fall faster than radius⁻⁴·¹. This is
  stricter than the radius⁻² that keeps the [neck's radius stable](neck_restoring.md). It is not sufficient: powers near 5
  and from 7 to 10 fail as well.
- **The charges must have almost no mass.** The limit is about 0.09 per charge at a = 0.24 and 0.03 at a = 0.18.
  Particles that get their charge from Kaluza–Klein reduction have at least 1.63.
- **The assumed support includes a thin layer at each mouth,** with a pressure along the sphere and no energy. I had not
  seen this. A support without it gives almost the same result.

*Corrected after [review](https://github.com/davidmdrpi/geometrodynamics/pull/426):* the layer, the way a break-up is
counted, what the energies and the detector's reading say about the packet's action, and the limits on the mass.

*Not shown.* Nothing here says what holds the neck open or that it resists sliding. Nearly massless charges, their
energy, the detector's frequency and the start are supplied. The transfer is reversible, and there are no discrete
events, probabilities or ħ.

## How the design works

Less charge weighs less but takes longer. Meanwhile the energy in the neck delays the charges, and clouds of charge fall
behind the waves. This design uses that delay.

1. **Two waves always refocus.** Two light-like beams run round the handle in opposite directions. Each has the same
   energy everywhere along the loop, and its charge varies as 1 + cos(πx/L). Such beams read only the two lowest odd
   waves. Two waves refocus completely after their beat period 2π/(ω₁ − ω₀).
2. **Light is too early.** On the bare handle the beat period is longer than a round trip of light, by 0.8 to 0.9 a³.
3. **The beams' weight closes this gap.** The beams all pass the neck and are delayed there. The waves are spread over
   the volume and are delayed less. The energy follows from this condition: about 3.3 b² per unit length, for every
   neck size tried.

The packet consists of the same two waves, with the action J = κb²/8 or 0.012 to 0.024 b³. κ is the angle by which one
round trip turns the detector, and M\* = π/2κ round trips make a full transfer. All of this is calculated from the
static handle.

## First test: equal beams

The gravity of even beams is exact here, up to an assumption about the support. That of uneven beams is of first order.
The gravity of a *difference* between the two beams is missing, so these shares are not the final answer. All gates
passed.

| | a = 0.24 | 0.21 | 0.18 |
|---|---:|---:|---:|
| Neck radius b | 0.0565 | 0.0435 | 0.0321 |
| r²/b² of the energy inside the neck, start → most | 0.102 → 0.108 | 0.075 → 0.080 | 0.055 → 0.059 |
| Round trips M\* | 171 | 291 | 525 |
| **P1, P2.** Detector's share at M\* | 0.980 | 0.976 | 0.969 |
| — calculated beforehand | 0.988 | 0.982 | 0.972 |
| — largest distance from the calculated curve, at any round trip | 0.008 | 0.006 | 0.006 |
| **P3.** Total energy left over, over the detector's gain | 0.0001 | 0.0001 | 0.0003 |
| **P4.** Without the beams' gravity: best share | 0.358 | 0.285 | 0.221 |
| **P5.** 10% too little / too much energy: best share | 0.971 / 0.948 | 0.967 / 0.936 | 0.958 / 0.918 |
| **P6.** Packet a quarter / half a round trip late: best share | 0.568 / 0.044 | 0.567 / 0.036 | 0.567 / 0.030 |
| **P7.** Ripples with Kaluza–Klein mass: growth over calculation | 0.976 | 0.966 | 0.951 |

P1 also passes for the other packet phase, with shares that differ by less than 0.0004. The beams take up the
energy difference between packet and detector, as the clouds did:

| Change up to M\*, over the detector's gain | a = 0.24 | 0.21 | 0.18 |
|---|---:|---:|---:|
| Packet | −1.299 | −1.302 | −1.300 |
| Detector | +1 | +1 | +1 |
| Beams | +0.297 | +0.297 | +0.304 |
| Gravity of the uneven beams | −0.002 | −0.000 | −0.009 |
| Even waves, and electric energy without the detector's own | +0.004 | +0.006 | +0.005 |
| **Sum** | −0.0001 | +0.0001 | −0.0003 |

## What the first model left out

With fixed radii ρ(s) and the stretch A along s, the ts part of Einstein's equations is

$$\frac{3\rho'}{\rho}\,\frac{\partial_t A}{A}=8\pi G_5\times\text{net flow of energy}.$$

At the centre of the neck ρ′ = 0. So no net energy can pass a neck at rest. When the net energy Q has passed, the neck
sits λQ/(2b) away from its place in the support, with λ = r²/E = 1/8. In the runs with n = 6 and 15 below, that is less
than 0.004 b.

The end that the energy entered is now heavier and the other end lighter. This sends still more energy the same way. The
support pushes back. Suppose that it slides through the neck as a whole and that its tension falls as radius⁻ⁿ. Then the
ratio of its push to the pull of gravity is

$$k=\frac{\pi(1+n)}{16},$$

and a difference between the beams grows at the rate σ given by σ tanh(σT/2) = 8λu(1 − k)/b², where u is the beams'
energy per length and T a round trip. Since u ≈ 3.3 b², this does not depend on the size of the neck. For n > 4.1 there
is no such growth.

| Support | n | k | Neck's radius | Beams |
|---|---:|---:|---|---|
| Tension does not respond | 0 | 0.20 | unstable | run apart |
| Neutral | 2 | 0.59 | static at every radius | run apart |
| Tension falls as radius⁻⁶ | 6 | 1.37 | oscillates at 2/b | stay together |

*Corrected on 24 December 2026.* The last row used to say "tension set by a conserved radial flux". That was wrong. Such a
flux has e + p = 0 along s, so nothing in it can slide, and it cannot push back. There is also a problem with the assumed
support itself. By its rules a stretch by l changes its energy density by −(e + p)l and its pressure by +(e + p)l. The
square of its speed of sound is then −1. If its parts could move separately, it would fall apart. The
[next test](neck_support.md) uses a support that follows from an action.

## Second test: the neck may slide

Three other neck sizes. The beams' difference loads the detector, so its frequency is first set from runs without the
packet. The gate passed.

| | a = 0.26 | 0.22 | 0.19 |
|---|---:|---:|---:|
| Neck radius b | 0.0661 | 0.0476 | 0.0357 |
| Round trips M\* | 122 | 243 | 428 |
| **S1.** n = 2: growth rate, measured / calculated | 1.216 / 1.418 | 1.215 / 1.372 | 1.236 / 1.374 |
| — beams differ by half their energy after … round trips | 3.10 | 3.37 | 3.53 |
| **S2.** n = 6: action lost by the packet at M\* | 0.970 | 0.966 | 0.939 |
| — n = 15 | 0.979 | 0.961 | 0.942 |
| **S3.** Largest difference between the beams, n = 6 / 15 | 0.035 / 0.038 | 0.025 / 0.055 | 0.021 / 0.018 |
| — largest r²/b² | 0.132 | 0.089 | 0.065 |
| **S4.** n = 15, detector not retuned: most action lost | 0.020 | 0.005 | 0.002 |
| **S5.** Total energy left over, over the quantum wJ of the detector | 0.002 | 0.002 | 0.002 |
| Detector's frequency raised by, n = 6 / 15 | 0.35% / 2.0% | 0.47% / 2.0% | 0.46% / 2.1% |
| Detector's own reading at M\*, over J, n = 6 / 15 | 0.72 / 1.00 | 0.67 / 0.80 | 0.65 / 1.13 |
| — over the last 12 round trips, n = 6 | 0.66–0.74 | 0.66–0.72 | 0.61–0.69 |
| — over the last 12 round trips, n = 15 | 0.98–1.04 | 0.80–0.88 | 1.07–1.14 |

**How a break-up is counted.** The first run of this probe crashed with an overflow, when beams broke up within one round
trip, and saved nothing. I changed how such a run ends, and the protocol says so. But then an overflow alone counted as a
break-up. The review found this. The code now measures when two shells that mirror each other in the two beams first
differ by half the mean energy. A quarter of the time step gives the same times within 0.005 round trips. An overflow
without that crossing leaves the test unresolved, and S4 needs a complete run. The table shows a new run with these
checks. No limit has changed, and the results are the same.

**How exact the numbers are** (exploratory). The review repeated some of these runs with finer settings. Here are all six:

| | Settings | a = 0.26 | 0.22 | 0.19 |
|---|---|---:|---:|---:|
| Action lost by the packet, n = 6 / 15 | of the test | 0.970 / 0.979 | 0.966 / 0.961 | 0.939 / 0.942 |
| | half the time step | 0.970 / 0.978 | 0.967 / 0.958 | 0.940 / 0.933 |
| | twice the shells, half as wide, detector tuned again | 0.969 / 0.980 | 0.974 / 0.962 | 0.963 / 0.947 |
| Detector's own reading, n = 6 / 15 | of the test | 0.72 / 1.00 | 0.67 / 0.80 | 0.65 / 1.13 |
| | half the time step | 0.73 / 1.00 | 0.68 / 0.74 | 0.66 / 1.08 |
| | twice the shells, half as wide, detector tuned again | 0.75 / 1.09 | 0.71 / 1.06 | 0.72 / 1.12 |

All values are at M\*. The packet's loss there changes by at most 0.024 and is at least 0.93 in every run. The
detector's reading is much less exact: for n = 15 at a = 0.22 it lies between 0.74 and 1.06. It also swings from trip to
trip and can exceed 1, so it is no share of the packet's action. The gate G4 covers only the loss, and only for n = 6 at
a = 0.19. With half the time step the detector is slightly out of tune. For n = 15 at a = 0.19 this lowers the loss to
0.933. Tuned again, the loss is 0.942 as before.

## Where the energy and the action go

Changes in the second test from the start to M\*, over the energy quantum wJ of the detector:

| a | n | Packet | Detector | Beams | Gravity of their difference, with the support's push | Other waves and fields | Sum |
|---|---|---:|---:|---:|---:|---:|---:|
| 0.26 | 6 | −1.258 | +0.724 | +0.469 | +0.059 | +0.008 | +0.002 |
| 0.26 | 15 | −1.243 | +1.001 | +0.207 | +0.031 | +0.004 | +0.001 |
| 0.22 | 6 | −1.264 | +0.668 | +0.593 | +0.000 | +0.005 | +0.002 |
| 0.22 | 15 | −1.229 | +0.802 | +0.110 | +0.313 | +0.005 | +0.000 |
| 0.19 | 6 | −1.237 | +0.655 | +0.521 | +0.054 | +0.009 | +0.002 |
| 0.19 | 15 | −1.205 | +1.125 | +0.071 | +0.003 | +0.006 | +0.001 |

These energies do not tell who holds the missing action. The packet's waves are faster than the detector and give off
about 1.3 times the energy that it needs for the same action. So the beams would gain about 0.3 wJ even if the detector
took all of the action, as in the first test.

**An action for each part** (exploratory). Take two runs whose packets are a quarter period apart, and subtract a run
without a packet. If the packets are weak, half the sum of q₁p₂ − p₁q₂ over all coordinates and momenta stays equal to
the packet's action J. It is a sum over the waves, the detector, and the beams with the neck. At a = 0.26 and M\*, over
the packet's action:

| n | Packet | Waves | Detector | Beams and neck | Sum |
|---|---|---:|---:|---:|---:|
| 6 | 10⁻⁶ J | 0.02 | 0.77 | 0.21 | 1.00 |
| 6 | J | 0.03 | 0.70 | 0.19 | 0.93 |
| 15 | 10⁻⁶ J | 0.01 | 1.00 | −0.01 | 1.00 |
| 15 | J | 0.02 | 0.99 | 0.10 | 1.11 |

A very weak packet gives about a fifth of its action to the beams for n = 6, and next to nothing for n = 15. For the
packet of the test the parts do not add up to 1, because it disturbs the beams too much for this definition. So its exact
shares are not known. What the second test shows is that the packet loses its action and that the detector responds
strongly.

## Which supports work

*Exploratory.* At a = 0.25, with the detector tuned in the same way:

| n | 4.5 | 5 | 6 | 7 | 8 | 9 | 10 | 11 | 13 | 20 | 50 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| k | 1.08 | 1.18 | 1.37 | 1.57 | 1.77 | 1.96 | 2.16 | 2.36 | 2.75 | 4.12 | 10.0 |
| Action lost by the packet | 0.97 | — | 0.97 | 0.03 | 0.00 | 0.63 | 0.01 | 0.97 | 0.99 | 0.97 | 0.97 |

For n = 5 the beams break up after 70 of 144 round trips. Until then the packet never lost more than 0.07.

For k > 1 the difference between the beams swings at a frequency ν with ν tan(νT/2) = 8λu(k − 1)/b². When ν is
0.5, 2.5 or 4.5 it keeps time with the packet and the detector. The formula puts this at n = 4.9, 8.1 and 11.6. The
transfer fails near the first two, and at n = 10. A search over the detector's frequency found at most 0.63 for n = 7,
0.41 for n = 8 and 0.57 for n = 10 (not archived).

**The mean over the neck.** If the beams' difference is not the same all over the neck, the support's answer depends on
how it works inside. The test uses a mean with the weight radius⁻⁴. With the weight radius⁻³, or with the value at the
centre, the detector's frequency has to be raised by 0.3% or 0.8% instead of 0.4%. After that the packet loses the same
0.97 (n = 6). But the detector's own reading then ends at 2.1 or 0.76 instead of 0.74. So how strongly the detector
responds depends on how the support works inside.

## The layer at the mouth

In the neck the sum of the support's energy density and pressure is negative, and outside it is positive. So its assumed
answer to a stretch, an extra pressure along s, changes sign at the mouth. Einstein's equations then need a thin layer on
that sphere, with a pressure along the sphere and no energy. With the lapse N, and with the stretch A at the mouth,

$$8\pi G_5\,p_\text{layer}=\left[\frac{N'}{AN}\right]=2\tan a\,\frac{\ln A}{A}.$$

This is 0.0042 at a = 0.26 and 0.0009 at a = 0.18, for a volume of radius 1. Pressure without energy is not ordinary
matter. Nor is the rest of the support in the neck, which has tension without energy. All results above include the
layer: the waves' frequencies are the limit of those for a support that changes smoothly near the mouth.

- **The design hardly depends on it** (exploratory). Suppose that the support's extra pressure fades to nothing at the
  mouth, so that there is no layer. The beams then need 1.5 to 2.6% less energy and 1.6 to 3.4% more round trips. The
  calculated share changes by at most 0.0012. In the second model, at a = 0.25, the packet loses 0.98 of its action
  for n = 6 and 0.97 for n = 15.
- **When the neck slides,** a layer that stays on its sphere does no work, and its pressure just follows the stretch.
  If it moves along with the neck's support, the support's push changes by up to 0.6% (n = 6, a = 0.26). Almost all of
  this comes from the support's end. The layer's own part is only about ln A = 0.008 of that (estimate).

## Other limits

**Smaller necks need a more even start** (exploratory). Even a firm support does not stop everything. A tiny difference
between charged beams grows by 1.7 to 1.9% per round trip (n = 6). Without charge there was no growth in 800 round trips
at a = 0.16 (not archived). In one transfer it makes a factor of 24 at a = 0.24 and of 6,000 at a = 0.18. At a = 0.16 the
beams break up after 705 of 813 round trips. Half the charge at the same weight takes twice as long, but the growth
per round trip falls to 0.6%. The factor at a = 0.18 is then 700.

**The charges' mass** (exploratory). A shell with mass runs faster when it gains energy. It then catches up with others,
gravity pulls them together, and ripples grow. The table shows by how many powers of e the shortest ones grow during one
transfer. More energy per charge helps only up to a point. The table shows the smallest of up to four values.

| Mass per charge | 0.05 | 0.1 | 0.2 | 0.3 | 1.63 (Kaluza–Klein) |
|---|---:|---:|---:|---:|---:|
| a = 0.24 | 4 | 8 | 16 | 23 | 131 |
| a = 0.18 | 12 | 24 | 48 | 72 | 415 |

Seven powers of e are a factor of 1,000. So the limit is about 0.09 at a = 0.24 and 0.03 at a = 0.18. The table is for the
limit of ever shorter ripples. Its first version gave 3 to 120 and 12 to 459. That was wrong: it used ripples that are
too short for the mesh.

For scale: two light-like shells attract each other as strongly as they repel when each has an energy of 2 per charge. The
clouds of the last test had a mass of 0.23 to 0.29 per charge, far below what Kaluza–Klein reduction allows.

**Energy.** The beams hold 7,000 to 22,000 times the energy that the detector gains.

**Size of the packet.** Only this small packet of two waves was tested. It is as wide as the space, and the exchange goes
on all the time. There are no brief contacts any more. A charge at rest could read a single wave as well.

**Approximations.**

- The support slides as a whole. If parts of it yield, k is another number.
- The formula for k is for a small neck. At a = 0.26 the exact integrals give 1% less.
- The support answers at once. For n = 6 its own frequency 2/b is far above that of the beams.
- The matter in the volume would have to slide at the equator too, by b times as much as the neck. This is left out.
- The weight of the electric field is left out. It is below 2% of the beams' in the even part. In the difference it is
  below 1% for n = 6 and up to 6% for n = 15.
- The support keeps every sphere at its radius. If the neck could shrink, it would do so by about the stretch of 1.5 to
  3.6% over n − 2.
- Only S³-symmetric motion is allowed.

## What this means

| Ingredient | Status |
|---|---|
| Weight of the charges at the Kaluza–Klein coupling | **Light enough:** r² is 0.06 to 0.13 b² |
| Timing | From the geometry and the beams' weight. A 10% error in their energy costs 1 to 5% of the share |
| Transfer of the action | A small packet of two waves loses 94 to 98% of it. The detector responds strongly and reads 0.65 to 1.13 of it by itself, but its exact share is not known |
| Energy balance | Closes without an outside agent, to 0.002 |
| Support that holds the neck open | **Assumed,** with a thin layer at each mouth. It must also resist sliding. The main obstacle at this point, see the [next test](neck_support.md) |
| Charges with almost no mass | **Supplied.** Kaluza–Klein particles are too heavy |
| Z(φ), the detector's frequency, the beams' energy, the even start | Supplied |
| Keeping the action | **No.** The exchange is reversible |
| The Alice twist | Not included |
| Discrete events, probabilities, ħ | **Not addressed** |

## Next test

- **The support.** Derive its answer to sliding from an action. Does anything that holds the neck open have k above 1,
  outside the failing range? *Added later:* [nothing that I tried](neck_support.md). But the exchange works on a neck
  that is a mirror and so cannot slide.
- **The charges.** Can short waves of a massless charged field take the place of the beams?

## Reproduce

```bash
OPENBLAS_NUM_THREADS=1 python -m experiments.closure_ledger.light_beams_probe
```

```bash
OPENBLAS_NUM_THREADS=1 python -m experiments.closure_ledger.sliding_neck_probe
```

```bash
OPENBLAS_NUM_THREADS=1 python -m experiments.closure_ledger.light_beams_limits_probe
```

```bash
OPENBLAS_NUM_THREADS=1 python -m experiments.closure_ledger.light_beams_checks_probe
```

```bash
python -m pytest -q tests/test_light_beams.py tests/test_sliding_neck.py
```

Each probe takes about five minutes on four cores. The archived runs are `20261223T230729Z_light_beams_probe`,
`20261224T023414Z_sliding_neck_probe`, `20261224T025102Z_light_beams_limits_probe` and
`20261224T025716Z_light_beams_checks_probe`. Two older runs are kept. `20261224T002719Z_sliding_neck_probe` has the same
results without the measured break-up times. In `20261224T005354Z_light_beams_limits_probe` the numbers for charges with
mass are wrong, as explained above.
