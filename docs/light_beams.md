# Can the neck carry the charges?

24 December 2026. Protocols: [light beams](light_beams_prereg.md), [sliding neck](sliding_neck_prereg.md) ·
[module](../geometrodynamics/waves/light_beams.py) · probes:
[first](../experiments/closure_ledger/light_beams_probe.py), [second](../experiments/closure_ledger/sliding_neck_probe.py),
[exploratory](../experiments/closure_ledger/light_beams_limits_probe.py) · tests:
[first](../tests/test_light_beams.py), [second](../tests/test_sliding_neck.py)

**Result.** In this model yes, but only if whatever holds the neck open also resists being pushed along the handle. Then
two beams of charge that fill the whole handle draw 94 to 98% of a small wave packet's action out of the waves, and most
of it goes into the throat's holonomy. At the Kaluza–Klein coupling the energy inside the neck has a gravitational radius
of 0.25 to 0.36 b. For the charge clouds of the [last test](charge_clock.md) it was 2.1 to 2.4 b.

- **The beams' weight keeps them in step.** Light goes round the handle slightly faster than the packet returns. The
  beams' own gravity delays them, and one particular weight makes up the difference. With their gravity switched off the
  detector never gets more than 22 to 36% of the action.
- **The first test passed all seven predictions, but its model had a gap.** I found that while the test ran. The
  detector gives energy to one beam and takes it from the other, so net energy passes through the neck. Einstein's
  equations do not let that happen in a neck at rest. The neck has to slide in its support.
- **The second test includes this, and all five predictions passed.** If the support's tension falls slowly when the
  neck widens (as radius⁻²), the beams run apart by a factor of almost 50 per round trip and break up in the fourth. If
  it falls quickly (radius⁻⁶ or radius⁻¹⁵), they stay alike within 6% and the transfer works.
- **The condition on the support:** if it slides as a whole, its tension must fall faster than radius⁻⁴·¹. This is
  stricter than the radius⁻² that keeps the [neck's radius stable](neck_restoring.md). It is not sufficient: powers near 5
  and from 7 to 10 fail as well.
- **The charges must have almost no mass.** About 0.1 per charge is the limit at a = 0.24, and less for smaller necks.
  Particles that get their charge from Kaluza–Klein reduction have at least 1.63.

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
| Tension set by a conserved radial flux | 6 | 1.37 | oscillates at 2/b | stay together |

## Second test: the neck may slide

Three other neck sizes. The beams' difference loads the detector, so its frequency is first set from runs without the
packet. The gate passed.

| | a = 0.26 | 0.22 | 0.19 |
|---|---:|---:|---:|
| Neck radius b | 0.0661 | 0.0476 | 0.0357 |
| Round trips M\* | 122 | 243 | 428 |
| **S1.** n = 2: growth rate, measured / calculated | 1.216 / 1.418 | 1.215 / 1.372 | 1.236 / 1.374 |
| — beams break up in round trip | 4 | 4 | 4 |
| **S2.** n = 6: action lost by the packet at M\* | 0.970 | 0.966 | 0.939 |
| — n = 15 | 0.979 | 0.961 | 0.942 |
| **S3.** Largest difference between the beams, n = 6 / 15 | 0.035 / 0.038 | 0.025 / 0.055 | 0.021 / 0.018 |
| — largest r²/b² | 0.132 | 0.089 | 0.065 |
| **S4.** n = 15, detector not retuned: most action lost | 0.020 | 0.005 | 0.002 |
| **S5.** Total energy left over, over the quantum wJ of the detector | 0.002 | 0.002 | 0.002 |
| Detector's frequency raised by, n = 6 / 15 | 0.35% / 2.0% | 0.47% / 2.0% | 0.46% / 2.1% |
| Detector holds at M\*, over J, n = 6 / 15 | 0.72 / 1.00 | 0.67 / 0.80 | 0.65 / 1.13 |

**The detector does not hold everything that the packet loses.** For n = 6 it holds 65 to 72% of the packet's action. The
beams have the rest, as a difference that swings together with the detector: at a = 0.26 they gain 0.53 wJ of energy, and
only 0.24 wJ for n = 15. For n = 15 the detector's reading is not an exact measure, because the beams' difference takes
part in its motion. It lies between 0.80 and 1.13.

The first run of this probe crashed with an overflow, when beams broke up within one round trip, and saved nothing. I
changed how such a run ends, and no limit. The protocol says so.

## Which supports work

*Exploratory.* At a = 0.25, with the detector tuned in the same way:

| n | 4.5 | 5 | 6 | 7 | 8 | 9 | 10 | 11 | 13 | 20 | 50 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| k | 1.08 | 1.18 | 1.37 | 1.57 | 1.77 | 1.96 | 2.16 | 2.36 | 2.75 | 4.12 | 10.0 |
| Action lost by the packet | 0.97 | 0.02 | 0.97 | 0.03 | 0.00 | 0.63 | 0.01 | 0.97 | 0.99 | 0.97 | 0.97 |

For n = 5 the beams break up after 72 of 144 round trips.

For k > 1 the difference between the beams swings at a frequency ν with ν tan(νT/2) = 8λu(k − 1)/b². When ν is
0.5, 2.5 or 4.5 it keeps time with the packet and the detector. The formula puts this at n = 4.9, 8.1 and 11.6. The
transfer fails near the first two, and at n = 10. A search over the detector's frequency found at most 0.63 for n = 7,
0.41 for n = 8 and 0.57 for n = 10 (not archived).

**The mean over the neck.** If the beams' difference is not the same all over the neck, the support's answer depends on
how it works inside. The test uses a mean with the weight radius⁻⁴. With the weight radius⁻³, or with the value at the
centre, the detector's frequency has to be raised by 0.3% or 0.8% instead of 0.4%. After that the packet loses the same
0.97 (n = 6).

## Other limits

**Smaller necks need a more even start** (exploratory). Even a firm support does not stop everything. A tiny difference
between charged beams grows by 1.7 to 1.9% per round trip (n = 6). Without charge there was no growth in 800 round trips
at a = 0.16 (not archived). In one transfer it makes a factor of 24 at a = 0.24 and of 6,000 at a = 0.18. At a = 0.16 the
beams break up after 705 of 813 round trips. Half the charge at the same weight takes twice as long, but the growth
per round trip falls to 0.6%. The factor at a = 0.18 is then 700.

**The charges' mass** (exploratory). A shell with mass runs faster when it gains energy. It then catches up with others,
gravity pulls them together, and ripples grow. The table shows by how many powers of e the shortest ones grow during one
transfer. The energy per charge hardly matters; the smallest of four values is shown.

| Mass per charge | 0.05 | 0.1 | 0.2 | 0.3 | 1.63 (Kaluza–Klein) |
|---|---:|---:|---:|---:|---:|
| a = 0.24 | 3 | 7 | 14 | 21 | 120 |
| a = 0.18 | 12 | 26 | 53 | 79 | 459 |

Seven powers of e are a factor of 1,000. So the limit is about 0.1 at a = 0.24 and below 0.05 at a = 0.18.

For scale: two light-like shells attract each other as strongly as they repel when each has an energy of 2 per charge. The
clouds of the last test had a mass of 0.23 to 0.29 per charge, far below what Kaluza–Klein reduction allows.

**Energy.** The beams hold 7,000 to 22,000 times the energy that the detector gains.

**Size of the packet.** Only this small packet of two waves was tested. It is as wide as the space, and the exchange goes
on all the time. There are no brief contacts any more. A charge at rest could read a single wave as well.

**Approximations.** The support slides as a whole; if parts of it yield, k is another number. It answers at once. For n
= 6 its own frequency 2/b is far above that of the beams. The weight of the electric field is left out. It is below 2%
of the beams' in the even part. In the difference it is below 1% for n = 6 and up to 6% for n = 15. Only S³-symmetric
motion is allowed. The support keeps every sphere at its radius. If the neck could shrink, it would do so by about the
stretch of 1.5 to 3% over n − 2.

## What this means

| Ingredient | Status |
|---|---|
| Weight of the charges at the Kaluza–Klein coupling | **Light enough:** r² is 0.06 to 0.13 b² |
| Timing | From the geometry and the beams' weight. A 10% error in their energy costs 1 to 5% of the share |
| Transfer of the action | A small packet of two waves loses 94 to 98% of it. The detector holds 65% or more |
| Energy balance | Closes without an outside agent, to 0.002 |
| Support that holds the neck open | **Assumed.** It must also resist sliding. The main obstacle now |
| Charges with almost no mass | **Supplied.** Kaluza–Klein particles are too heavy |
| Z(φ), the detector's frequency, the beams' energy, the even start | Supplied |
| Keeping the action | **No.** The exchange is reversible |
| The Alice twist | Not included |
| Discrete events, probabilities, ħ | **Not addressed** |

## Next test

- **The support.** Derive its answer to sliding from an action. Does anything that holds the neck open have k above 1,
  outside the failing range? A support whose tension comes from a conserved radial flux is the natural candidate.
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
python -m pytest -q tests/test_light_beams.py tests/test_sliding_neck.py
```

Each probe takes about five minutes on four cores. The archived runs are `20261223T230729Z_light_beams_probe`,
`20261224T002719Z_sliding_neck_probe` and `20261224T005354Z_light_beams_limits_probe`.
