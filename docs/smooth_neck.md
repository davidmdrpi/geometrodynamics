# A neck made of geometry alone

25 December 2026. [Protocol](smooth_neck_prereg.md) · modules: [neck at
rest](../geometrodynamics/bulk/smooth_neck.py), [shapes](../geometrodynamics/bulk/neck_shapes.py),
[exchange](../geometrodynamics/waves/flux_exchange.py) · probes:
[registered](../experiments/closure_ledger/smooth_neck_probe.py),
[exploratory](../experiments/closure_ledger/smooth_neck_limits_probe.py) · tests: [1](../tests/test_smooth_neck.py),
[2](../tests/test_neck_shapes.py), [3](../tests/test_flux_exchange.py), [4](../tests/test_smooth_neck_probe.py)

**Result.** The exchange works on a neck without a brane, without beams and without charges. An extra circle closes
smoothly on this neck, and a magnetic flux holds it open. All its matter has positive energy. The same flux connects
the waves with the detector. The detector takes 97.4 to 101.6% of a small packet's action, and 86.6 to 98.1% of a
packet a hundred times larger. All five gates and all six registered predictions passed.

- **The neck supplies the coupling.** Its flux is static, so the strength of the coupling is constant in time and this
  background does not radiate. No outside agent does any work. The total energy is constant within 4·10⁻⁹ of what the
  detector takes.
- **I found no growing bump** on an empty neck that is alone in flat space. The scan covers all components of the
  metric and of the flux, for degree 0 to 9 on the sphere and up to 4 waves around the circle.
- **BAM's antipodal map fits this neck.** Together with half a turn around the circle it leaves space smooth. The scan
  covers this version too. On the empty brane neck of the [last test](neck_support.md) BAM's version had growing bumps
  of degree 3, 5 and 7.
- **It is faster.** One exchange takes 4 to 11 round trips instead of 108 to 198. It is a resonance between one wave
  and the detector, and no light has to come back in time.
- **I found a mistake in the last test.** There the energy of the detector's restoring force had no weight. With this
  weight the detector takes 85 to 94% of a small packet and not 98 to 99%, unless it is tuned anew. That report is now
  [corrected](neck_support.md#found-later).
- **The price is a large circle.** Its radius is 1.3 to 1.8 b, so it is as large as the neck. In BAM's version this
  makes all waves of odd degree heavy.

*Not shown.* The scalar, the massive vector and their coupling are supplied. Only the strength of the coupling comes
from a known theory. The vector's mass has to be tuned. The volume outside the mouth is held at rest by assumption,
and the packet's own weight there is left out. Two of the three necks would open if something lifted them over a
barrier. Nothing gets through this neck either. The exchange is reversible, and there are no discrete events,
probabilities or ħ.

## The neck

Space has three directions along a sphere S³ of radius R, one along the circle of radius W, and one away from the
neck. At the neck R has its smallest value b, and W is zero. Around this place the circle and the distance form an
ordinary plane, with the neck at its centre. Light that runs to the centre of a plane comes out on the other side.
Without looking at the circle, one sees it turn round. So from outside the neck is a mirror.

| From the neck outwards | What is there |
|---|---|
| Hole, up to the mouth | A three-form with the flux q through every sphere, and a cosmological constant |
| Shell | Dust. It ends where the circle has stopped growing |
| Volume, up to the equator | Strings that are wound on the circle and keep its size |
| Second half | The same, with a neck of its own. Both halves do the same |

In flat space the hole is an exact solution. In one dimension less it is known as a [topological
star](https://arxiv.org/abs/2011.08851) or [mirror star](https://arxiv.org/abs/2507.14603):

```text
ds² = −N² dt² + W² dθ² + dR²/(N² (1 − b²/R²)) + R² dΩ₃²,   N² = 1 − Q b²/R²,   W² = (1 − b²/R²) b²/(1 − Q),   Q = q²/b⁴
```

The circle closes smoothly only for this W. This is why it cannot be small. Far out its radius is b/√(1 − Q), which is
more than b.

**How firm it is.** Too little flux cannot hold the radius. In flat space the limit is q² = b⁴/3, the same as for an
empty neck with a brane. In this closed space it is lower, 0.29 to 0.32 b⁴ for the three necks below.

**BAM's map.** BAM's antipodal neck says that (s, Ω) and (−s, −Ω) are the same point, where s is the distance from the
neck. Here the places with −s are those half a turn further around the circle. So the map is half a turn together with
Ω → −Ω. No point stays where it is, not even on the neck itself, and so space stays smooth. The map allows only shapes
and waves with even k + m, where k is the degree on the sphere and m the number of waves around the circle.

- Everything that is the same all over the sphere and the circle is allowed. So the exchange is the same with and
  without the map.
- With the map the neck cannot drift. A drift has k = 1 and m = 0.
- Waves of odd k need an odd m. So they have to change along the circle, which makes them heavy. Their lowest
  frequency is about 12, 8 and 5 on the three necks. BAM's rule asks for 5/2.

## How the exchange works

- **The waves** belong to a scalar field φ. Its mass term gives them the frequencies 3/2, 7/2, 11/2 of BAM's antipodal
  rule, within 1.7%. The packet is the lowest of these waves.
- **The detector** is an electric field along the way out of the neck. It belongs to a massive vector, which is a
  two-form in six dimensions. In the volume such a field cannot swing more slowly than its mass, which is 2.0 to 2.7.
  Near the neck it can, because clocks there run at only 0.57 to 0.77 of their speed outside. The slowest swing has
  the frequency 1.8 to 2.1, so it cannot leave the neck. This swing is the detector. It drags a static part of φ
  along, and that lowers its frequency to 1.5 to 1.6.
- **The coupling** is a√κ φ F∧H. H is the flux that holds the neck, and F is the field of the vector. Where φ is not
  zero, the static magnetic flux adds a part to the electric field. So a wave drives the detector. The strength a = √2
  is that of the axion in type IIB theory. That theory also has a dilaton, which this flux would push. I left it out.

If the vector's mass is right, the detector and the lowest wave swing at the same rate. Then the pushes add up, and
after the time T the detector has nearly all of the action. After 2T the wave has it back.

**Why the background does not radiate.** In [holonomy_detector.md](holonomy_detector.md) the background was a charged
field, which radiated its energy away. In [flux_detector.md](flux_detector.md) charges had to be driven from outside,
and in the three tests after that clouds or beams of charge had to fly in step with the waves. Here a static flux
takes their place, and the neck needs this flux anyway.

**Why the detector has a mass.** In the earlier tests the detector was the integral of a potential, and I supplied its
restoring force by hand. I first did the same here. But the energy of such a force has no place, and one of Einstein's
equations failed. The mass of the vector gives a restoring force whose energy has a place and a weight.

## The test

| | Limit | A | B | C |
|---|---|---:|---:|---:|
| b and q²/b⁴, chosen | | 0.065, 0.44 | 0.09, 0.58 | 0.14, 0.72 |
| Radius of the mouth, of the circle | | 0.262, 0.084 | 0.330, 0.132 | 0.433, 0.248 |
| Time T of the exchange, in round trips | | 10.6 | 6.7 | 3.7 |
| **P1.** J = 0.01 b³: detector's share at T, phases 0 and π/2 | ≥ 0.95 | 0.996, 1.003 | 0.992, 1.006 | 0.974, 1.016 |
| **P2.** J = 0.3 b³: share | ≥ 0.9 | 0.985, 0.984 | 0.986, 1.004 | 0.972, 0.998 |
| — J = b³: share | ≥ 0.8 | 0.916, 0.866 | 0.951, 0.981 | 0.956, 0.917 |
| **P3.** J = 0.01 b³ at 2T: detector | ≤ 0.05 | 0.001, 0.001 | 0.002, 0.001 | 0.004, 0.004 |
| — waves | ≥ 0.9 | 0.999, 1.002 | 0.998, 1.004 | 0.994, 1.011 |
| **P4.** Mass 10% too large: share at T | ≤ 0.8 | 0.002, 0.000 | 0.264, 0.241 | 0.594, 0.762 |
| — calculated beforehand | within 0.02 | 0.001, 0.000 | 0.263, 0.240 | 0.593, 0.760 |
| **P5.** Radius, up to 2T | within 5% | −3.3 to +1.9% | −2.2 to +0.6% | −3.0 to +1.4% |
| **P6.** Growing shapes, in 50 cases on two grids | none | none | none | none |

J counts one neck, that is one half of the closed space. The last test counted both halves together. So its largest
packet, 0.3 b³, is 0.15 b³ here. The static part of φ that the detector drags along counts with the detector. A share
can exceed 1 by a few percent, because only the energy is conserved exactly. The radius is read at the steps of the
solver. Between them it goes less than 10⁻⁴ b further.

**Gates.** All passed.

- **G1.** At rest the static and the moving neck agree within 2·10⁻¹¹.
- **G2.** Shorter steps and a finer mesh change the share by less than 10⁻⁸. Twice the modes change it by 0.0008. The
  limit was 0.005.
- **G3.** Four of Einstein's equations, calculated from the metric alone, hold within 0.3%. The limit was 1%.
- **G4.** The energy is constant within 4·10⁻⁹ wJ. The limit was 10⁻⁶.
- **G5.** With too little flux the count finds the one growing shape. Growing changes of the coordinates appear 24
  times, each exactly twice.

## Limits

*Exploratory*, except for packets of 0.01, 0.3 and 1 b³.

**Size of the packet.** Share at T for the phases 0 and π/2:

| J / b³ | 0.01 | 0.1 | 0.3 | 1 | 3 | 10 | 30 |
|---|---:|---:|---:|---:|---:|---:|---:|
| A | 0.996, 1.003 | 0.994, 1.000 | 0.985, 0.984 | 0.916, 0.866 | 0.521, 0.506 | opens | opens |
| B | 0.992, 1.006 | 0.990, 1.006 | 0.986, 1.004 | 0.951, 0.981 | 0.756, 0.700 | 0.148, 0.151 | 0.037, 0.029 |
| C | 0.974, 1.016 | 0.974, 1.012 | 0.972, 0.998 | 0.956, 0.917 | 0.830, 0.650 | 0.042, 0.051 | 0.028, 0.070 |

The fields of a large packet change the radius. This changes the detector's frequency, and it falls out of step. If
the radius is held, 97.6 to 100.5% of a packet of b³ arrives. A detector whose mass is 2% larger gets 95.8 to 102.7%
of it. For 3 b³ even the best mass of the five that I tried leaves neck C at 0.775 for one phase.

**Can the neck open?** Necks A and B have a barrier. Behind it lies a much wider neck with less energy. The barrier is
as high as the energy of a packet of 0.53 b³ on A and of 5.1 b³ on B. Without a packet I pushed the radius inwards.
With 95% of the barrier's energy both necks held for five round trips, and with 105% both opened. After an outward
push neither opened. A packet can have more energy than the barrier without opening the neck, because most of the
energy stays in the waves. Neck C has no wider static neck, and it did not open in any run.

**Again and again.** With a small packet the exchange repeats at least four times. After 7T the detector has 0.964 to
0.994 of the action, and after 8T at most 0.0013. With J = b³ neck B still reaches 0.948 after 7T, but neck A only
0.611.

**Other strengths of the coupling.** For a = 0.7 to 2.8 a small packet gives 0.933 to 1.030, as calculated. A stronger
coupling is faster. On A the exchange takes 18.9 round trips for a = 0.7, and 6.8 for a = 2.8.

**Other waves.** A detector that is tuned to the first wave never takes more than 0.004, 0.010 and 0.026 of a small
packet in the second wave. If it is tuned to the second wave, it takes 0.874 to 0.998 of it.

**Other necks.** For b = 0.04 to 0.2 and q²/b⁴ = 0.36 to 0.8 I calculated the exchange for a neck that does not move.
It takes 2.3 to 19 round trips, and the detector gets 0.922 to 1.020 of the action.

## The shape of the neck

P6 is linear theory for an empty neck that is alone in flat space. It treats all 21 components of the metric and all
15 of the flux's potential at once. A bump of degree k on the sphere can have m waves around the circle.

- **Nothing grows** for k = 0 to 9 and m = 0 to 4. An exploratory scan up to k = 12 and m = 6 finds nothing either.
  Nor do other fluxes from 0.36 to 0.8 b⁴.
- **The window is long enough.** It starts at a growth rate of 0.001/b. A slower bump would grow by a factor of at
  most 1.7 during the longest exchange.
- **Coordinates.** Some solutions grow but only move the coordinates. I take them out, and check that each one appears
  exactly as often as it has to.

In one dimension less, a [study of 2025](https://arxiv.org/abs/2502.04444) reports strong numerical evidence for the
same, for bumps without waves around the circle.

**Is the loaded neck covered?** For small packets it is, in this approximation. In the last test the beams were a load
that this calculation left out. Here the static load is the flux itself, and it is in the calculation. The packet's
scalar and vector affect the shape only at second order.

*Open:* the bumps under a large packet, and the influence of the closed space on the shape. The second is of the order
b. For example, it lowers the least flux from 0.333 to 0.29 on neck C.

## Checks of the model

- **The equations for the shapes** agree with a direct numerical calculation from the full metric and the full
  three-form, within 5·10⁻⁶ and for every type of bump.
- **The moving neck.** With too little flux its radius runs away as fast as in the shape calculation, within 1% for b
  = 0.01.
- **The wider static necks** come from another calculation. They are also stationary points of the moving neck's
  energy.
- **Left out:** the packet's own weight in the volume. I estimate that it changes the detector's clock by less than
  0.03% for J = b³. The two common swings of detector and wave differ by 6 to 16% in frequency, so this is small.

## What this means

| Ingredient | Last test | Here |
|---|---|---|
| Support of the neck | Brane of negative tension, supplied | **Geometry and a flux.** Positive energy only |
| Link between waves and detector | Two charged beams, supplied | **The neck's own flux** |
| Shape of the plain mirror | Open with the beams | No growing bump found, also for the loaded neck with a small packet |
| Shape of BAM's antipodal neck, empty | Bumps grow | No growing bump found |
| Small packet | 85 to 94%, tuned anew more than 99% ([corrected](neck_support.md#found-later)) | 97.4 to 101.6% |
| Large packet | 1 to 9% of 0.15 b³, tuned anew 15 to 81% (corrected) | 86.6 to 98.1% of b³ |
| Round trips | 108 to 198 | 3.7 to 10.6 |
| Extra circle | None | **As large as the neck** |
| Scalar, vector, its mass | Two Maxwell fields and an odd scalar, supplied | **Supplied.** The mass has to be tuned |
| Matter in the volume | Held at rest by assumption | **Held at rest by assumption** |
| BAM's rule for whole packets | Kept the time | **Not used.** One wave is enough. Odd waves are heavy in BAM's version |
| A way through the neck | None | **None** |
| Keeping the action | No | **No.** The exchange is reversible |
| Discrete events, probabilities, ħ | Not addressed | **Not addressed** |

## Next test

- **Keeping the action.** After T the detector gives everything back. What could stop this without an outside agent? A
  second bound swing that takes the action over is one candidate. *Added later:* [tested](kept_action.md). The neck's
  own breathing does not keep it. A volume that is free to grow does for a while, if it is balanced when it is empty.
- **The volume.** What keeps its matter at rest, and the circle at its size?
- **Odd waves.** BAM's rule needs them at 5/2. Is there a neck with BAM's map on which they are light?
- **The mass of the vector.** Does something fix it, for example strings that are wrapped around the neck?
- **Large packets.** Do they make the neck bumpy?

## Reproduce

```bash
OPENBLAS_NUM_THREADS=1 python -m experiments.closure_ledger.smooth_neck_probe
```

```bash
OPENBLAS_NUM_THREADS=1 python -m experiments.closure_ledger.smooth_neck_limits_probe
```

```bash
python -m pytest -q tests/test_smooth_neck.py tests/test_neck_shapes.py tests/test_flux_exchange.py tests/test_smooth_neck_probe.py
```

On four cores the first probe takes about 1.5 minutes and the second about five. The archived runs are
`20261225T054401Z_smooth_neck_probe` and `20261225T060523Z_smooth_neck_limits_probe`.
