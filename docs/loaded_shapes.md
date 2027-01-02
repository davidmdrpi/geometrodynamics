# Do bumps or gravitational waves grow in a closed space with a wave packet inside?

2 January 2027. [Protocol](loaded_shapes_prereg.md) · [equations and time
steps](../geometrodynamics/bulk/loaded_shapes.py) · probes:
[registered](../experiments/closure_ledger/loaded_shapes_probe.py), exploratory
[1](../experiments/closure_ledger/loaded_shapes_turn_probe.py),
[2](../experiments/closure_ledger/loaded_shapes_grid_probe.py) · tests: [1](../tests/test_loaded_shapes.py),
[2](../tests/test_loaded_shapes_probe.py), [3](../tests/test_loaded_shapes_report.py)

**Result.** No growth beyond the registered limits, for small changes on 15 spaces and 100 exchange times. This was the
main prediction, and it passed. But the registered verdict is `REGISTERED_PREDICTION_FAILED`, because a smaller
prediction failed on a gap in my rule. Longer runs on four of the spaces then showed one very slow growth, on the space
K5 (exploratory).

A closed space can hold a large wave packet, if its two magnetic fluxes are set for it
([loaded_space.md](loaded_space.md)). In all runs so far the sphere S³ and the circle stayed round, because nothing else
was allowed. The pressure of the packet oscillates, and two bumps or two gravitational waves together could take energy
from it. Here all fields may change, while the round space moves with the packet inside.

- **Nothing passed the limits within 100 exchange times.** The largest factor was 1.056, and 1.2 was allowed. The
  partner part, which every lasting growth needs, was 0.103 at most, and 0.2 was allowed.
- **The reason is a gap between two frequencies.** Two of the slowest bumps need at least 3.99 together. The packet
  offers 3.27 at most. If I shake a space by hand with the right frequency, bumps do grow, at the rate of a simple
  theory.
- **One prediction failed.** On the space K1 at rest one change grew very fast. It [comes from the
  grid](#the-prediction-that-failed) and not from the space. My rule did not separate the two.
- **One measure was not what I had described.** The registered factor [misses a part of the
  growth](#a-mistake-in-the-factor). The safe upper limit is 1.149, so the main prediction still holds.
- **The gap does not protect for ever.** On K5 one vibration [grows with itself](#the-slow-growth-on-k5), by about 10%
  in 300 exchange times. A much weaker push at second order has the right frequency there. On B, C and K4 a similar slow
  rise is [harmless](#the-slow-rise-that-is-harmless).

*Not shown.* Large bumps, other phases of the packet, and times beyond 300 exchange times. Only four spaces were
followed for longer than 100, and only one kind of bump. On nine of the 15 spaces nothing was followed for waves around
the circle, because they are too fast for my way of reading them off. The fluxes are still set by hand. There are no
records, discrete events, probabilities or ħ.

![Left: on all 15 spaces the packet offers less than two of the slowest bumps need. Right: without the uniform turn, the
part with the opposite frequency stays small on B, C and K4 and rises steadily on K5.](loaded_shapes.svg)

*Left:* numbers of the registered run. *Right:* exploratory.

## How a packet could make bumps grow

A child on a swing gains height by moving twice per swing. In the same way an oscillating pressure can feed vibrations.
It feeds two of them at once if their frequencies add up to its own. Then both grow together, and even the smallest bump
becomes large.

The packet swings between two frequencies, ω₁ and ω₂, so that its pressure oscillates with 2ω₁, ω₁ + ω₂ and 2ω₂. On the
15 spaces this is 2.43 to 3.27. BAM's antipodal rule excludes the slowest changes, those in which the two necks move
against each other. The slowest bump that it allows has k = 1 and a frequency between 1.994 and 2.000. So every pair
needs 3.99 or more.

At second order in the packet, frequencies of about 5 to 6.6 come in, and there are pairs that fit. This effect is
weaker by another factor of the packet's pressure. The simple theory cannot exclude it, and so I followed the changes on
the full moving space. On K5 it does play a role, but a small one within the registered time.

## The registered test

| | Prediction | Result |
|---|---|---|
| P1 | At rest nothing grows that the rule allows | **Failed**, one change on K1 |
| P2 | The slowest bump has a frequency from 1.99 to 2.00. Twice this is more than 0.5 above the packet | Passed: 1.994 to 1.999, and 0.72 to 1.11 above |
| **P3** | **With the moving packet inside, the factor stays below 1.2 and the partner part below 0.2** | **Passed: 1.056 and 0.103 at most** |
| P4 | Without the rule the necks fall towards each other at 1.0 to 1.3 times b | Passed: 1.106 to 1.179 times b |

| | Gate | Limit | Result |
|---|---|---:|---:|
| G1 | The spaces are at rest with their packets | 10⁻⁷ | 7·10⁻¹⁰ |
| G2 | Growth by hand has the rate of the simple theory, as a share of q | 0.1 | 0.027 |
| G3 | The conserved product stays | 0.05 | 0.010 |
| G4 | Two ways agree: factor, partner part | 0.03, 0.02 | 0.003, 0.003 |

**The control.** I shook the circle of A by hand with twice the frequency of the slowest bump. The bumps grew with the
rate 0.0088727, and the simple theory gives 0.0088728. At the distance q from this frequency the two rates are 0.0077
and 0.0077. At 3q almost nothing was left, 0.0002. K5, with another bump and shaken in another way, gives 0.014033 and
0.014034. So the calculation finds this kind of growth where it exists.

**All 15 spaces.** The table holds the largest values from all ten kinds of changes. "New" means that I had followed no
bumps there before the test.

|  | New? | Factor | Partner part | Factor and partner part, at most | Slowest bump | Two of them need | The packet offers | Kinds with something to follow |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| old | no | 1.003 | 0.007 | 1.009 | 1.998 | 4.00 | 3.18 | 6 of 10 |
| A | **yes** | 1.008 | 0.014 | 1.022 | 1.998 | 4.00 | 3.18 | 6 of 10 |
| B | **yes** | 1.046 | 0.103 | 1.149 | 1.997 | 3.99 | 3.18 | 6 of 10 |
| C | no | 1.042 | 0.061 | 1.103 | 1.997 | 3.99 | 3.18 | 10 of 10 |
| D | **yes** | 1.013 | 0.028 | 1.040 | 1.998 | 4.00 | 3.18 | 6 of 10 |
| F | no | 1.016 | 0.022 | 1.037 | 1.999 | 4.00 | 3.12 | 6 of 10 |
| K1 | no | 1.006 | 0.007 | 1.013 | 1.999 | 4.00 | 3.09 | 6 of 10 |
| K2 | **yes** | 1.008 | 0.015 | 1.022 | 1.999 | 4.00 | 3.10 | 6 of 10 |
| K3 | **yes** | 1.025 | 0.049 | 1.074 | 1.998 | 4.00 | 3.15 | 6 of 10 |
| K4 | **yes** | 1.018 | 0.051 | 1.065 | 1.997 | 3.99 | 3.16 | 10 of 10 |
| K5 | **yes** | 1.056 | 0.095 | 1.137 | 1.996 | 3.99 | 3.20 | 9 of 10 |
| R1 | no | 1.022 | 0.023 | 1.022 | 1.996 | 3.99 | 3.26 | 10 of 10 |
| R2 | **yes** | 1.010 | 0.022 | 1.032 | 1.999 | 4.00 | 3.13 | 6 of 10 |
| R3 | no | 1.053 | 0.060 | 1.065 | 1.996 | 3.99 | 3.27 | 10 of 10 |
| L2 lighter | **yes** | 1.021 | 0.036 | 1.055 | 1.994 | 3.99 | 2.88 | 10 of 10 |

## The prediction that failed

On K1 at rest one change grew with the rate 42. It has two waves around the circle and no bumps. P1 allowed no growth
faster than 0.001, so P1 failed, and the verdict stays.

A growth of the space has the same rate on every grid that is fine enough. This one has not. With 8 more points the rate
is 70, and with 22 instead of 24 functions the change is not there.

I knew that such changes exist, and the time steps damp them. But they usually have frequencies above 15, and my rule
only looked below 5.2. This one has almost the frequency zero. I had not looked at this kind on K1 beforehand.

*Exploratory.* I calculated four spaces at rest on three grids: K1, K2, A and R3. Below the frequency 15 no growing
change is on all three. K2 has a similar false change with the rate 23. My probe only counts changes with a positive
frequency, and this one lies just below zero. So it was luck that P1 did not fail there as well.

13 faster changes, with frequencies from 28 to 59, do have nearly the same rate on all three grids. They are false too.
The equations have a damping that is made to act only on false changes. With eight times this damping their rates fall
by 58 to 99%.

|  | Kind | Frequency | Registered grid | 8 more points | 22 functions | 8 times the damping |
|---|---|---:|---:|---:|---:|---:|
| K1 | k1 2J1 m0 odd | 28.0 | 0.137 | 0.137 | 0.164 | 0.008 |
| K1 | k2 2J2 m0 even | 58.9 | 0.259 | 0.259 | 0.222 | 0.044 |
| K1 | k4 2J4 m0 even | 31.4 | 0.256 | 0.256 | 0.259 | 0.012 |
| K1 | k2 2J2 m1 odd | 42.0 | 0.193 | 0.192 | 0.196 | 0.003 |
| K2 | k2 2J2 m0 even | 28.8 | 0.175 | 0.175 | 0.257 | 0.009 |
| K2 | k3 2J3 m0 odd | 32.6 | 0.246 | 0.246 | 0.143 | 0.012 |
| A | k2 2J2 m0 even | 40.6 | 0.109 | 0.109 | 0.069 | 0.014 |
| A | k1 2J1 m1 odd | 45.1 | 0.059 | 0.058 | 0.061 | 0.008 |
| R3 | k2 2J2 m0 even | 32.2 | 0.100 | 0.100 | 0.067 | 0.003 |
| R3 | k1 2J1 m1 even | 39.8 | 0.057 | 0.056 | 0.047 | 0.023 |
| R3 | k4 2J4 m0 even | 35.7 | 0.031 | 0.031 | 0.019 | 0.003 |
| R3 | k4 2J4 m0 even | 43.7 | 0.071 | 0.070 | 0.066 | 0.005 |
| R3 | k2 2J2 m1 odd | 42.7 | 0.156 | 0.155 | 0.168 | 0.003 |

## A mistake in the factor

The protocol says that the factor is the largest one by which any sum of the vibrations grows. The code did not do this
for changes without waves around the circle. It started with positive frequencies only. A real change has both signs,
and the two parts can add up.

The true factor is at most the sum of the registered factor and the partner part. The largest sum is 1.149, on B. So P3
holds with the correct measure too.

## The slow rise that is harmless

*Exploratory.* In the registered run the partner part of the bumps with k = 1 rises slowly on most spaces. No other kind
does this. So I followed four of the spaces with the largest values for longer.

The reason is the uniform turn of the field n. It costs nothing on any round space, so a small push lets it drift on,
and it becomes larger and larger. My units belong to the space at rest. While the space moves, the turn looks a little
like slow vibrations in these units. The turn is an exact solution, so I can calculate this picture and take it out.

|  | Followed for | Partner part | Without the turn | Full factor | Without the turn |
|---|---:|---:|---:|---:|---:|
| B | 300 T | 0.172 | 0.021 | 1.259 | 1.019 |
| K5 | 300 T | 0.130 | 0.102 | 1.189 | 1.105 |
| C | 200 T | 0.139 | 0.012 | 1.206 | 1.011 |
| K4 | 300 T | 0.113 | 0.007 | 1.176 | 1.006 |
| K5 again | 200 T | 0.169 | 0.072 | 1.297 | 1.072 |

On B, C and K4 almost nothing is left, and it does not rise. So this is a mistake of reading and not a growth. "K5
again" is K5 on a finer grid, with smaller steps and another gauge. C has smaller steps too. With the registered steps
its round motion needed too many iterations after 175 T.

## The slow growth on K5

*Exploratory.* On K5 most of the partner part stays. It comes from one vibration that grows with itself. In both
calculations it rises steadily, by 0.03 in 100 T.

Its frequency is 3.1404 at rest and 3.1436 on the moving space. To grow with itself it needs a push with twice this
value, 6.2873. The round motion of the space contains the frequency 6.2876, and this is also known from the round motion
alone. It is the sum of ω₁ + ω₂ (3.0194), 2ω₂ (3.1956) and one slow swing of the whole space (0.0727). The phase of the
growing part follows the push to about 0.6 radians over 200 T, as it must be for a growth of this kind.

So the push is of second order in the packet, and the gap does not exclude it. The growth is very slow. At this rate the
changes would be twice as large after more than 2000 T. I do not know if it goes that far. The two frequencies differ by
0.0002 to 0.0004, depending on how I read them. If this difference stays, the growth ends at a partner part between
about 0.1 and 0.2. It reached 0.1 after 300 T and was not yet slower.

So the protection by the gap is a matter of time. How common such slow growth is on the other spaces is open.

## What was checked

- **The equations.** Every change of coordinates and potentials solves them. So does the difference between two runs of
  the full round equations. An older program for the empty spaces gives the same vibrations and the same falling rate.
- **The time steps.** A uniform turn of the field n solves the equations exactly on every moving round space. It showed
  that an earlier version made a false growth by a factor of 2.6 on C. The present method is of sixth order.
- **Two ways.** On A, K1, K5 and R2 other numbers of points and functions, other steps, another gauge and another
  damping gave the same factors within 0.003. This covers 25 exchange times, not 100.

## What this means for BAM

The large packets of [loaded_space.md](loaded_space.md) did not depend on a perfectly round space, as far as small
changes and 100 exchange times show. The antipodal rule matters twice. It excludes the fall of the two necks, which
would destroy the space in any case. And it keeps those bumps that are left too fast for the packet.

The gap also says where to look for trouble. It closes for a packet with faster waves, or for a second packet. At second
order it is not there, as K5 shows. And it says nothing about large bumps.

| Question | Answer | Status |
|---|---|---|
| Do small bumps grow with the packet inside? | No, on 15 spaces for 100 T | **Registered, passed** |
| Do they grow later? | Not on B and K4 for 300 T and on C for 200 T. Very slowly on K5 | Exploratory, k = 1 only |
| Does anything grow at rest? | Only false changes of the calculation | **Registered, failed**. Explained in an exploratory run |
| What protects the space? | A gap of 0.72 or more between what the packet offers and what two bumps need | Registered, with a control by hand |
| Waves around the circle | Followed on 5 spaces completely and on K5 in part, for 25 T | **Open** on the other nine |
| Large bumps | Not addressed | **Open** |
| A record, discrete events, probabilities, ħ | Not addressed | **Not addressed** |

## Next test

- **Can something deflect a collapse before light is trapped?** BAM's own fields and a moving inner sphere, before any
  trapped region forms. This is the other open lead from the runs on collapse.
- **How common is slow growth?** The frequencies of the round motion and of the bumps on the moving space should tell
  beforehand which spaces have a pair that fits. This can be registered and tested.
- **Large bumps.** A second-order calculation, or a full simulation with one bump of each kind.
- **A light wave in all six dimensions.** So far light could not go around the extra circle.
