# When does a closed space survive a wave packet inside it?

30 December 2026. Protocols: [first](loaded_space_prereg.md), [second](loaded_space_second_prereg.md) ·
[module](../geometrodynamics/waves/loaded_space.py) · probes:
[first test](../experiments/closure_ledger/loaded_space_probe.py),
[second test](../experiments/closure_ledger/loaded_space_vibrations_probe.py),
[longer runs](../experiments/closure_ledger/loaded_space_long_probe.py),
[action in the packet](../experiments/closure_ledger/loaded_space_action_probe.py),
[more exploratory runs](../experiments/closure_ledger/loaded_space_limits_probe.py) · tests:
[1](../tests/test_loaded_space.py), [2](../tests/test_loaded_space_probe.py)

**Result.** A closed space can survive a wave packet inside it for at least 100 exchange times if two conditions hold.
Its two magnetic fluxes have to be set for this packet, and its own fast vibrations must not take too much of the
packet's action. I did not know the second condition at first, so my first registered test failed. One of its seven
spaces ran away. From this failure I derived a rule with two numbers, which follow from the space at rest. I registered
it for 13 new cases, and there all four gates and all four predictions passed.

**What was tested.** A space *survives* if the logarithm of its circle at the equator changes by less than 0.2 for 100
exchange times. Otherwise it *runs away*. The protocols and the names in the code say "stays" and "lost" for this, or
that a space "keeps" its packet. It is a statement about the space. How much action the packet itself still has is a
different question, and I only measured it [afterwards](#how-much-the-packet-keeps).

- **Nine of the 13 spaces survived both packets, and four ran away** after 10 to 19 exchange times. The rule had said
  which ones. One case of each kind is a control with another mass of the wave.
- **Without a strong resonance the packet also keeps most of its action.** *Exploratory:* in these 12 cases of the two
  tests its two swings always had at least 85% of it together.
- **With a strong resonance it does not.** Three of the nine cases have one. They survive because they tolerate more.
  *Exploratory:* their packets went down to 47, 60 and 11% of the action. It came back later, to at least 99%, and
  went away again. At 100 exchange times they had 74, 63 and 17%.
- **The packets are large.** They have the action 0.023 to 0.201 b³, where b is the radius of a neck. On
  the space of the earlier tests it is 0.057 b³, and there 0.00005 b³ was the largest one that had stayed for so long.
  That is about 1100 times as much. The other spaces have other sizes of b. I did not look for the largest packet, here
  or there.
- **Most spaces survive longer, but not all.** *Exploratory:* 15 cases survived both packets in the two tests. After 300
  exchange times 14 of them still did, and one had run away after 178 and 201. A second one, which I followed for
  longer, ran away after 388 and more than 430. There the two slow swings of the space [amplify each
  other](#what-happens-later). The rule does not cover this.
- **Nothing new is added.** All couplings stay the same, and the fluxes change by 2% at most. With unchanged
  fluxes the space runs away within one exchange time.

*Not shown.* I set the fluxes by hand for each packet, and nothing here chooses them. With a packet inside I only
followed round motion. *Added later:* small bumps and waves [stay within the limits of a later
test](loaded_shapes.md) for 100 exchange times, but on one space a pair of them grows very slowly. The packet is there
from the start. Nothing is caught, and
nothing stays in the detector. There are no records, discrete events, probabilities or ħ.

![Left: on space E one vibration takes about half of the packet's action within five exchange times. Right: spaces that
survive their packets and spaces that run away, by what the vibrations can take and by what the space
tolerates.](loaded_space.svg)

*Left:* the first test's space E, exploratory. *Right:* all cases. A space runs away if its vibrations can take
much and it tolerates little, at the lower right. The gray band lies between the known cases that survived both packets
and those that did not. The case with a tolerance of 104% is not shown. It survived both packets.

## Why it did not work before

The total energy of a closed space is zero. This is one of Einstein's equations. So something has to balance the energy
of the packet. In the [earlier tests](vortex_packet.md) this was a swing of the whole space. A space at rest has two
slow swings, in which the sphere and the circle change their size, and the slower one has negative energy. To balance
0.057 b³ on the space of those tests, this swing would have to change the circle by a factor of 1.7. The space
does not survive this. Smaller swings do not end well either. The other slow swing has positive energy, so both can grow
together, and nothing has to pay for it. Such a pair can run away although every small change only swings. This is known
from [Cherry's oscillators](https://web2.ph.utexas.edu/~morrison/94PLA_morrison.pdf).

Now the two magnetic fields that hold the space pay for the packet. The three-form pays 52% and the Maxwell field
the rest. Then nothing has to swing.

## How it works

**At rest with the packet.** I average the stress of the packet over its fast oscillation. For each action J₀
Einstein's equations then give the two fluxes at which the space is at rest. This way of thinking is old.
[Wheeler (1955)](https://doi.org/10.1103/PhysRev.97.511) described bodies made of light that their own gravity holds
together, and Brill and Hartle made the average a method for gravitational waves
([a later check of it](https://arxiv.org/abs/gr-qc/9610074)). Here the fluxes and the closed space hold the packet, and
it swings between two fields.

**Only packets in a range.** At fixed fluxes the space with its packet has two slow swings again. Both only swing if J₀
lies between J_min and J_max. Below J_min one of them grows, and above J_max both do.

**What the space tolerates, t.** With the same two fluxes there is a second state at rest, with a larger circle and a
slightly larger action J₁. It is the rim of the hollow in which the space lies. A packet with more than J₁ can push the
space over this rim. t is (J₁ − J₀)/J₀, and it is only 0.2 to 6.4% in the two tests.

**What the vibrations can take, x.** The pressure of the packet also oscillates, with the frequencies 2ω₁, ω₁ + ω₂ and
2ω₂. Here ω₁ and ω₂ are the frequencies of the packet's two swings. The closed space has fast vibrations of its own, in
which it stays round. If one of them lies close to these frequencies, the packet drives it, and it takes action from the
packet. From the calculation at rest I estimate how much all vibrations can take together. This is x, as a share of the
packet's action. Close to a resonance the estimate is larger than 1, and then it only says that there is a resonance.

**The rule.** S is x/t, or 1/t if x is larger than 1. A small S means that the space survives, and a large S means
that it runs away. The idea was that a packet that has lost too much action no longer fits its fluxes. It is
[not quite so simple](#where-the-limit-comes-from), because the vibration has a pressure too.

**A start without a push.** At the start all of the action is in the wave, up to 0.3%. For one action close to J₀ the
space then needs no slow velocity. I call this packet matched.

## The first test failed

The [first protocol](loaded_space_prereg.md) knew the range and the tolerance, but not the vibrations. It predicted that
seven spaces survive their packet. "Old" is the space of the earlier tests. No packet had been followed on the other
six. Bold numbers are failures.

|  | Limit | Old | A | B | C | D | E | F |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| Action J₀, in b³ |  | 0.057 | 0.080 | 0.199 | 0.144 | 0.106 | 0.135 | 0.127 |
| Tolerance t |  | 0.96% | 0.87% | 0.29% | 0.79% | 1.46% | 0.17% | 2.63% |
| **P1.** Largest change of the circle | at most 5% | 0.2% | 0.3% | 1.7% | 1.0% | 0.5% | **ran away after 8.6, 8.7 T** | 1.6% |
| — full detector, at least | 0.9 | 0.979 | 0.979 | 0.949 | 0.966 | 0.975 | – | **0.886** |
| — empty detector, at most | 0.1 | 0.005 | 0.003 | 0.005 | 0.005 | 0.003 | – | 0.008 |
| — action in the packet, least within 100 T, *exploratory* |  | 0.97 | 0.95 | 0.90 | 0.94 | 0.95 | – | 0.85 |
| — action in the packet, at 100 T, *exploratory* |  | 0.97 | 0.98 | 0.99 | 1.00 | 0.95 | – | 0.89 |
| **P2.** Fluxes for 1.1 J_max, ran away after | 100 T | **survived** | **survived** | 19.5 T | 19.9 T | 46.9 T | 6.3 T | **survived** |
| — for J_min/2, ran away after | 100 T | – | – | 29.7 T | 51.3 T | – | 16.0 T | – |
| — unchanged fluxes, ran away after | 1 T | 0.78, 0.64 T | 0.70, 0.59 T | – | – | 0.64, 0.54 T | – | 0.67, 0.56 T |
| **P3.** Too much by 1.5 (J₁ − J₀), ran away after | 1.5 slow periods | 7.5, 5.8 T | 7.3, 5.9 T | 7.2, 8.3 T | 5.5, 7.0 T | 5.8, 5.3 T | 6.5, 8.3 T | 4.9, 4.9 T |
| — too much or too little by 0.25 (J₁ − J₀), largest change of the circle | survives | 6.2% | 5.8% | 7.1% | 7.1% | 7.3% | **ran away after 8.0 to 8.9 T** | 11.4% |
| **P4.** Rate of the round change that grows without a packet | only B, C, E | – | none | 0.0136 | 0.0089 | none | 0.0225 | none |
| **P5.** Opposite samples in a row, if the metric pays | at least 5 | – | 16 | 16 | 16 | 16 | 18 | – |
| — if the magnetic field pays | less than 5 | – | 0 | 1 | 1 | 1 | 0 | – |

**The verdict** is `UNRESOLVED_GATE_FAILURE`, because two of the six gates did not hold. Four of the five predictions
failed as well.

- **G3 and G4, the numerical checks,** failed in four runs that belong to P2 and P3. On A and F the packets with the
  fluxes for 1.1 J_max stayed, but at the end the two grids differed by 0.010 in the circle, and 0.002 was allowed. On F
  one run with too much action ended after 3.7 and 4.9 T on the two grids, and in another one the energy constraint was
  only good to 3·10⁻⁵ instead of 10⁻⁵. The matched packets passed both checks on all seven spaces.
- **P1.** Space E ran away with both packets, and on F the detector only got 0.886 of the action.
- **P2.** I expected that a space runs away with every packet above J_max. But on Old, A and F the two slow swings only
  grew until the circle had changed by 3 to 5%. So J_max is no sharp limit. The other parts of P2 held.
- **P3** failed only on E, which survives no packet.
- **P4.** Without a packet the expected round change grows on B, C and E, and nothing else that BAM's rule allows. But I
  had also predicted how many slow changes there are, and on D and E the scan found two more. They only change the
  potential of the three-form and no field, so they mean nothing. A comment in the code of the
  [last test](vortex_shapes.md) says that it leaves such changes in. I had overlooked this.
- **P5** passed. If the metric pays for a small packet from outside, the two signs of its electric field move the neck
  in opposite directions. If the magnetic field pays, they do not. An [earlier test](incoming_neck.md) had shown this
  on the space of the earlier tests only.

## Why space E ran away

*Exploratory, after the result.* One vibration of E has the frequency 3.0265, and ω₁ + ω₂ is 3.0464. The left
side of the figure follows the action in the full motion. After two exchange times this one vibration has taken
12% of the packet's action, and after five 51%. What the packet loses and what the vibration gets agree
within 5% until then. E tolerates only 0.17%, and after 8.6 T the circle has changed by 20%.

A vibration that is driven with ω₁ + ω₂ takes one unit from each of the two swings for each unit of its own. The figure
counts these two units.

Such resonances between the frequencies of a closed space are known from elsewhere. In
[anti-de Sitter space](https://arxiv.org/abs/1104.3702) they make small waves unstable.

## The second test

The [second protocol](loaded_space_second_prereg.md) has 13 cases on which no packet had been followed. K1 to K5 have no
strong resonance. R1 to R3 have one, but they tolerate 2.8 to 6.4%. L1 to L3 have one and tolerate less than 0.7%. The
two controls have the space of K5 and L2 and another mass of the wave. By this the first one gets a resonance, and the
second one loses its own.

|  | S | x | t | Prediction | What happened | Circle, at most | Full detector, at least | (1 − full)/x | Action in the packet, least | — at 100 T |
|---|---:|---:|---:|---|---|---:|---:|---:|---:|---:|
| K1 | 0.3 | 0.0049 | 1.43% | survives | survived | 0.1% | 0.988 | 2.33 and 2.07 | 0.99 | 1.00 |
| K2 | 1.1 | 0.0153 | 1.39% | survives | survived | 0.2% | 0.980 | 1.24 and 1.06 | 0.98 | 1.00 |
| K3 | 3.8 | 0.0609 | 1.59% | survives | survived | 1.1% | 0.943 | 0.93 and 0.82 | 0.91 | 0.94 |
| K4 | 0.4 | 0.0182 | 4.71% | survives | survived | 0.3% | 0.984 | 0.86 and 0.83 | 0.97 | 0.97 |
| K5 | 18 | 0.0819 | 0.45% | survives | survived | 2.1% | 0.944 | 0.68 and 0.67 | 0.90 | 0.93 |
| R1 | 16 | 6.17 | 6.38% | survives, less in the detector | survived | 0.9% | 0.483 | – | 0.47 | 0.74 |
| R2 | 26 | 1.49 | 3.91% | survives, less in the detector | survived | 1.1% | 0.570 | – | 0.60 | 0.63 |
| R3 | 36 | 3.73 | 2.77% | survives, less in the detector | survived | 3.6% | 0.120 | – | 0.11 | 0.17 |
| L1 | 161 | 0.57 | 0.36% | runs away | ran away after 19.1 and 18.4 T | – | – | – | – | – |
| L2 | 265 | 165 | 0.38% | runs away | ran away after 9.8 and 9.7 T | – | – | – | – | – |
| L3 | 153 | 1.80 | 0.65% | runs away | ran away after 16.7 and 16.5 T | – | – | – | – | – |
| K5, heavier wave | 221 | 33 | 0.45% | runs away | ran away after 10.7 and 10.6 T | – | – | – | – | – |
| L2, lighter wave | 3.4 | 0.0128 | 0.38% | survives | survived | 0.4% | 0.993 | 0.50 and 0.51 | 0.98 | 0.99 |

"Full detector" is the action in the detector divided by J₀, the action of the packet at rest, which does not change.
For each stretch of 2.2 T I take its largest value, and the table has the smallest of these. The largest value of all is
1.02. It can be larger than 1, because the space moves a little and J₀ belongs to the space at rest.

- **P1 and P2, the rule,** hold for both packets in all ten cases.
- **P3** decides against a simpler rule, in which a space with a strong resonance always runs away. R1 to R3 have one
  and survive for 100 T. This does not say that their packets keep their action, see
  [below](#how-much-the-packet-keeps).
- **P4.** The detector misses about what the vibrations can take, 0.5 to 1.2 times x. K1 is outside of this because its
  x is so small, and something else takes about 0.01.
- **The controls.** The space of K5 runs away with a wave that is 2% heavier, and that of L2 survives one that is 13%
  lighter. So the space and the wave decide together. For each mass I also tuned the detector and set the packet and the
  fluxes again. So these controls change the resonance, but not only one parameter. In BAM the mass is 1.5, because the
  wave couples conformally. So these two are no models of BAM.

**Gates.** All passed.

- **G1.** The equation that is not used holds within 4·10⁻¹⁰. The limit was 10⁻⁷.
- **G2.** The probe finds the numbers of the protocol. The range differs by 0.00005 b³ at most, t by 0.02% and x by
  0.03%.
- **G3.** Where a space survives, the two grids differ by 3·10⁻⁵ in the circle and by 6·10⁻⁴ in the detector's part, and
  0.002 and 0.01 were allowed. Where it runs away, the two times agree within 0.1%.
- **G4.** The energy constraint holds within 6·10⁻⁷/b². The limit was 10⁻⁵/b².

**The verdict** is `THE_VIBRATIONS_OF_THE_SPACE_DECIDE_WHETHER_IT_KEEPS_ITS_PACKET`. "Keeps" has the meaning of the
protocol here: the space survives.

**A change after the run.** A review found that the code that gives the verdict did not notice if packets were missing
from the record. Now both tests give no verdict if a packet, a grid or a number is missing, or if a run that survived
ended too early. A run that survived must end exactly at its last time, and its circle must have stayed below the limit.
The review also found that the mass of the detector could belong to the wrong wave, if the spaces were asked for in
another order. No archived run was affected. The records of both tests are complete, and with the corrected code they
get the same scores. I also ran the second test again with it. All numbers agree with the archived run exactly.

## How much the packet keeps

*Exploratory, after a review.* I followed all 20 cases again and read the action of the packet's two swings at every
time step, in units of J₀, the action of the packet at rest. The two tables above have the least value within 100 T and
the one at the end, from the worse of the two packets. The two swings are those of the space at rest with the packet, so
their sum can also be a little larger than 1. On the 15 spaces that survived, the two grids agree within 0.0013.

- **Without a strong resonance** the least value is 0.85, on F, and at least 0.90 on the other 11. The vibration that
  the packet drives most has nearly all of what is missing, except on K3, where it has about half. In the second test
  the detector gets at least 94% of J₀ in each exchange, and then it is empty up to 0.6%.
- **R1, R2 and R3** go down to 0.47, 0.60 and 0.11. After that the packet gets at least 0.99 again.
  On R3 this takes about 38 T for each round, and at 100 T the packet just has little.
- **Most of this action seems to go to one vibration and back,** the one that the packet drives most. When the mean of
  the packet over one T is least, this vibration has 0.55, 0.39 and 1.06 times J₀, counted as for E. Together with the
  packet this is 1.02, 1.01 and 1.17. So R1 and R2 are balanced within 2%, but on R3 there is about 17% too much, and
  still 12% at 100 T. The estimate of the vibration has only the lowest order, with the shape and the frequency at rest.
  So it supports an exchange, but on R3 it cannot say how much of the missing action the vibration has. And the excess
  does not show that action is created.
- **The detector still gets nearly all that the packet has.** On R3 it gets at least 99% of the packet's
  remaining action in every stretch of 2.2 T. But I measure the detector in units of J₀, and there it gets down to
  12%.
- **A space can also run away while its packet has most of its action.** On L1 it always had at least 0.7, and
  0.92 at the end. Far from rest these numbers are only rough.

So the rule says which spaces survive. To say that a packet stays, the action has to be tested as well. The registered
tests did this only indirectly, by the detector. And the detector is also empty if a vibration has the action, so an
empty detector does not show that the wave has it back.

## Where the limit comes from

*Exploratory, after the second test.* I had read the limit of S off the known cases. It lay between 56 and 91. A simple
argument gives about the same without any fit.

At rest a vibration gains just the energy that the packet loses, so the total stays zero and nothing happens. But the
rim has a larger circle. On the way there the frequency of the vibration rises more than that of the packet's two swings
that drive it, by 1 to 5% in 42 of the 43 cases. Only this difference can carry the space over the rim. It suffices if x
times this rise is larger than t. I call the ratio of the two the lift. For a rise of 2% the lift is 1 if S is 50.

| Lift | Cases | Survived both packets | Survived one | Survived none |
|---|---:|---:|---:|---:|
| below 1 | 27 | 27 | 0 | 0 |
| 1.14 and 1.15 | 2 | 2 | 0 | 0 |
| 1.73 | 1 | 0 | 1 | 0 |
| 2.0 and more | 13 | 0 | 0 | 13 |

So a lift below 1 excludes that a space runs away in this way, and all 27 cases with less than 1 survived 100 T.
The argument assumes that one vibration takes everything, and it uses the estimate x. So it is no proof.

## What happens later

*Exploratory.* I followed all 15 cases that had survived both packets in the two tests three times as long. Here I only
looked at the space, and not at the action in the packet.

- **After 300 T 14 of them had still survived both,** among them all nine of the second test.
- **Space F ran away** after 178 and 201 T. The two grids agree on this.
- **On space D both slow swings of the space grew** to 3 to 4 times their size within 300 T. So I followed D for 600 T.
  With one packet it ran away after 388 T on both grids. With the other one it did so as well, but after 436 and 504 T
  on the two grids, and after 522 and 539 T on two finer ones, which are not archived. The swings bring the space close
  to the rim more than once, and tiny differences decide when it goes over it.
- **On K5 the slower swing grew as well** with one of the two packets, to 2.4 times its largest size in the
  first 100 T. Then it shrank again. On the other 12 cases it grew by 13% at most.

On D and F the two slow swings amplify each other. The slower one has negative energy and the faster one positive
energy, so nothing has to pay for this. It is easiest if their frequencies have the ratio 2:1.

- **On D this ratio is 1.985.** With a packet of 0.085 or 0.120 instead of 0.106 b³ it is 2.17 or 1.87. Then the
  slower swing grew by 5% at most within 300 T. K1, K2 and K4 are close to 2:1 as well, with 1.95 to 2.05. But
  they are not as close as D, and their swings are smaller.
- **On F it is only 1.87.** But there a vibration is close to a resonance. It takes up to 12% of the action and gives it
  back, about every 14 T. This probably pushes the slow swings. If the wave is 1 to 3% lighter or 1% heavier, the
  resonance is further away. Then F survived both packets for 300 T, and the slower swing grew by 12% at most.

So the rule says which spaces survive for 100 T. After that the two slow swings count as well, and I have no number for
this yet.

## More exploratory runs

- **Other splits.** The packets of the tests give half of their action to each of their two swings. The same two fluxes
  hold a space at rest with every other split that I tried as well. On Old the action is then between 0.054 and 0.060
  b³. On all seven spaces the action differs by up to 8%, but the energy of the packet only by 0.2%, and the circle by
  3%.
- **The slow pair of P4.** An equation of its own for the potential of the three-form gives the same values, λ = −ω² =
  −0.01576 on D and −0.03407 on E. The other four spaces have such a pair too. Its two values lie so close together that
  rounding pulls them apart, and there the scan drops them. On D this depends on the computer. The scan found the pair
  on eight of ten setups there, and on E on all ten.

## Limits

- **Only round motion with a packet inside.** Bumps and waves have vibrations of their own, and the packet could drive
  these as well.
- **Time.** 100 T are 7 to 12 periods of the slower swing. The rule was tested for this time only, and two of the 15
  spaces that had survived ran away later. I followed only one case for more than 300 T.
- **Only the space was tested.** The registered endpoint is the circle. That most packets also keep their action is
  exploratory, and with a strong resonance they do not.
- **A gap in the rule.** The second test has no case with S between 37 and 150. The known cases say that the limit lies
  between 56 and 91, and there a space may survive one packet and not another.
- **x is an estimate** of the lowest order, for vibrations that are quiet at the start.
- **The fit.** The fluxes have to fit the packet within the tolerance t.
- **Supplied.** The fields, their masses and their strengths are supplied, as in the [earlier tests](vortex_shapes.md).

## What this means

| | Before | Here |
|---|---|---|
| A packet that a space survives for 100 T | 0.00005 b³ (exploratory) | **0.057 b³ on the same space, up to 0.201 b³ on others** |
| Action that the packet always keeps in this time | Not measured | **At least 85% without a strong resonance, down to 11% with one** (exploratory) |
| What balances its energy | A swing of the whole space | **The two magnetic fields, from the start** |
| The two fluxes | Set for the empty space | Set for the packet, **by hand** |
| Which spaces survive it for 100 T | Not known | **A rule with two numbers, tested on new cases** |
| Which of them survive it for 300 T | Not tested | **14 of 15 cases** (exploratory) |
| Action in the detector | The wave takes it back | **The wave takes it back** |
| Shape of the space with the packet | Not tested | **Not tested** |
| A record, discrete events, probabilities, ħ | Not addressed | **Not addressed** |

So a space and its packet belong together, but not one to one. The total energy has to be zero, and this is one of
Einstein's equations. It does not fix the packet's energy, because the space changes a little with the packet and
balances the rest. For the same two fluxes I found a space at rest for every split between the two swings. Along this
family the energy of the packet differs by 0.05 to 0.21%, depending on the space. That is a narrow range and not a
single value. I did not look for other families.

If something allowed only certain fluxes, as quantum theory does with fluxes in whole numbers, this freedom would still
be there. Nothing here shows that, and the model has no ħ.

## Next test

- **Does the packet keep its action, and not only the space its size?** This needs a registered test with two separate
  criteria, one for the space and one for the action in the two swings of the packet. It should also have cases in the
  gap, with S between 37 and 150. And it should record the packet, the vibration and their sum over the same times,
  while the action goes away and comes back.
- **Does the space keep its shape with the packet inside?** A round packet cannot push a single bump. But its pressure
  oscillates, and two bumps or waves together could take energy from it, even where none of them grows in the empty
  space. The two numbers x and t may again say when this matters. *Added later:* [that test](loaded_shapes.md)
  found no growth beyond its limits in 100 exchange times, and the reason is a gap between two frequencies.
- **What decides after 100 T?** How close the two slow swings are to the ratio 2:1, and how large they are, should give
  a third number. It should again follow from the space at rest.
- **What sets the fluxes?** Here I do. They cannot change by themselves in this model, so a space that is made with
  other fluxes does not hold this packet.
- **Can something read the detector** before the wave takes the action back?

## Reproduce

```bash
OPENBLAS_NUM_THREADS=1 python -m experiments.closure_ledger.loaded_space_probe
```

```bash
OPENBLAS_NUM_THREADS=1 python -m experiments.closure_ledger.loaded_space_vibrations_probe
```

```bash
OPENBLAS_NUM_THREADS=1 python -m experiments.closure_ledger.loaded_space_long_probe
```

```bash
OPENBLAS_NUM_THREADS=1 python -m experiments.closure_ledger.loaded_space_action_probe
```

```bash
OPENBLAS_NUM_THREADS=1 python -m experiments.closure_ledger.loaded_space_limits_probe
```

```bash
python -m experiments.closure_ledger.plot_loaded_space
```

```bash
python -m pytest -q tests/test_loaded_space.py tests/test_loaded_space_probe.py
```

On four cores the probes take about 15, 12, 22, 30 and 25 minutes. The first one ends with the exit code 1, because its
test failed. The reported runs are `20261230T080604Z_loaded_space_probe`,
`20261230T090643Z_loaded_space_vibrations_probe`, `20261230T095856Z_loaded_space_long_probe`,
`20261230T194212Z_loaded_space_action_probe` and `20261230T105803Z_loaded_space_limits_probe`.