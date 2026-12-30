# Can the neck keep the action?

25 December 2026. [Protocol](kept_action_prereg.md) · [module](../geometrodynamics/waves/free_volume.py) · probes:
[registered](../experiments/closure_ledger/kept_action_probe.py), exploratory:
[1](../experiments/closure_ledger/kept_action_limits_probe.py),
[2](../experiments/closure_ledger/kept_action_start_probe.py) · tests: [1](../tests/test_free_volume.py),
[2](../tests/test_kept_action_probe.py)

**Result.** Yes, for a while, if the volume is free to change its size, grows, and is balanced when it is empty. In
the [last test](smooth_neck.md) the volume was held at rest, and the wave took all of the action back. Now most of the
action stays on the neck, and no outside agent is needed. All four gates and all eight registered predictions passed.

How much stays depends on how the packet starts. These are the least shares, rounded down, of a packet of 0.1 b³ on
the necks A, B and C, while the volume grows from 1.8 to 2 times its first size:

| Start | Kept | In the detector alone |
|---|---:|---:|
| **Registered:** a common swing of wave and detector that is mostly the wave | 0.996, 0.997, 0.994 | 0.982, 0.974, 0.941 |
| *Exploratory:* the wave alone, with an empty detector | 0.972, 0.944, 0.874 | 0.942, 0.880, 0.737 |

"Kept" is the action of the common swing that is mostly the detector. In the registered start the detector alone
already has 1 to 12% of the action. Of a packet ten times larger at least 89 to 94% is kept from the registered start,
and 82 to 94% from the wave alone.

- **The packet itself moves the volume.** With a packet in it a balanced volume cannot be at rest. This follows from
  Einstein's equations. They allow growth and shrinking, and I choose growth. Then the wave's frequency falls with the
  size, and that of the detector stays. So the two agree only once. In this one pass the detector takes the action,
  and afterwards the wave cannot take it back.
- **The neck's own breathing does not keep it.** This second swing takes over most of the energy. But the wave has a
  fifth of the action back in less than one exchange time. In exploratory runs with other necks and packets it took at
  most 5.1. This does not rule out other swings.
- **The vector's mass no longer needs fine tuning.** In the last test a mass that was 10% too large stopped the
  transfer on the smallest neck. Now 10% in either direction still leaves at least 96% of 0.3 b³ on the neck from the
  registered start, and at least 77% from the wave alone (exploratory). With a lower mass wave and detector overlap
  less at the start, and the start matters less.
- **One number decides,** the slowness of the pass. For small packets with the registered start the share that is kept
  follows the formula of Landau and Zener within 0.027.
- **It is not for good.** If the volume falls back to its first size, the wave gets 97 to 99% back. If it grows on,
  the next wave takes the action when the volume is about 2.8 times as large as at the start. Until then the neck
  holds more than half of 0.3 b³ for 21 to 29 exchange times, and so does the detector alone.
- **The price is a fine balance.** The empty volume has to stay at rest by itself at every size, with an accuracy of a
  few parts in a million on the smallest neck. I assume this. Exploratory runs need less. If the volume is balanced at
  one size only, the neck still keeps at least 70 to 94% of a small packet from the wave alone, with a mass 10% below
  the tuned one. But then the mass matters again.
- **A lead.** A known field has just the energy that the volume needs. It is unstable, but BAM's antipodal quotient
  would exclude the only shapes that grow ([below](#what-could-balance-the-volume)). Gravity and the necks are missing
  in this calculation. And the field cannot replace the dust around the necks.

*Not shown.* The balance of the empty volume, the size of the circle and the direction of growth are assumed. I also
assume that both halves of the closed space do the same, and that the cosmological constant in the hole ends at its
shell. The scalar, the massive vector and their coupling are supplied, as before. The motion is reversible. An action
that stays on the neck is not yet a record, and there are no discrete events, probabilities or ħ.

## How it works

The size a of the volume is a new variable. The strings and the cosmological constant of the last test would balance
the volume at a = 1 only, and it would leave this size much too fast. So I replace them by matter with the energy
density (1 + s) 6/(κa²). For s = 0 an empty volume is at rest at every size. With the energy E of waves and detector
in it, Einstein's constraint for one neck is

```text
E = (4/κ) a² (v² − s),      v = da/dt
```

- **What does not change.** The hole with its flux and its cosmological constant, the shell of dust around it, and the
  size of the circle. When the volume's matter moves away, it leaves a gap without energy around the shell.
- **Speed.** For s = 0 the volume moves with v = √(κE)/2a. At the start this is 0.2 to 1.7% of the speed of light. The
  constraint does not say in which direction. I choose growth. If the volume shrank from a = 1, the two frequencies
  would move apart.
- **Start.** The packet is the common swing that is mostly the first wave. At a = 1 it already contains a part of the
  detector. So the detector alone starts with 2, 5 and 12% of the action for the phase 0, and with up to 24% for the
  larger mass of P4.
- **Waves.** BAM's frequencies 3/2, 7/2, 11/2 hold at every size within 2%, divided by a. The first wave starts at
  1.5, above the detector's 1.21 to 1.27. The two agree at a = 1.24, 1.22 and 1.19.
- **The pass.** Let 2g be the least distance between the two common frequencies, and c the rate at which the single
  ones part, per size. The slowness is Γ = 2πg²/(cv), and the share 1 − e^(−Γ) should stay on the neck. Large packets
  make the volume faster, so Γ falls as 1/√J.
- **Energy.** The energy of the wave falls with its frequency, as that of light does in a growing universe. This ends
  when the action is on the neck. While a goes from 1 to 2, waves and detector lose 20 to 24% of their energy to the
  volume. The constraint holds within 4·10⁻⁵ wJ.

"Kept" is the action of the common swing that is mostly the detector at the present size. It would stay constant if
the volume stopped growing. When the next wave comes, this is another swing than before. So I also give the action of
the detector alone. The shares of the waves are those of common swings too.

**What the second swing shows.** The neck's breathing does not keep the action on D and E, in runs of 14 T. That is
all that these runs show. If a closed system stays within bounds for a whole range of starts, [Poincaré's
theorem](https://en.wikipedia.org/wiki/Poincar%C3%A9_recurrence_theorem) says that almost every one of them comes back
near to where it began. It does not say when, and this can take very long. So another swing might hold the action for
longer. The protocol claims more than this, and that was too much. And the theorem does not cover a volume that can
grow without bound.

## The test

| | Limit | A | B | C |
|---|---|---:|---:|---:|
| b and q²/b⁴, chosen | | 0.075, 0.50 | 0.105, 0.64 | 0.16, 0.66 |
| Size a at which the two frequencies agree | | 1.238 | 1.222 | 1.190 |
| Exchange time T there, in round trips | | 13.6 | 8.4 | 5.0 |
| **P2.** J = 0.1 b³: least share kept, phases 0 and π/2 | ≥ 0.98 | 0.997, 0.997 | 0.998, 0.998 | 0.996, 0.995 |
| — least share of the detector alone | ≥ 0.9 | 0.983, 0.983 | 0.975, 0.975 | 0.942, 0.941 |
| — volume held: detector after T | ≥ 0.95 | 0.996 | 0.991 | 0.984 |
| — volume held: detector after 2T | ≤ 0.05 | 0.000 | 0.001 | 0.006 |
| **P3.** J = b³: least share kept | ≥ 0.85 | 0.896, 0.896 | 0.944, 0.944 | 0.910, 0.910 |
| **P4.** Mass 10% smaller, larger: least share kept | ≥ 0.95 | 0.974, 0.975 | 0.989, 0.986 | 0.986, 0.962 |
| **P5.** Γ = 2: mean share, expected 0.865 | within 0.08 | 0.870 | 0.885 | 0.845 |
| — Γ = 1, expected 0.632 | within 0.08 | 0.648 | 0.614 | 0.609 |
| — Γ = 0.5, expected 0.393 | within 0.08 | 0.385 | 0.367 | 0.396 |
| **P6.** Volume turns: least share kept while a > 1.5 | ≥ 0.9 | 0.990 | 0.991 | 0.979 |
| — first wave, when a is 1 again | ≥ 0.9 | 0.986 | 0.986 | 0.973 |
| **P7.** Volume grows on: more than half is kept for | ≥ 15 T | 28.8 T | 26.2 T | 21.1 T |
| — kept at a = 3.5 | ≤ 0.1 | 0.001 | 0.000 | 0.000 |
| — second wave at a = 3.5 | ≥ 0.9 | 0.976 | 0.990 | 0.978 |
| **P8.** Radius of the neck | within 5% | −2.0 to +0.6% | −1.7 to +0.4% | −2.8 to +1.0% |

For P2 to P5 the share is judged while a goes from 1.8 to 2. J is the packet's action and counts one neck. P4, P6 and
P7 are for J = 0.3 b³.

**P1, the second swing.** On two wide necks the radius swings twice as fast as the detector. The volume is at rest,
and J = 0.1 b³.

| | Limit | D | E |
|---|---|---:|---:|
| b and q²/b⁴ | | 0.19, 0.3563 | 0.23, 0.3801 |
| Largest energy of the breathing, over wJ | ≥ 0.5 | 1.27, 0.76 | 1.13, 0.99 |
| Waves first below 20%, after | | 0.72, 0.76 T | 0.70, 0.75 T |
| Back above 20%, after another | ≤ 1.5 T | 0.82, 0.73 T | 0.69, 0.71 T |
| Back above 50%, after another | ≤ 12 T | 1.36, 1.09 T | 4.20, 4.49 T |

The energy of the breathing is that of a small oscillation. It can exceed 1, because the coupling between the swings
also has energy, and this can be negative.

**Gates.** All passed.

- **G1.** In a volume that is held at a = 1 the model moves as that of the last test, within 7·10⁻⁸. The limit was
  10⁻⁶.
- **G2.** On neck A a more accurate solver changes the mean share kept by less than 10⁻⁷, a finer mesh by 0.00005, and
  twice the modes by 0.0002. The limit was 0.005.
- **G3.** Four of Einstein's equations in the hole hold within 0.9%. The limit was 2%.
- **G4.** The constraint for the volume holds within 4·10⁻⁵ wJ. The limit was 10⁻⁴.

**Changed after the review.** The run that is reported here is the registered one. Its judge has become stricter. P7
now counts the longest time without a break, and no longer everything from the first to the last moment above a half.
In the exploratory runs nine of these times had been too long, and the report quoted none of them. G4 fails if one of
the residuals is not a finite number. If a passage ends before its last size, it has no shares, and there is no
verdict. The registered run passes the stricter code as well, and a new run of the changed probe gives exactly the
same numbers. It also shows that the detector alone has more than half of the action for 28.9, 26.4 and 21.3 T,
without a break. The runs from the wave alone with 0.1 and 1 b³ and with other masses are new.

The radius of P8 is read at the steps of the solver. Between them it goes at most 1.1·10⁻⁴ b further. I checked this
once for the twelve runs and did not archive it.

## Limits

*Exploratory*, except for packets of 0.1 and 1 b³.

**Size of the packet.** Least share kept while a goes from 1.8 to 2, for the phases 0 and π/2:

| J / b³ | 0.1 | 0.3 | 1 | 3 | 10 | 30 |
|---|---:|---:|---:|---:|---:|---:|
| A | 0.997, 0.997 | 0.977, 0.978 | 0.896, 0.896 | 0.772, 0.773 | 0.580, 0.573 | opens |
| B | 0.998, 0.998 | 0.991, 0.990 | 0.944, 0.944 | 0.849, 0.852 | 0.763, 0.764 | 0.312, 0.304 |
| C | 0.996, 0.995 | 0.982, 0.982 | 0.910, 0.910 | 0.642, 0.660 | 0.366, 0.260 | 0.086, 0.104 |

**The balance.** The weight of the neck and its shell is balanced by the matter that is missing there. What if a part
of it is not? Mean share kept for J = 0.1 b³:

| Part that is not balanced | none | 0.1% | 1% | 10% | all |
|---|---:|---:|---:|---:|---:|
| A | 0.998 | 0.979 | 0.765 | 0.346 | 0.131 |
| B | 0.999 | 0.998 | 0.920 | 0.486 | 0.222 |
| C | 0.998 | 0.997 | 0.978 | 0.653 | 0.370 |

On neck A 1% already costs a quarter of the action, and on neck C 10% costs a third. In terms of s, a packet of 0.1 b³
passes with Γ ≥ 4 on neck A only for s between −1.6·10⁻⁶ and 2.5·10⁻⁶. If s is lower, the volume turns before the two
frequencies agree.

**Balanced at one size only.** This is the more natural case. The necks have weight and draw the closed space
together. It can be at rest only if something pushes back. In the registered runs the cosmological constant in the
hole does this, and it ends at the shell. The protocol names this only in passing. Only so can the balance hold at
every size. A small cosmological constant Λ that is the same everywhere could push back instead. Then the balance
holds at a = 1 only, and away from there the empty volume has the speed √(Λ/6) (a − 1/a). For small necks and a circle
that keeps its size, Λ = ¾ (1 + 3q²/b⁴) b². In these runs I changed only the motion of the volume and left the hole as
it was. The packet is the first wave alone, with an empty detector. Least share kept while a goes from 1.8 to 2, for
the phases 0 and π/2:

| Mass over the tuned one | 0.8 | 0.9 | 0.95 |
|---|---:|---:|---:|
| A, J = 0.1 b³ | 0.493, 0.467 | 0.706, 0.709 | 0.977, 0.986 |
| B | 0.262, 0.307 | 0.948, 0.954 | 0.896, 0.928 |
| C | 0.656, 0.674 | 0.919, 0.961 | 0.751, 0.832 |
| A, J = b³ | 0.246, 0.271 | 0.822, 0.802 | 0.688, 0.697 |
| B | 0.599, 0.576 | 0.858, 0.853 | 0.674, 0.707 |
| C | 0.848, 0.802 | 0.805, 0.838 | 0.645, 0.729 |

- With a mass 10% below the tuned one the neck keeps at least 70 to 94% of 0.1 b³, and 80 to 85% of b³. The mass
  matters again.
- The volume grows faster and faster, so the next waves pass quickly and take only a part. With this mass the neck
  still has 52 to 65% of the 0.1 b³ at a = 6.
- The fit may be less fine. If the volume's matter has 3·10⁻⁵ more energy than it should, the neck keeps at least
  0.751, 0.930 and 0.931 of the 0.1 b³, with the same mass.
- But such a volume is at rest only until something disturbs it. Then its distance from a = 1 grows by a factor e in
  the time 12, 8 or 5, less than a third of one exchange time.

**The wave alone.** If the first wave starts alone, the detector is empty. But a part of this wave belongs to the
other common swing from the beginning: 2, 5 and 12% on A, B and C for the phase 0, and 1, 3 and 8% for π/2. A small
packet loses about this part. Least shares while a goes from 1.8 to 2, for the phases 0 and π/2:

| | J / b³ | A | B | C |
|---|---:|---:|---:|---:|
| Kept | 0.1 | 0.972, 0.982 | 0.945, 0.966 | 0.874, 0.924 |
| Kept | 0.3 | 0.992, 0.995 | 0.953, 0.970 | 0.849, 0.903 |
| Kept | 1 | 0.953, 0.947 | 0.821, 0.861 | 0.859, 0.901 |
| Detector alone | 0.1 | 0.942, 0.957 | 0.881, 0.912 | 0.737, 0.811 |
| Detector alone | 0.3 | 0.980, 0.983 | 0.899, 0.922 | 0.716, 0.786 |
| Detector alone | 1 | 0.925, 0.916 | 0.736, 0.780 | 0.759, 0.809 |

Of 0.3 b³ with the phase 0 the neck then holds more than half for 28.7, 26.3 and 21.7 T, and the second wave gets
0.991, 0.953 and 0.849.

**Another mass.** Least share kept for the phase 0, from the common swing and from the wave alone. The first two
columns are for 0.3 b³ and the others for b³:

| Mass over the tuned one | 0.72 | 0.88 | 0.6 | 0.7 | 0.95 |
|---|---:|---:|---:|---:|---:|
| A, common swing | 0.974 | 0.975 | 0.856 | 0.883 | 0.821 |
| B, common swing | 0.989 | 0.986 | 0.923 | 0.936 | 0.854 |
| C, common swing | 0.986 | 0.962 | 0.934 | 0.917 | 0.816 |
| A, wave alone | 0.938 | 0.863 | 0.881 | 0.886 | 0.733 |
| B, wave alone | 0.951 | 0.860 | 0.873 | 0.870 | 0.663 |
| C, wave alone | 0.921 | 0.771 | 0.892 | 0.866 | 0.538 |

Near the tuned mass the common swing already contains much of the detector. At 0.95 the detector alone starts with 22
to 40% of the action. So for the wave alone the mass has to be clearly lower.

**Another coupling.** With half the strength, 0.7 instead of √2, the least share kept of b³ is 0.520, 0.682 and 0.755.
With twice the strength, 2.8, it is 0.973, 0.966 and 0.908.

**The other direction.** If the volume shrinks from 2 to 1, the first wave starts below the detector. From a common
swing the neck then keeps at least 0.958, 0.985 and 0.987 of 0.3 b³. So the direction does not matter for the
transfer, only that the two pass each other once.

**Large packets later.** With J = b³ the neck holds more than half for 16.0, 14.5 and 11.7 T, and then the second wave
gets 0.851, 0.926 and 0.873. If the volume turns at 1.7, the first wave gets 0.950, 0.992 and 0.804 back.

**Another shape.** I also let every length outside the shell grow, with no gap. Then at least 0.936, 0.963 and 0.971
of b³ is kept, a little more than with the gap.

**Other necks with a second swing.** For b = 0.15 to 0.24 and packets of 0.03 to 1 b³ I followed the motion for 14 T.
The longest time that the wave stayed below a fifth was 5.1 T. Necks with b up to 0.18 open from 0.3 b³ on.

**Other radii.** For J = b³ the slowness goes from 1.3 to 3.9 when b goes from 0.04 to 0.2. So a smaller neck keeps
less of a packet of b³.

## What could balance the volume

A field n with five components and n² = 1 can be wound once around the volume, n(x) = x. Such
[fields](https://arxiv.org/abs/astro-ph/9601147) are known from models of a closed universe. For the volume without
necks I checked three things.

- **The energy fits.** The energy density falls as 1/a², and the pressure along the circle is just what keeps its
  size. If the strength of the field is right, κf² = 3, this is an exact solution of Einstein's equations. It is at
  rest at every size.
- **It is unstable.** In one dimension less this is [known](https://arxiv.org/abs/astro-ph/9702006): the field
  contracts towards one point. Here I find the same. There are five unstable shapes, one for each direction. They grow
  by a factor e in the time a/√2, which is much shorter than one exchange. Gravity is left out in this step.
- **BAM's antipodal quotient excludes exactly these shapes.** In [this version of the closed
  space](finite_mouth_bundle_transport.md) x and −x are the same point. Suppose that the field changes its sign there,
  n(−x) = −n(x). The wound field obeys this rule. The five unstable shapes do not, and no other shape is unstable.
  This needs the antipode of the whole space, which exchanges the two necks. BAM's map at one neck alone would leave
  one unstable shape.

The quotient would also make both halves of the closed space do the same, so I would not have to assume it. If the
scalar keeps its sign, the wave with 5/2 does not exist. That wave could otherwise take a part of the action near a =
2.

*This is a lead and not a result.* The necks and gravity are missing in the calculation of the shapes. With necks
something also has to push back, as said above. And the strength of the field has to fit: within a few parts in a
million for a balance at every size, and within a few parts in a hundred thousand for a balance at one size. Both are
for the smallest neck.

*Added later.* With gravity, two necks and a second flux, five changes with the symmetry of these shapes still grow,
but slowly. BAM's rule excludes them there as well ([second flux](second_flux.md)).

**It cannot replace the dust.** I had planned to hold a closed space with two necks at rest by this field, the flux
and one small cosmological constant, without any dust. The review showed that this cannot work, however strong they
are. Let ℓ be the distance from the neck, ρ the energy density and p the pressure along the circle. If both halves of
a static space of this kind are alike, the difference of Einstein's equations for time and for the circle gives

```text
κ ∫ N W R³ (ρ + p) dℓ = N(0) b³      from the neck to the equator
```

The right side is there because the circle closes smoothly at the neck. But ρ + p is zero for a cosmological constant,
for the flux through the sphere, and for a wound field that is the same all around the circle. In the model here the
dust of the shell supplies the whole integral. I checked this on the three necks here and on those of the last test,
within 2·10⁻¹¹.

## Checks of the model

- **The motion of the volume** agrees with Einstein's tensor, calculated numerically from the metric, for the
  constraint and for the acceleration.
- **The equations of motion** are the derivatives of the total energy, checked by finite differences for both shapes
  of the volume.
- **The frequencies** of the first three waves are 3/2, 7/2 and 11/2 over a within 2%, for a from 1 to 3.5.

**Left out:**

- What moves the edge of the gap, and bumps of the volume's matter. Of the volume only its size moves.
- What holds the size of the circle. If nothing did, I expect it to change about as much as the volume, and the
  detector's frequency with it.
- The pull of the neck in the gap. Clocks near the neck should run more slowly when the gap is wide. I estimate that
  this lowers the detector's frequency by 3 to 7% at a = 2.
- A true conformal coupling of the scalar. It would pull a little differently on the volume, by about 1% in my
  estimate.

## What this means

| Ingredient | Last test | Here |
|---|---|---|
| Action after the transfer | The wave takes it back after 2T | **Stays on the neck** for 21 to 29 T (0.3 b³), until the next wave comes |
| Outside agent | None | **None** |
| Vector's mass | Has to be tuned | **Has to be low enough.** 0.6, 0.7, 0.8 and 0.95 of the tuned one keep at least 81% of b³ from the common swing. From the wave alone it is 87, 86, 82 and 53% (exploratory) |
| Small packet | Wave alone, 0.01 b³: 97.4 to 101.6% in the detector at T | 0.1 b³: at least 99.4% kept from the common swing. From the wave alone 87 to 97%, and 73 to 94% in the detector alone (exploratory) |
| Large packet, b³ | Wave alone: 86.6 to 98.1% at T | At least 89 to 94% kept from the common swing. From the wave alone 82 to 94%, and 73 to 91% in the detector alone (exploratory) |
| Volume | Held at rest by assumption | **Moves freely.** Balanced by assumption when it is empty, at every size |
| Dust around the neck | Supplied | **Supplied** |
| Size of the circle | Held by assumption | **Held by assumption** |
| Scalar, vector and coupling | Supplied | **Supplied** |
| Reversible | Yes | **Yes.** If the volume falls back, the wave gets the action back |
| A record, discrete events, probabilities, ħ | Not addressed | **Not addressed** |

The volume plays the part of the environment. It is not an outside agent, because its motion follows from Einstein's
equations and from the packet's own energy.

## Next test

- **A closed space from one action.** It has to do without dust, strings and an edge. A second magnetic flux, through
  the surface that radius and circle form, could take the place of the dust. With its field B it has ρ + p = B². The
  review also names an exact solution to start from, a product of two spheres without the wound field. There the neck
  is as wide as the equator. Can this flux hold a closed space with a narrow neck, a wide equator and a circle of the
  right size, together with the first flux, the wound field and one small cosmological constant? And are the radius
  and the circle stable if the fluxes stay the same? BAM's antipodal quotient turns this surface over. So the flux has
  to change its sign there, as under charge conjugation, or the circle has to be turned over as well. This is the
  largest assumption now, and it should be tested before another transfer. *Added later:* [tested](second_flux.md).
  Such a space exists. On the three necks tested BAM's rule excludes all but one of the changes that grow, and the
  last one is mostly the size of the circle.
- **The circle.** What keeps its size, when the volume moves and a packet is on the neck? *Added later:* with a second
  flux nothing keeps it on the three necks tested. It keeps its size against small changes only in a [very narrow
  range](second_flux.md#a-narrow-range-where-nothing-grows) of the first flux. There its [two slow
  modes](two_flux_krein.md) have opposite energies. The packet remains to be tested. *Added later:* with a vortex on
  each neck, and with fluxes that are set for the packet, a space at rest [can survive it](loaded_space.md) for
  100 exchange times. There the wave takes the action back after every exchange.
- **A record.** Can something else read the action on the neck and leave it there?
- **The next wave.** In a large volume the waves lie close together, and the detector gives its action to them like an
  antenna. Is there a swing on the neck that cannot do this? With BAM's map waves of odd degree have to run around the
  circle, so their frequencies stay above 9.8, 6.0 and 3.9 on the three necks, at every size. A slower swing of odd
  degree would have no partner.

## Reproduce

```bash
OPENBLAS_NUM_THREADS=1 python -m experiments.closure_ledger.kept_action_probe
```

```bash
OPENBLAS_NUM_THREADS=1 python -m experiments.closure_ledger.kept_action_limits_probe
```

```bash
OPENBLAS_NUM_THREADS=1 python -m experiments.closure_ledger.kept_action_start_probe
```

```bash
python -m pytest -q tests/test_free_volume.py tests/test_kept_action_probe.py
```

On four cores the probes take about three, five and three minutes. The reported runs are:

- registered: `20261225T084906Z_kept_action_probe`, and the new run with the stricter code:
  `20261225T210048Z_kept_action_probe`
- exploratory: `20261225T212837Z_kept_action_limits_probe` and `20261225T212337Z_kept_action_start_probe`

The exploratory run `20261225T091719Z_kept_action_limits_probe` is from before the review. It has the same questions
with fewer runs from the wave alone.
