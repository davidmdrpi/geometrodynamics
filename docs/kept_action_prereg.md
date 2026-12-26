# Protocol: can the neck keep the action?

25 December 2026, before any packet was run on the five necks below.
[Module](../geometrodynamics/waves/free_volume.py), [probe](../experiments/closure_ledger/kept_action_probe.py),
[tests](../tests/test_free_volume.py).

## Question

In [smooth_neck.md](smooth_neck.md) a wave gives its action to the detector on the neck. In the second exchange it
takes everything back. Can the neck keep the action, without an outside agent? I test two ways.

- **A second swing on the neck** takes the action over from the detector. The neck has one, because its radius can
  swing. On wide necks this breathing can be tuned to twice the detector's frequency. Then the detector drives it in
  step.
- **The volume is free to change its size.** When it grows, the wave's frequency falls and that of the detector stays.
  So the two agree only once.

I expect that the first way fails. A closed system whose motion stays within bounds
[returns](https://en.wikipedia.org/wiki/Poincar%C3%A9_recurrence_theorem) as near to its start as one likes. A second
swing can only delay this, and one swing should not delay it for long. The second way is different, because the size
of the volume has no upper bound.

## The model

Neck, waves and detector are those of smooth_neck.md. The size a of the volume is a new variable. It is the radius of
the closed space, and all runs start with a = 1 unless I say otherwise.

I take the energy density of the volume's matter as (1 + s) 6/(κa²). A field that is wound once around the volume has
[this kind of energy](https://arxiv.org/abs/astro-ph/9601147). For s = 0 an empty volume is at rest at every size.
Einstein's constraint for one neck, that is for one half of the closed space, is

```text
E = (4/κ) a² (v² − s),      v = da/dt
```

E is the energy of waves, detector and moving neck. So a packet sets a volume in motion that is at rest without it.
The constraint gives the speed but not the direction. I choose growth.

- **What does not change.** The hole with its flux and its cosmological constant, and the shell of dust around it,
  stay as they are. So does the size of the circle. Clocks in the volume all run at the same rate.
- **The gap.** Between the shell and the matter that moves away there is a gap without energy. The mass inside its
  edge is the same at every size.
- **Waves.** Their mass term follows the size. So the even waves have BAM's frequencies 3/2, 7/2, 11/2 over a at every
  size, within 2%.
- **No outside agent.** Nothing in the equations depends on time. What the waves lose while the volume grows, the
  volume gains.

**Kept.** At each size, waves and detector have common swings. If the volume stopped at this size, the actions of
these swings would stay constant. "Kept" is the action of the common swing that is mostly the detector. "The detector
alone" has the action of the detector itself. All shares are over the packet's action J, and J counts one neck.

**What theory says.** Let 2g be the least distance between the frequencies of the two common swings, and c the rate at
which the two single frequencies part, per size. At the crossing the slowness is Γ = 2πg²/(cv). For two swings that
pass each other steadily, the share 1 − e^(−Γ) is kept ([Landau and
Zener](https://en.wikipedia.org/wiki/Landau%E2%80%93Zener_formula)). For s = 0 the speed comes from the packet itself,
and Γ falls as 1/√J.

## Fixed beforehand

I chose b and q²/b⁴. The vector's mass m is 0.8 times the one that the last test would have tuned. So the wave starts
above the detector's frequency.

| | b | q²/b⁴ | m | They agree at a = | T, in round trips | Γ for J = 0.1, 0.3 and 1 b³ | 1 − e^(−Γ) |
|---|---:|---:|---:|---:|---:|---:|---:|
| A | 0.075 | 0.50 | 1.7050 | 1.238 | 13.6 | 6.46, 3.73, 2.04 | 0.998, 0.976, 0.870 |
| B | 0.105 | 0.64 | 1.9296 | 1.222 | 8.4 | 8.95, 5.17, 2.83 | 1.000, 0.994, 0.941 |
| C | 0.16 | 0.66 | 2.0173 | 1.190 | 5.0 | 11.09, 6.40, 3.51 | 1.000, 0.998, 0.970 |

T = π/2g is the time of one exchange in a volume that is held at the size where the two agree. The packet is the
common swing that is mostly the first wave. At a = 1 it already contains 3, 6 and 15% of the detector. The radius is
at rest at the start.

For the first way I use two wider necks with the tuned mass, in a volume at rest: D with b = 0.19 and q²/b⁴ = 0.3563,
and E with b = 0.23 and q²/b⁴ = 0.3801. With these fluxes the slowest breathing is twice as fast as the detector,
within 0.03%. There T is the time of the exchange as in the last test, and the packet is the first wave alone.

**What I have already seen.** I ran the whole probe on the three necks of the last test, (b, q²/b⁴) = (0.065, 0.44),
(0.09, 0.58) and (0.14, 0.72), and for P1 on (0.18, 0.3520) and (0.22, 0.3738). The last column below shows the
results. All predictions passed there. After this I changed limits. Those of G1, P2, P3, P4, P6 and P7 became
stricter, and that of P5 became wider. The reason for P5: on A, B and C two coupled swings with a constant g miss 1 −
e^(−Γ) by up to 0.062, because the passage starts near the crossing. On the three necks I also ran packets of 0.01 to
30 b³, and a volume whose growth I had prescribed. That works too, but then the growth is an outside agent. For P1 I
had tried other wide necks. On A to E I calculated what stands above, but ran no packet.

## Gates

- **G1.** In a volume that is held at a = 1 the new model moves as that of the last test. For the tuned mass, J = b³
  and the time 2T of the last test, no variable differs by more than 10⁻⁶ of the largest one at the start.
- **G2.** On neck A, for J = b³ and phase 0, each of these changes the mean share kept by less than 0.005: a solver
  that is 100 times as accurate; a finer mesh with polynomials of higher degree; twice the modes on the finer mesh.
- **G3.** In all runs of P2 and P3 in a free volume four of Einstein's equations hold in the hole within 2%. They are
  calculated from the metric alone, at 40 times that are evenly spread over the run. The error is the root mean square
  from the neck to the mouth and over these times, relative to that of the largest term. The least accurate one
  compares two small flows of energy. It was off by 0.9% on the other necks, and its error falls slowly with more
  modes.
- **G4.** In all runs in a free volume, except those of G2, the constraint above holds within 10⁻⁴ wJ. Here w is the
  detector's frequency at a = 1.

## Predictions

P1, P2, P3 and P8 are for the phases 0 and π/2. The other runs have phase 0, and so has the control of P2. "Kept" is
judged at 161 times that are evenly spread from a = 1.8 to the end of the run at a = 2, unless I say otherwise.

| | Prediction | On the other necks |
|---|---|---|
| P1 | D and E, J = 0.1 b³, runs of 14 T: the breathing takes at least half of the energy wJ. After the waves have first fallen below 20% of J, they are back above 20% within 1.5 T, and above 50% within 12 T | 0.73 to 1.03; 0.67 to 0.80; 0.97 to 4.4 |
| P2 | J = 0.1 b³: at least 0.98 is kept at all these times, and the detector alone has at least 0.9 | at least 0.994; 0.951 |
| | Control: the volume is held where the two frequencies agree, with the wave alone and J = 0.01 b³. The detector has at least 0.95 after T, and at most 0.05 after 2T | at least 0.984; at most 0.011 |
| P3 | J = b³: at least 0.85 is kept at all these times | at least 0.871 |
| P4 | A mass that is 10% smaller or larger, J = 0.3 b³: at least 0.95 is kept at all these times | at least 0.959 |
| P5 | J = 0.01 b³, with s chosen so that Γ = 2, 1 and 0.5: the mean share kept is 1 − e^(−Γ) = 0.865, 0.632 and 0.393 within 0.08 | off by at most 0.035 |
| P6 | J = 0.3 b³ and s = −κwJ/(4 · 1.7²), so that the volume turns near a = 1.7 and falls back: at least 0.9 is kept while a > 1.5. When a is 1 again, the first wave has at least 0.9 | at least 0.983; 0.971 |
| P7 | J = 0.3 b³, up to a = 3.5: more than half is kept for at least 15 T. At the end at most 0.1 is kept, and the second wave has at least 0.9 | at least 23; at most 0.003; at least 0.961 |
| P8 | In all runs of P2 and P3 in a free volume the radius stays within 5% of b | −2.4% to +1.0% |

P1 to P4 and P8 answer the question. P5 and P6 test the explanation, and P7 the limit. The second wave has the
frequency 7/2 over a, and reaches that of the detector at a = 2.88, 2.84 and 2.75.

If a neck opens to 2 b, the predictions about that run have failed. So has G2, if it is a run on neck A with J = b³
and phase 0. G3 and G4 leave such a run out. If a gate fails, there is no verdict about the neck. If the gates hold
and one of the predictions fails, the verdict is that the prediction failed.

## What a success would not show

- **That an empty volume is balanced.** I assume this, for the volume together with its two necks and at every size.
  It is a strong assumption. A packet of 0.1 b³ is kept with Γ ≥ 4 only if s lies between −1.6·10⁻⁶ and 2.5·10⁻⁶ on A,
  between −4.5·10⁻⁶ and 1.8·10⁻⁵ on B, and between −1.7·10⁻⁵ and 1.2·10⁻⁴ on C. The weight of the neck and its shell
  has to be balanced by the matter that is missing there. Without this it alone would give speeds that are about 28,
  17 and 11 times too high for Γ = 4.
- **That the wound field is stable.** In one dimension less it is [known not to
  be](https://arxiv.org/abs/astro-ph/9702006). Here it only supplies the energy density, and I follow no bumps of it.
- **What moves the edge of the gap,** and what holds the size of the circle.
- **That both halves do the same.** I assume that too. Otherwise a wave with the frequency 5/2 over a would reach that
  of the detector near a = 2.
- **Why the volume grows** and does not shrink. I choose the direction.
- **That these fields exist.** Scalar, vector, its mass and their coupling are supplied, as in the last test. A scalar
  with a true conformal coupling would also pull a little differently on the volume, by about 1% in my estimate.
- **That the action is kept for good.** P7 says that it is not.
- **A measurement.** There are no discrete events, probabilities or ħ. An action that stays on the neck is not yet a
  record that something else has read.
