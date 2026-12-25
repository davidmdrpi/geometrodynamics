# Protocol: a neck made of geometry alone

25 December 2026, before any packet was run on the three necks below. Modules: [neck at
rest](../geometrodynamics/bulk/smooth_neck.py), [shapes](../geometrodynamics/bulk/neck_shapes.py),
[exchange](../geometrodynamics/waves/flux_exchange.py). [Probe](../experiments/closure_ledger/smooth_neck_probe.py),
tests [1](../tests/test_smooth_neck.py), [2](../tests/test_neck_shapes.py) and [3](../tests/test_flux_exchange.py).

## Question

In [neck_support.md](neck_support.md) a brane of negative tension holds the mirror neck, and two beams of charge
connect the waves with the detector. I had put in both by hand. Does the exchange also work on a neck without a brane,
without beams and without charges?

## The neck

Space has an extra circle. At the neck this circle shrinks to a point, in the same way as circles around the centre of
a plane do. So space ends there without an edge, and from outside the neck is a mirror. [Topological
stars](https://arxiv.org/abs/2011.08851) are made like this in one dimension less.

- **What holds it open.** A three-form H has the flux q through every sphere S³. The larger q²/b⁴, the firmer the
  hold. b is the radius of the neck.
- **Its matter.** Besides the flux there are a cosmological constant, a shell of dust, and strings that are wound on
  the circle in the volume. All of them have positive energy.
- **The price.** The circle is as large as the neck. In the volume its radius is 1.3 to 1.8 b.
- **The closed space.** Beyond the equator of the volume lies a second, equal half with a neck of its own. In all runs
  both halves do the same.

**BAM's map.** Ω is the place on the sphere, and s the distance from the neck. Half a turn around the circle together
with Ω → −Ω leaves no point where it is. So every point can be the same as its image, and space is still smooth. Count
s as negative for the places that are half a turn further. Then (s, Ω) and (−s, −Ω) are the same point, as BAM
demands. This version allows only shapes with even k + m. Here k is the degree on the sphere, and m is the number of
waves around the circle. Whatever is the same all over sphere and circle does not notice the difference. So P1 to P5
are the same for both versions of the neck, and P6 covers both.

## The model

- **Gravity.** From the neck to the mouth Einstein's equations in six dimensions are solved exactly, for everything
  that is the same all over the S³ and the circle. The mouth is where clocks begin to run as fast as in the volume.
- **Waves.** A scalar φ. Its lowest waves that are even about the equator have the frequencies 3/2, 7/2, 11/2 of BAM's
  rule, within 1.7%.
- **Detector.** A massive vector field, which is a two-form in six dimensions. Its electric flux Π through the spheres
  can swing. Gravity binds the slowest swing to the neck, and this swing is the detector.
- **Coupling.** The neck's own flux couples the two. The energy density of the electric field is (Π − gφ)²/(2R⁶),
  where R is the radius of the sphere and g is proportional to the flux. The strength is that of the axion in type IIB
  theory, a = √2.
- **No outside agent.** Nothing in the equations depends on time.
- **Held fixed.** The volume outside the mouth does not move, and the packet's weight out there is left out.

## Fixed beforehand

I chose b and q²/b⁴. The mass m of the vector is then tuned so that the two slowest swings of waves and detector
together share the detector equally, for a neck that does not move. T is half a beat between these two. Then the
detector should be fullest.

| | b | q²/b⁴ | mouth | circle | m | T, in round trips | calculated share at T |
|---|---:|---:|---:|---:|---:|---:|---:|
| A | 0.065 | 0.44 | 0.262 | 0.084 | 2.0363 | 10.6 | 0.996, 1.003 |
| B | 0.09 | 0.58 | 0.330 | 0.132 | 2.2779 | 6.7 | 0.992, 1.006 |
| C | 0.14 | 0.72 | 0.433 | 0.248 | 2.6677 | 3.7 | 0.974, 1.016 |

The packet is the lowest wave alone, with the action J. The detector and the radius are at rest at the start. J counts
one neck, that is one half of the closed space. In neck_support.md it counted the whole loop. So the largest packet
there, 0.3 b³, is 0.15 b³ in the measure used here. Shares are actions over J. The static part of the waves that Π
drags along counts as part of the detector. A share can exceed 1 by a few percent, because only the energy is
conserved exactly.

**What I have already seen.** I ran packets of 0.01 to 30 b³ on six other necks, with (b, q²/b⁴) = (0.07, 0.42),
(0.08, 0.50), (0.10, 0.55), (0.12, 0.50), (0.12, 0.60) and (0.15, 0.70). I also ran the whole probe on the first,
third and sixth of them. The last column below shows the result, and all predictions passed there. For P6 I had also
looked at other fluxes from 0.36 to 0.8. So this test asks whether the result carries over to other sizes and fluxes
in the same range. On A, B and C I calculated what the table shows, but ran no packet. For the tests I have already
counted four of the 50 cases of P6 on A and on C. None grows. Neck A is the riskiest. A packet of b³ has about twice
the energy that is needed to open it.

In an earlier version of the model the detector had a restoring force that I had put in by hand. This violated one of
Einstein's equations, so I replaced it by the mass of the vector.

## Gates

- **G1.** The static neck and the moving one are calculated in different ways. At rest the two lapses must agree
  within 10⁻⁸, and so must the radius.
- **G2.** On neck A, for J = b³ and phase 0, each of these changes the detector's share at T by less than 0.005: steps
  of at most 0.01; a finer mesh with polynomials of higher degree; twice the modes on the finer mesh.
- **G3.** In all runs with J = b³, four of Einstein's equations hold within 1%. They are calculated from the metric
  alone, at five moments around each of T/4, T/2, 3T/4 and T. The error is the root mean square from the neck to the
  mouth and over these times, relative to that of the largest term.
- **G4.** In every run of P1 to P3 the total energy changes by less than 10⁻⁶ wJ, with w the detector's frequency.
- **G5.** The count of shapes sees what is there. For q²/b⁴ = 0.28 and 0.33333, which is too little flux, it finds
  exactly one growing shape for k = m = 0. Changes of the coordinates can grow too, but mean nothing. The count has to
  find each of them exactly twice, before it takes them out.

## Predictions

Every packet runs with the phases 0 and π/2. If a neck opens to 2 b before the time 2T, the predictions about that run
have failed. G3 then leaves this run out, and in G2 the finer runs have to open as well.

| | Prediction for A, B and C | On three other necks |
|---|---|---|
| P1 | J = 0.01 b³: at T the detector holds at least 0.95 | 0.976 to 1.020 |
| P2 | J = 0.3 b³: at least 0.9. J = b³: at least 0.8 | 0.969 to 1.022; 0.844 to 0.976 |
| P3 | J = 0.01 b³: at 2T the detector holds at most 0.05, and the waves at least 0.9 | 0.0025; 0.990 |
| P4 | With a mass that is 10% too large, and J = 0.01 b³, the detector holds at T what is calculated for a neck that does not move, within 0.02, and at most 0.8 | off by 0.0021; 0.716 |
| P5 | In all runs of P1 to P3 the radius stays within 5% of b up to 2T | −3.3% to +1.6% |
| P6 | The empty neck has no growing shape for k = 0 to 9 and m = 0 to 4, at each of the three fluxes and on both grids | none |

P1, P2 and P6 answer the question. P3 and P4 test the explanation, a resonance between one wave and the detector. For
P4 the calculation gives 0.001 and 0.000 on A, 0.263 and 0.240 on B, and 0.593 and 0.760 on C.

P6 is linear theory for all components of the metric and of the three-form together. The neck stands alone in flat
space. It counts the modes that go as e^(σt/b) with σ above 0.001 and an oscillation up to 1.2 (k + m + 2). A slower
mode grows by at most a factor 1.7 during the longest exchange, which is 526 b on neck A. The scalar and the vector
cannot grow in this approximation, because their energy is a sum of squares.

## What a success would not show

- **That these fields exist.** The scalar, the vector and its mass are supplied. Only the strength of their coupling
  is taken from a known theory. That theory also has a dilaton, which this flux would push. It is left out.
- **That the volume holds.** By itself its matter would not stay at rest, and the size of the circle there is held
  too.
- **BAM's rule for whole packets.** One wave is enough for this exchange. In BAM's version, waves of odd degree have
  to change their sign around half the circle. Their lowest frequency is then about 5 to 12 instead of 5/2.
- **A passage.** Nothing gets through a mirror neck.
- **That bumps stay small under a large packet.** P1 to P5 keep everything the same all over sphere and circle.
- **A lasting record.** The exchange runs backwards after T, as P3 says.
