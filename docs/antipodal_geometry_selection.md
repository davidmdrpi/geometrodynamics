# Which spaces allow the antipodal rule?

23 December 2026. [Module](../geometrodynamics/waves/antipodal_geometry_selection.py) ·
[tests](../tests/test_antipodal_geometry_selection.py)

BAM's space is assumed to be a round S⁴. Recent machine-checked proofs say that a smooth space
can have the topology of S⁴ without being smoothly equivalent to it. Topology then does not fix
the space, and something else has to. This note asks how much the
[antipodal rule](antipodal_complex_structure.md) fixes.

**Results.**

1. If the exact rule holds on a closed space, its fundamental group is finite. **A space with
   a handle can never satisfy the exact rule.** This is true for every smooth metric.
2. If, in addition, light from one point cannot reach its antipode before half a period, the
   space is the standard smooth S⁴. If that holds at every point, it is the round S⁴.
3. On a closed space with Yamabe invariant Y ≤ 0, the conformal field of every static metric
   has a mode with ω² ≤ 0. If the space has no metric with scalar curvature R ≥ 0, that mode
   grows exponentially.

Results 1 and 2 do not use the exotic-sphere claims. Result 3 is a theorem about Y; applying
it to an exotic sphere needs a theorem that the sphere has Y ≤ 0, and those are recent and
unrefereed. Only the existence of exotic spheres has been machine-checked. This is a proof note,
not a registered experiment. It assumes the rule and asks what follows. It does not derive the
rule, and it is not evidence for BAM.

## Setting

M is a closed connected four-dimensional space with static 5D metric −N(x)²dt² + h. All
statements concern the **optical metric** g = h/N², whose geodesics are the light rays, not h.
In five dimensions the conformal coupling is 3/16. After the rescaling φ → N^{3/2}φ the modes
φ e^{−iωt} satisfy

$$L_g u=\omega^2u,\qquad L_g=-\Delta_g+\tfrac{3}{16}R_g .$$

The **exact rule** is: L_g > 0, and for some diffeomorphism P of M,

$$P^*e^{-i\pi\sqrt{L_g}}=i .$$

This is A = i of the earlier note, with time in units in which the half period is π.

## Results 1 and 2: the exact rule

**Refocusing.** The operator exp(−iπ√L_g) carries singularities along the geodesic flow for
time π (propagation of singularities). By the rule it equals a constant times composition with
P⁻¹, which carries them along P. So P is an isometry, and every unit-speed geodesic from p is
at P(p) at time π. The argument uses only the principal symbol, so the value of the coupling
does not matter here.

**Result 1.** Lift to the universal cover. The unit directions at p form a connected S³, so all
lifted geodesics from p̃ are at one point q̃ at time π. Two of them with different directions
arrive at q̃ with different velocities. Following one to q̃ and then the other gives a path
with a corner, which can be shortened, so no geodesic from p̃ is minimal beyond π. The cover
therefore has diameter at most π and is compact, and the fundamental group is finite. A handle,
orientable or not, contributes a factor ℤ. ∎

So no smooth metric on this handle can enforce the rule on the whole field. A selected set of
modes can still approximate it, and [the next section](#after-review-which-modes-can-still-keep-the-rule)
asks which.

**Result 2, one point.** Suppose d(p, P(p)) = π for one p. Then every geodesic from p is
minimal up to time π, and by the argument above none is minimal beyond. The cut locus of p is
the single point P(p). M is the union of a disc about p and a disc about P(p), so it is a
twisted sphere. Every orientation-preserving diffeomorphism of S³ extends over the four-disc
(Cerf), so M is diffeomorphic to the standard S⁴. ∎

**Result 2, every point.** If d(p, P(p)) = π for all p, the injectivity radius and the diameter
are both π. The Blaschke theorem for spheres (Berger, Kazdan and Weinstein in even dimensions)
gives the round metric of radius 1. ∎

**The first-arrival condition is needed.** On round RP⁴ only even l survive, and the rule holds
exactly with P = identity. Light returns to its starting point at time π, but the distance is
zero, not π. No claim is made here about simply connected spaces that satisfy the rule without
first arrival.

## After review: which modes can still keep the rule?

This section answers a [review](https://github.com/davidmdrpi/geometrodynamics/pull/421#pullrequestreview-6472768795),
which supplied the density argument. A
[second review](https://github.com/davidmdrpi/geometrodynamics/pull/420#pullrequestreview-6472996145)
corrected the counts for BAM's handle. The numbers are exploratory and were not registered.

**The phases are dense.** Let the closed space be smooth, with L_g > 0, infinite fundamental
group and an isometry P. Put A = P* exp(−iπ√L_g). It commutes with L_g.

1. A moves wave packets by the time-π geodesic flow combined with an isometry. No power of
   this map is the identity. Otherwise some multiple of π would refocus every direction and the
   proof of result 1 would make the group finite. So for every m some packet f has m
   successive images at different points of phase space.
2. For |z| = 1 take the sum of z⁻ʲAʲf over j = 0, …, m − 1. At high frequency its terms are
   nearly orthogonal, so its norm tends to √m. Applying A − z leaves two end terms of norm at
   most 2. The ratio is at most about 2/√m.
3. The same holds after any finite set of low modes is removed. So among modes above any
   frequency the phases come arbitrarily close to every z on the unit circle. ∎

There are therefore modes as close to `i` as desired at arbitrarily high frequency, and others as
close to −i. The norm of A − i on the whole field is 2.

**Density alone is not a mechanism.** S¹ × S³ is a smooth space with one handle and can be solved
exactly. For a circle of length 2π, counting multiplicity:

| Frequencies | Closest approach to `i` | Share of modes within 0.1 of `i` |
|---|---:|---:|
| 20 to 100 | 2.4 × 10⁻³ | 2.8% |
| 100 to 500 | 4.1 × 10⁻⁴ | 3.0% |
| 500 to 2000 | 1.0 × 10⁻⁴ | 3.1% |
| Uniformly random phases | | 3.2% |

Good modes appear at the rate expected by chance. Picking them out needs a physical filter.

**On BAM's handle angular momentum acts as a filter.** Its joins are only piecewise smooth, so the
theorem does not cover it, but its spectrum can be computed. A mode with S³ harmonic k and frequency
ω stands for (k + 1)² states. Its rays come no closer to the axis through the mouths than
sin χ = (k + 1)/ω, so with u = (k + 1)/(ω sin a) they reach the mouth when u < 1. This is a ray
estimate. The waves have no sharp edge there. All bands lie well above 1/b.

Share of **states** (weighted by (k + 1)²) within 0.1 of `i`:

| Population | a = 0.3, ω 40–80 | a = 0.3, ω 75–150 | a = 0.4, ω 40–80 |
|---|---:|---:|---:|
| all | 98.9% | 98.6% | 96.6% |
| u > 1: rays miss the mouth | 100% | 100% | 100% |
| u < 1: rays reach the mouth | **56.8%** | **47.2%** | **42.8%** |
| u < 0.8: deep entry only | 15.9% | 1.3% | 0.4% |

The same shares counting each radial mode of each harmonic **once**:

| Population | a = 0.3, ω 40–80 | a = 0.3, ω 75–150 | a = 0.4, ω 40–80 |
|---|---:|---:|---:|
| u < 1 | 180/700 = 25.7% | 514/2490 = 20.6% | 175/935 = 18.7% |
| u < 0.8 | 38/558 = 6.8% | 34/1992 = 1.7% | 9/747 = 1.2% |

Most states match because they miss the mouth. States that reach it make up a share close to sin³a,
and about half of those match too. The breakdown near 1/b in the
[earlier note](antipodal_complex_structure.md) describes modes that go deep into the mouth.

**Weight in the neck is a more direct test than u.** For each mode take the share of its field mass
norm that lies in the neck.

| Neck share above | a = 0.3, ω 40–80 | a = 0.3, ω 75–150 | a = 0.4, ω 40–80 |
|---|---:|---:|---:|
| 0.1, states within 0.1 of `i` | 33.9% | 24.9% | 25.1% |
| 0.1, modes counted once | 84/604 | 232/2208 | 91/851 |
| 0.2, modes counted once | 1/149 | 15/509 | 9/657 |

Matching modes with a sizeable neck share therefore exist. One found in review has a = 0.3, k = 7,
ω = 90.50440653 and u = 0.299. Its neck share is 28.1% and its defect 0.0138. The frequency was
confirmed by shooting.

**What this means for a throat detector.** The spherical flux detector of
[the launch test](neck_launch.md) couples only to modes with k = 0 that are odd across the neck.
None of those match: 0 of 20, 0 of 37 and 0 of 19 in the three bands. That is a negative result for
this channel in these bands. A detector that is not spherical is **open**. It could couple to
grazing modes that enter the neck and still match. Neck share alone does not fix that coupling, and
no such detector had been derived or tested when this was written. The
[gauge holonomy](holonomy_detector.md) has since been tried at k = 20: grazing waves return in phase,
but the charged background it needs radiates.

These counts replace an earlier version of this section. It compared different populations and
concluded wrongly that matching modes avoid the throat.

## Result 3: the sign of ω²

Write Q(u) = ∫(6|du|² + R_g u²) dV for the Yamabe form, with
Y(M,[g]) = inf Q(u)/‖u‖²_{L⁴} and Y(M) = sup over conformal classes.

**R_g < 0 somewhere is not enough.** Gradient energy can outweigh a local dip in R_g. The
Yamabe form uses the coupling 1/6, not 3/16, so the two must be compared:

$$\int\left(|du|^2+\tfrac{3}{16}R_gu^2\right)dV=\tfrac{3}{16}\,Q(u)-\tfrac18\int|du|^2dV .$$

The last term has the helpful sign because 6 × 3/16 = 9/8 > 1.

**Bound.** Let Y(M) ≤ 0. Take u₀ to be the Yamabe minimiser of [g]. Then
Q(u₀) = Y(M,[g])‖u₀‖²_{L⁴}, and ‖u₀‖²_{L²} ≤ V^{1/2}‖u₀‖²_{L⁴} for optical volume V. Hence

$$\omega_0^2\le\frac{3}{16}\,\frac{Y(M,[g])}{\sqrt V}\le\frac{3}{16}\,\frac{Y(M)}{\sqrt V}\le0 .$$

**When is it strict?** If Y(M) < 0 it is strict at once. If Y(M) = 0, equality needs u₀ constant
and R_g ≡ 0. A scalar-flat metric need not be flat, so "M is not flat" does not exclude this.
What does exclude it is the absence of any metric with R ≥ 0. Otherwise equality forces g to be
Ricci-flat, because a scalar-flat metric that is not Ricci-flat can be deformed to positive
scalar curvature.

If ω₀² < 0 the static field has no positive energy, no positive-frequency splitting and no
complex structure of the kind the rule supplies.

**Positive Y is necessary, not sufficient.** The same term that helps above works against
positivity. On the ordinary S⁴ with optical metric exp(2 cos kχ) times the round one:

| k | 0 | 4 | 6 | 8 | 10 |
|---|---:|---:|---:|---:|---:|
| ω₀² | 0.305 | 0.479 | −0.151 | −1.248 | −2.702 |

The k = 0 entry is the round sphere scaled by e: (9/4)e⁻².

## Checks

| Check | Result |
|---|---|
| Round S⁴ | ω₀² = 9/4 |
| Flat T⁴, Y = 0 | ω₀² = 0, the equality case |
| 40 random static metrics on T⁴ with varying N, 5D equation solved directly | ω₀² from −9.9 to −0.19, all negative |
| Curved h, flat optical metric | ω₀² = 0: the optical metric decides |
| Product of two hyperbolic surfaces, Y = −16π for genus 2 | ω₀² = −3/4, equal to the bound |

No metric on an exotic sphere was computed. The torus and the hyperbolic product stand in for a
space with Y ≤ 0.

## What this says about exotic spheres

| Claim used | Source | Status |
|---|---|---|
| An exotic S⁴ exists | [Lean code](https://github.com/manolesc/ExoticFourSphere) giving a space X_L, and a separate [OpenAI Lean proof](https://github.com/openai/math) with no shared code | **Machine-checked.** [A. Sutherland's report](https://math.mit.edu/~drew/exotic4sphere/) (8 December 2026) rebuilt both. Several kernels accept them from Lean's three standard axioms. We have not repeated the checks |
| X_L has no metric with R ≥ 0 | Corollary 26.2 of the manuscript in the same repository | Unrefereed. The report checks the existence theorem only and did not examine the manuscript. We found no Lean statement of the corollary |
| The same for X_L by a second treatment | [Akbulut, Akhmedov and Yıldız](https://arxiv.org/abs/2612.24357) | Does not assume Corollary 26.2, but is conditional on hypotheses (H1) to (H5) |
| Infinitely many smoothings with Y ≤ −8√2 π | [OpenAI preprint](https://raw.githubusercontent.com/openai/math/main/preprints/Polynomial-monopole-degrees-and-infinitely-many-exotic-four-spheres-December-4-2026/paper.pdf), Theorem 1.1 | Unrefereed; uses a companion paper. The checked Lean statements say that one exotic sphere exists. They do not give the bound on Y or infinitely many |

So the existence of an exotic S⁴ rests on machine-checked proofs, while the curvature statements
that result 3 needs do not yet.

If the curvature statements hold:

- On X_L every static metric has a growing mode. On the preprint's family the bound is explicit:
  ω₀² ≤ −(3√2/2)π/√V. At the volume of the unit S⁴ that is ω₀² ≤ −1.30.
- A momentarily static slice with energy density ρ ≥ 0 and Λ ≥ 0 has R = 16πG₅ρ + 2Λ ≥ 0, so
  neither space can be one. Expanding or contracting slices are not excluded.
- Result 3 says nothing about an exotic sphere with Y > 0. Whether one exists is not settled
  here. Such a space is excluded only by the exact rule with first arrival (result 2).

**The smooth 5D manifold does not decide it, but the metric does.** Smooth homotopy
four-spheres are h-cobordant to S⁴, so X × ℝ is diffeomorphic to S⁴ × ℝ
([Torres, Theorem 1](https://arxiv.org/abs/1407.2773)). One smooth five-manifold can therefore
carry two different globally hyperbolic metrics, one with slices X and one with slices S⁴. Within
any single globally hyperbolic spacetime all smooth spacelike Cauchy surfaces are diffeomorphic
([Bernal and Sánchez](https://arxiv.org/abs/gr-qc/0512095)), so one spacetime cannot be sliced
both ways. The choice of space is a choice of spacetime metric.

## Scope

- The rule selects the space only because it is imposed. Why nature would impose it is open.
- Everything here is a free field on a fixed static background. No discrete quantum, ħ or
  number-theoretic structure comes out.
- BAM's handle with N = 1 is allowed by result 3, since its scalar curvature is nowhere
  negative (a round exterior and a scalar-flat neck), but it satisfies the rule only approximately. How the smooth structure of a space with a handle
  affects low modes is open, and secondary to the
  [throat's radial inertia](https://github.com/davidmdrpi/geometrodynamics/pull/420).

## References for the classical steps

- Propagation of singularities: L. Hörmander, *The Analysis of Linear Partial Differential
  Operators IV*, chapter 29.
- J. Cerf, *Sur les difféomorphismes de la sphère de dimension trois (Γ₄ = 0)*, 1968.
- A. L. Besse, *Manifolds All of Whose Geodesics Are Closed*, 1978, chapter 5 and appendix D.
- J. M. Lee and T. H. Parker, *The Yamabe problem*, 1987.
- C. LeBrun, *Four-manifolds without Einstein metrics*, 1996, for Y of Kähler–Einstein surfaces.
