# Antipodal transport supplies the `i` of the bulk field

21 December 2026. [Protocol](antipodal_complex_structure_prereg.md) ·
[module](../geometrodynamics/waves/antipodal_complex_structure.py) ·
[tests](../tests/test_antipodal_complex_structure.py)

**Result.** Take a free conformally coupled scalar on the static 5D bulk R × S⁴. Evolve it
classically for half a period and read it at the antipode. That operation is exactly
the complex structure that quantum field theory uses to turn classical solutions into
one-particle states: it squares to −1, commutes with time evolution and gives a
positive norm. No frequency splitting is put in by hand. On BAM's finite handle the
error of each fixed low mode falls as the fourth power of the mouth size. At a given
mouth size the error grows with frequency and passes 0.1 at about 0.35/b to 0.48/b, where b
is the neck radius. The norm first turns negative near 1/b.

**This is not a derivation of QFT.** It addresses one step, where the complex
amplitudes and their norm come from. The size of ħ, the Born rule, detectors and
interacting many-particle states are not supplied. The list is [below](#what-is-still-missing).

## Why this step

The [QFT emergence audit](qft_emergence_audit.md) names the missing quantization map:
nothing in the classical theory says why histories carry complex amplitudes or what
their norm is. For a linear field that question has a precise form. The classical
solution space has a symplectic form Ω. It becomes a one-particle Hilbert space once a
real-linear map J is chosen with

- J² = −1, which supplies `i`;
- J commuting with time evolution;
- Ω(f, Jf) > 0, which supplies the norm.

A static system with positive frequencies has exactly one such J (the standard uniqueness
theorem of Segal, Weinless and Kay). Textbooks find it by splitting solutions into
positive and negative frequencies. The question here is whether BAM's antipodal identity
already contains it.

## The rule

On R × Sⁿ (radius 1) the conformal scalar has frequencies ω = l + (n−1)/2, and the
antipodal map P multiplies degree l by (−1)^l. Let U(π) be evolution by half a period and
A = P U(π). On every positive-frequency solution

$$A=(-1)^l e^{-i\pi(l+(n-1)/2)}=(-i)^{\,n-1}.$$

| Space | n | A | Complex structure? |
|---|---:|---:|---|
| S² | 2 | −i | yes, as −A |
| S³, the observed space | 3 | −1 | no. This is the known identity ψ(χ, π) = −ψ(π−χ, 0) |
| **S⁴, the BAM bulk** | **4** | **+i** | **yes, A itself** |
| S⁵ | 5 | +1 | no |

The repository's exact S³ identity and the bulk rule are the same formula in two
dimensions. The pattern has period four in n.

A finite-difference wave solver that is given no frequencies reproduces it: |A²f + f|/|f|
falls from 0.134 to 0.034 when the grid is doubled, which is second order.

**The antipode is needed for the norm.** Three versions on S⁴:

| Operation | squares to −1? | norm of l = 0 | norm of l = 1 |
|---|---|---:|---:|
| evolve π, read at the antipode | yes | +1.50 | +2.50 |
| evolve π, read in place | yes | +1.50 | **−2.50** |
| same, minimal coupling | no | 0.00 | 0.00 |

Evolution alone gives a negative norm to every odd mode. On BAM's antipodal quotient
only one parity survives, so there U(π) alone is ±J.

**The vacuum correlation is a classical response.** The two-point function W satisfies
W(t+π, −x) = i W(t, x). Its real part (the vacuum correlation) at one point is therefore
its imaginary part (the classical causal propagator, up to normalisation) at the antipodal
image. The map exchanges timelike and spacelike separation. The closed form agrees with
a harmonic sum to 2e-14.

**In four dimensions the endpoint is not enough.** On S³, J needs the field over the
whole half-period:

$$J\phi(x)=-\frac1{2\pi}\,\mathrm{PV}\!\!\int_{-\pi/2}^{\pi/2}\!\Big[\cot\tfrac t2\,\phi(t,x)+\tan\tfrac t2\,\phi(t,-x)\Big]dt .$$

It is still built from the field and its antipodal image. The one-step rule is special to
the bulk.

## One variance scale, if the full symmetry is imposed

J fixes the shape of the vacuum, not its size. A classical Gaussian ensemble that is only
stationary may give each mode its own mean action. The conformal wave equation has more
symmetry than time translation, and two parts of it are needed to link the modes:

- **A boost along one axis** links neighbouring degrees l, but it keeps the transverse S³
  harmonic k. Each k tower keeps its own scale. For zonal data (k = 0) this leaves one constant.
- **Spatial rotations, SO(5),** make all modes of one degree equivalent, which links the towers.

Free constants for the full field, cut at 12 degrees and 3 towers:

| Symmetry imposed | constants |
|---|---:|
| time translation, rotations about the axis | 33, one per (k, l) |
| + axial boost | 3, one per k |
| + SO(5), no boost | 12, one per l |
| + SO(5) and axial boost | **1** |

With both, every mode has the same **mean** action. This is Boyer's argument for the
Lorentz-invariant zero-point spectrum, carried to the closed universe.

The remaining constant is a common variance scale. The action of an individual oscillator
is still a continuous random variable, so nothing here is a discrete quantum of action.
The scale is not fixed, zero is allowed, and nothing forces the fluctuations to exist.

## The finite handle (registered test)

The rule needs the round sphere. BAM particles are handles, so the protocol inserted the
matched scalar-flat neck of `bulk/finite_mouth.py` between antipodal mouths of angle a,
with neck radius b = sin²a. The predictions and thresholds were committed before any handle
spectrum was computed (`f216179`). All three passed.

| Prediction | Threshold | Outcome |
|---|---|---|
| H1. Defect of fixed modes falls as a⁴ | exponents 3.7 to 4.3 | 3.92 to 4.11 for the seven lowest modes |
| H2. The norm first fails at ω_c = c/b | c varies by less than 2× | c = 1.007, 1.049, 1.065, 1.132 at a = 0.1, 0.15, 0.2, 0.3 |
| H3. In higher S³ harmonics the norm fails later | increasing in k | ω_c = 27.0, 46.0, 65.0, 82.0 for k = 0 to 3 at a = 0.2 |

Gates: the solver returns the sphere to 6e-13 when the cap is filled, changes by at most
3e-7 on refinement, and agrees with shooting to 6e-13.

A small handle is nearly invisible to long waves. At a = 0.04 the lowest mode misses `i`
by 2.3e-6.

**What H2 and H3 do not say.** They locate where the quadratic form Ω(f, Af) becomes
indefinite. That is not an accuracy limit for A as J. At a = 0.2 (k = 0, 1/b = 25.34):

| ω | Im z | defect \|z − i\| |
|---:|---:|---:|
| 25.05828 | +0.1821 | 1.2790 |
| 26.98009 | −0.0625 | 1.4578 |
| 28.48288 | +0.9986 | 0.0538 |

The defect is already of order one below 1/b, and a single mode above the first failure can
be close to `i` again. The useful band is set by the running maximum of the defect. This
table was added after review and was not a registered prediction. Entries are ωb at the
first k = 0 mode past each tolerance:

| a | defect > 0.1 | > 0.5 | > 1 |
|---:|---:|---:|---:|
| 0.1 | 0.35 | 0.65 | 0.85 |
| 0.15 | 0.39 | 0.66 | 0.87 |
| 0.2 | 0.45 | 0.68 | 0.91 |
| 0.3 | 0.48 | 0.81 | 0.97 |

**Changes after the first run.** The eigenproblem was inverted to reduce rounding error in
the smallest defects (about 10% at a = 0.04). The first archived G2 comparison did not
refine the exterior mesh in the H1 runs, because a growth limit overrode the refinement.
Refinement now bisects every element, and G2 is still 3.1e-7. The first run's verdict name
also overstated H2 and was replaced. No prediction, threshold or pass/fail result changed.

The handle has unit lapse and needs null-energy violation at the neck
(`null_energy_at_neck` in [`bulk/finite_mouth.py`](../geometrodynamics/bulk/finite_mouth.py)). It is a supplied geometry, not a solution with known matter.

## Limits found on the way

- **Gravitational waves do not obey the rule in a long-lived 5D universe.** With a perfect
  fluid, the rescaled tensor modes of a closed universe have the required spectrum only for
  radiation (p = ρ/4). That universe lasts 2π/3 of conformal time, less than the π
  the rule needs. In four dimensions the radiation universe lasts exactly π.
- **The background must last long enough.** In five dimensions the conformal lifetime is π for
  dust and for de Sitter, and unlimited for the static universe.
- **Interactions break it.** With the conformal self-interaction the defect grows as the 4/3
  power of the amplitude: 1.7e-4 at 10⁻³ and 3.7e-3 at 10⁻².
- **The bulk field is not a 4D particle.** Restricted to the S³ equator it keeps the rule, but
  its correlation falls as 1/d³. A massless 4D field gives 1/d². A mechanism that
  localises the field on the brane would have to be added and may spoil the rule.

## What is still missing

| Ingredient of QFT | Status after this result |
|---|---|
| Complex structure and norm, free bulk field | **Obtained** from antipodal transport on R × S⁴ |
| Same, with a finite handle | Approximate for low modes: defect below 0.1 up to ωb ≈ 0.35 to 0.48 (k = 0) |
| Same mean action in every mode | Follows if the ensemble is required to have SO(5) and boost symmetry |
| Discrete quanta of action | Open. The symmetric Gaussian ensemble has continuous oscillator actions |
| Value of ħ, and why it is not zero | Open |
| Born rule and discrete detection | Open. A positive norm is not yet a probability of an event |
| Many-particle state space, statistics | Open |
| Bell violation | Not addressed. A Gaussian ensemble read through field values is a local hidden-variable model |
| Interactions | Open; the free rule fails at finite amplitude |
| Why the field is conformally coupled | Assumed |

The algebra is elementary. A short arXiv abstract search found no earlier statement of the
n = 4 rule, but it was not exhaustive and no novelty is claimed. Antipodal identification has
a separate history in black-hole physics (for example
['t Hooft, arXiv:1612.08640](https://arxiv.org/abs/1612.08640)); the rule here is about a closed
universe, not a horizon.

## Next test

The rule links J to a classical operation, so a classical detector can be asked to use it. A
localized absorber on the handle background should respond to Ω(f, Af) and not to another
quadratic form. The test should stay in the band where the defect is small. If the energy or action it absorbs is linear in that norm, the readout
question of the QFT audit gets a dynamical answer. If it follows a different quadratic, this
route to the Born rule fails.

## Reproduce

```bash
python -m experiments.closure_ledger.antipodal_complex_structure_probe
```

```bash
python -m pytest -q tests/test_antipodal_complex_structure.py
```

The probe takes seconds to a minute, depending on BLAS threading, and exits nonzero if a gate or a registered prediction fails.
