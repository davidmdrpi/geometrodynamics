# Can Gauss–Bonnet gravity slow the breathing neck?

23 December 2026. [Module](../geometrodynamics/bulk/egb_neck.py) ·
[tests](../tests/test_egb_neck.py)

The [breathing neck note](neck_restoring.md) found that a throat mode at the detector's frequency 5/2
needs a support whose tension is almost exactly neutral, n = 2, when gravity is Einstein's. In five
dimensions the Gauss–Bonnet term is not topological. This note asks whether it supplies that
neutrality, or removes the need for it.

**Results.**

1. **It does not supply the support.** A static neck needs the same matter tension for every
   coupling α.
2. **It does not move the neutral point.** It rescales the inertia: Ω² = (n − 2)/(b² + 4α).
3. **It cannot slow BAM's neck.** Outside **−b²/4 < α < b²/4** one shear polarisation of gravity has
   no wave evolution at the neck. Inside, a stable neck has Ω² > (n − 2)/(2b²).
4. **The matter stays exotic** throughout that window.
5. **A long neck escapes the third result.** The neck must flare over a length of at least about
   √(n − 2)/Ω. BAM's matched neck is far too short.

This is a derivation and not a registered experiment. It was prompted by the suggestion that
Gauss–Bonnet matching gives n = 2 + O(b²).

## The equation at the centre

Take G_ab + αH_ab = 8πG₅T_ab and a round S³ neck, mirror symmetric about its centre, with any lapse
and radial metric. Let B(τ) be the areal radius at the centre in proper time and p_s the total radial
pressure there. The radial equation is

$$
\ddot B\,\bigl[B^2+4\alpha(1+\dot B^2)\bigr]=-B(1+\dot B^2)-\frac{8\pi G_5}{3}\,p_s\,B^3 .
$$

The coupling appears only next to the acceleration. At rest

$$
8\pi G_5\,p_s=-\frac{3}{b^2}
$$

whatever α is. The curvature of the S³ and the coupling do not combine into a tension.

If the total tension responds instantaneously as B⁻ⁿ, small motions have

$$
\Omega^2=\frac{n-2}{b^2+4\alpha} .
$$

n = 2 is neutral for every α. The relation n − 2 = (bω)² at α = 0 restates the target
frequency. It explains why a slow neck must be nearly neutral, but does not show that any
mechanism makes it so.

## The tempting escape

With n = 6, the response of a conserved radial flux, α ≈ 0.16 in units of the bulk radius squared gives
Ω = 5/2 at both registered necks. No fine tuning in b is needed. It has two costs.

**Exotic matter.** Write the flare as ρ″ = b/L² at the centre. BAM's neck ρ² = b² + s² has L = b.
Then

$$
8\pi G_5(\rho_{\rm matter}+p_s)=-\frac{3(b^2+4\alpha)}{b^2L^2},\qquad
\Omega^2\cdot 8\pi G_5\,|\rho_{\rm matter}+p_s|=\frac{3(n-2)}{b^2L^2}
$$

for n > 2 and b² + 4α > 0. The product does not contain α. Slowing the neck by this route raises the
violation of the null energy condition in proportion to 1/Ω². At a = 0.085 that is a factor of
about 12,000.

**Gravity stops propagating.** This excludes the escape for BAM's neck.

## Two shear waves bound the coupling

Perturb the metric with a shear wave and keep the highest derivatives. For matter whose stress
contains no second derivatives of the metric and does not mix with the shear at that order, the
equation at the centre of a static neck is −C ω² + k² = 0, with

| Shear | Direction of travel | C | Positive when |
|---|---|---|---|
| radial and angular, h_sθ | along the sphere | 1 + 4α/b² | α > −b²/4 |
| of the sphere itself, h_θφ | along the neck | 1 − 4α/L² | α < L²/4 |

Each C is one plus 4α times the background curvature of the plane left over by the wave and its
polarisation. For the first that plane lies in the S³. For the second it contains the neck direction,
and the outward flare makes its curvature −1/L². Both spatial coefficients are one at the centre.

If C < 0, short waves grow at a rate proportional to 1/wavelength, without limit. The initial value
problem is then ill posed. The first row was already in the
[classical waist record](classical_waist_status.md). The second row bounds positive coupling.

At α ≈ 0.16 the second coefficient is about −12,300 at a = 0.085 and −3,700 at a = 0.115. On BAM's neck
C(s) = 1 − 4αb²/ρ⁴, which is negative for every ρ below 0.89 sin a, most of the throat.

For any α ≠ 0 one of the two waves has C < 1 and travels faster than the metric's light cone. That is
a common feature of Gauss–Bonnet gravity and is not used as an exclusion here.

## What the window leaves

Inside −b²/4 < α < L²/4:

- **The matter is exotic.** b² + 4α > 0, so the null energy condition fails. Ordinary matter requires
  α ≤ −b²/4, where the first wave fails or degenerates.
- **Fixed tension is still unstable.** For n < 2 the radius grows, as in Einstein gravity.
- **A stable neck is fast.** For n > 2

$$
\Omega^2>\frac{n-2}{b^2+L^2} .
$$

| BAM's neck, L = b | a = 0.085 | a = 0.115 |
|---|---:|---:|
| b | 0.00721 | 0.01317 |
| Slowest Ω for n = 6 | 196 | 107 |
| Largest n − 2 that allows Ω = 5/2 | 0.00065 | 0.00217 |

These frequencies use proper time at the centre, which is the global clock for unit lapse. The
tolerance is twice that of Einstein gravity. Near-neutrality is still needed, and still
unexplained.

**The long neck.** For general L the bound is a statement about size: L² > (n − 2)/Ω² − b². With n = 6
and Ω = 5/2 the neck must flare over at least L ≈ 0.80 of the bulk radius, however small b is. That
would need a coupling near 0.16 as well. Such a throat is a different geometry from the scalar-flat
neck that BAM matches to the sphere, where L = b is forced. Its support and its global stability have
not been studied.

## Relation to known wormholes

Only the abstracts of these papers were checked.

- The vacuum wormhole of [Dotti, Oliva and Troncoso](https://arxiv.org/abs/hep-th/0607062) has the
  coupling fixed by a cosmological constant and cross sections that are locally S¹ × H² in five
  dimensions. Its throat is not an S³.
- [Maeda and Nozawa](https://arxiv.org/abs/0803.1704) give explicit solutions obeying energy conditions
  with negatively curved sections, k = −1, and α > 0. For k = +1 their conditions require a throat of
  the non-Einstein branch or a branch surface. That is the region b² + 4α ≤ 0 above.
- **Thin shells** are a separate case, because the radius has a kink. In the repository's
  [identified-mouth model](egb_shell_dynamics.md) a static shell has 8πG₅p = 4q > 0 for every α, so a
  matter-free static shell does not exist there. Shells with ordinary equations of state do have a
  radial stability window. The one complete [material action tested](egb_coupled_radial.md) has a
  negative kinetic norm.

## Scope

- The bound uses the centre of a static, mirror-symmetric neck and the highest derivatives. It is a
  necessary condition and does not show that a neck inside the window is stable.
- Support that contains second derivatives of the metric, such as a scalar multiplying the
  Gauss–Bonnet term, is not covered. One such theory has its own
  [negative result](dilatonic_waist_characteristics.md).
- The response n is a summary of an unspecified support. No support is derived here.

## Checks

| Check | Result |
|---|---|
| Radial and energy equations against the full tensor for a moving neck with varying lapse | agree within the 2 × 10⁻⁵ tolerance |
| Static stress and null energy against the same tensor | agree within 10⁻⁵ |
| α = 0 | reproduces the Einstein equation of the earlier note |
| No matter | conserves (1 + Ḃ²)B² + 2α(1 + Ḃ²)² |
| Shear coefficients from the full field equation varied algebraically | exact, with no other component sourced |

~~~sh
python -m pytest -q tests/test_egb_neck.py
~~~
