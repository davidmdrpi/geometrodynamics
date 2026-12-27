# Controlling the electric flux curvature at a contracting axis

[Protocol](vortex_characteristic_protocol.md) ·
[Estimate](../geometrodynamics/bulk/vortex_characteristic.py) ·
[Probe](../experiments/closure_ledger/vortex_characteristic_probe.py) ·
[Results](../experiments/closure_ledger/runs/20261226_vortex_characteristic_probe/probe.json) ·
[Tests](../tests/test_vortex_characteristic.py)

**A local energy estimate bounds the electric forcing of the neck,
conditional on initial flux regularity and control of the metric and
scalar.** In the round equations, for the class specified below,

    T |Π_xx(t,0)| ≤ 3.864 × 10⁻⁶ exp(0.05 ξ)
    ∫ exp(−0.1 ξ) T HΠ dξ ≤ 4.341 × 10⁻⁵,    HΠ = (2√κ/m) |Π_xx(t,0)|.

The integral runs over any initial part of the smooth evolution. It
uses less than 22% of the allowance 0.0002 in the [inward margin
estimate](vortex_bounds.md). No future derivative of Π occurs among the
hypotheses. The price is spatial control of **other fields throughout
a disk**, and up to four spatial derivatives on the initial slice.
The eight numerical runs cannot resolve this disk. Whether the
gravitating packet satisfies the hypotheses remains open.

## The disk and equation

Keep the gauge, units, starting box and constants of the previous
estimate, with the additional restriction 2 ≤ m ≤ 3. Start at
R/b = 2⁻¹⁹, set ξ = λ − λ⋆ and denote d/dξ by a prime. Coordinate
time is t and conformal radial distance is x. At the axis,

    T = dt/dξ = exp(w − w_in + 3(r − r_in))/|r_t,in|,    R_in = b/16.
    w = log(W/W₀),    r = log(R/b),    T⋆ ≤ 10⁻¹⁹.

Use the regular limiting ratio for W/W₀. Lift smooth even profiles
to radial functions on an auxiliary Euclidean plane with radius x.
The [full flux equation](../geometrodynamics/waves/vortex_packet.py)
has spatial operator Π_xx + (log W − 3 log R)_x Π_x. Separating the
1/x term gives

    Z = log(W/x) − 3 log R,      a = Z_t,    b_vec = ∇Z
    V = m² N²,                   F = V h_c φ
    Π_tt − Δ₂Π = −a Π_t + b_vec · ∇Π − V Π + F.

Here W, R, N and φ are the full fields, h_c is the scalar coupling and
Δ₂ includes (1/x)∂x. Regularity gives b_vec(0) = 0. This form retains
the mass, the time dependent geometry and the scalar drive.

### Sufficient conditions

On the disk of radius ρ(t) = 3T(t), use ordered Cartesian derivative
tensors Dʲ and Euclidean tensor norms. Spatial suprema are over the disk.
Assume smoothness there and the following bounds on each slice.

    C = max_{1≤k≤3} Tᵏ (‖Dᵏa‖∞ + ‖Dᵏb_vec‖∞ + ‖DᵏV‖∞) ≤ 10⁷
    S = max_{0≤j≤3} Tʲ ‖DʲF‖∞ ≤ 10⁸ exp(0.1 ξ)
    T L_rest ≤ 99.999 exp(0.05 ξ).

L_rest is the sum defining L in the [inward margin
estimate](vortex_bounds.md) with just (α/c)|Π_xx| removed. This leaves
the metric, scalar, magnetic and vortex terms. The coefficient bounds
involve up to four derivatives of Z. They are extra assumptions on a
coupled solution, even though no Π derivatives appear explicitly.

For Uⱼ = DʲΠ, define energies and their square roots by

    eⱼ = (|∂t Uⱼ|² + |∇Uⱼ|² + |Uⱼ|²)/2,   Eⱼ = (2 ∫disk eⱼ d²x)^(1/2)
    ℰ = E₀/ℓ + E₁ + T E₂ + T² E₃,           ℓ = 10⁻¹⁰.

Here ℓ is a fixed weight in code units. Require **ℰ⋆ ≤ 10⁻⁵** only at
the starting slice. The zeroth order term in eⱼ lets us treat V as a
coefficient without differentiating it in time.

## Characteristic energy inequality

Temporarily assume the previous bounds −w′, −r′ ≥ d = 0.1, A ≤ 1
and also T a(t,0) ≥ 0.1. We close all four together below. Then
dT/dt = w′ + 3r′ ≤ −4d, so T ≤ T⋆ exp(−4d ξ). Hence −dρ/dt ≥ 1.2.
The disk shrinks faster than the inward radial characteristics of
speed one. Each backward light cone stays inside the earlier disks.

At the edge, integration by parts and transport of the domain give
the following boundary integrand in the derivative of ∫ eⱼ, with
v = −dρ/dt and outward normal n.

    ∂t Uⱼ · ∂n Uⱼ − v eⱼ
      = −(|∂t Uⱼ − ∂n Uⱼ|² + |∇tan Uⱼ|² + |Uⱼ|²)/2 − (v−1)eⱼ ≤ 0.

The first term is the characteristic value at v = 1. The actual
moving boundary only removes more energy. There is no inner boundary
in the plane. Across the disk each coefficient varies by at most 3C
from its axis value. Thus a ≥ 0 since 3TC ≤ 3 × 10⁻¹². Also
|b_vec| ≤ 3C and V(t,0) ≤ 9(0.2)² < 1 by the lapse bound.

Commute j spatial derivatives. The undifferentiated damping contributes
−a|∂t Uⱼ|². Bound the drift and the (1−V)Uⱼ term by Cauchy–Schwarz.
Every term with k derivatives on a coefficient contracts against
∂t Uⱼ₋ₖ, ∇Uⱼ₋ₖ or Uⱼ₋ₖ. The ordered tensor norm bounds each such product
by the product of norms and there are binomial(j,k) choices of indices.
Dividing the energy inequality by Eⱼ gives

    dEⱼ/dt ≤ (2+6C) Eⱼ + Σ_{k=1}^j binomial(j,k) C T^(−k) Eⱼ₋ₖ
                         + ‖DʲF‖₂.

At zero norm one can first use (Eⱼ² + ε²)^(1/2) and then let ε decrease
to zero. The weights p = (1/ℓ, 1, T, T²) are nonincreasing. In harmonic
time the commutator ratio T pⱼ T^(−k)/pⱼ₋ₖ is ℓ for k = j and T for
k < j. Since T ≤ ℓ and the binomial sums are 1, 3 and 7, their total
cost is at most 11ℓC ℰ. The square root of the disk area is 3√π T,
so T Σ pⱼ ‖DʲF‖₂ ≤ 3√π (T²/ℓ + 3T) S ≤ 24 T S. Consequently

    ℰ′ ≤ [T(2+6C) + 11ℓC] ℰ + 24 T S
       ≤ g ℰ + D exp(−0.3 ξ),
    g = 10⁻¹⁹ (2 + 6 × 10⁷) + 11ℓ × 10⁷ < 0.011001,
    D = 24 × 10⁻¹⁹ × 10⁸.

Multiplying by exp(−0.05 ξ) gives ℰ ≤ (ℰ⋆ + D/0.35) exp(0.05 ξ).
For the impulse, multiply the same differential inequality by
exp(−d ξ), integrate and discard the nonnegative terminal energy.

    ∫ exp(−d ξ) ℰ dξ ≤ (ℰ⋆ + D/(d + 0.3))/(d − g).

This direct integral is an additional consequence of the registered
pointwise test.

## From a disk integral to the axis

The usual wave energy alone cannot give a second derivative at a
point. For f = Δ₂Π, regular radial symmetry gives f(0) = 2Π_xx(0).
Integrating (x f_x)_x = x Δ₂f twice gives

    f(s) − f(0) = ∫₀ˢ x log(s/x) Δ₂f(x) dx.

Average this equality with weight 2s/ρ² from 0 to ρ, switching the
order of integration. The exact correction to the disk average is

    mean(f) − f(0) = (1/(2π)) ∫disk G(x/ρ) Δ₂f d²x
    G(z) = log(1/z) − (1−z²)/2,     2 ∫₀¹ z G(z)² dz = 5/24.

Thus ‖G‖₂² = 5πρ²/24. Apply Cauchy–Schwarz to the two integrals
and use |Δ₂Π| ≤ √2 |D²Π| and |Δ₂²Π| ≤ 2 |D⁴Π|. With ρ = 3T,

    T |Π_xx(t,0)| ≤ E₁/(3√(2π)) + [3√(5/24)/(2√π)] T² E₃
                  ≤ K_trace ℰ,      K_trace = 3√(5/24)/(2√π) < 0.387.

This proves both displayed estimates at the start, using 2√κ/m ≤ 1.
The exact constants give a weighted integral at most 4.34042 × 10⁻⁵.
The tests also use the looser rational upper bound 2/5 on K_trace to
check that the pointwise budget closes.

### Closing the simultaneous assumptions

Since α/c ≤ 62.5, the electrical part of T L is at most
0.000242 exp(0.05 ξ), inside the 0.001 reserve. Thus both hypotheses
of the previous cost estimate hold on the temporary interval. That
estimate bounds |ΔB| + |ΔA| by less than 0.00006 and improves all
three of its temporary bounds. For the additional damping condition,

    T a(t,0) = w′ − 3r′ = 3B + 4w′ ≥ 3B − 4A.

This is at least 0.2 initially. Throughout the interval it exceeds
3(0.59994) − 4(0.40006) = 0.19958. Continuity therefore precludes a
first exit from any of the four bounds. In particular −r′ > 0.19994
as long as the stated smoothness and spatial conditions hold. No
global continuation or singular endpoint follows from this argument
alone.

## How small is the region we would need to resolve?

The protocol was committed locally before gathering the off-axis data.
We reused the four incoming states near 6b of the [contraction
study](vortex_focus.md). All eight continuations matched their original
records and passed the crossing checks through 2⁻²² b. At each accepted
step from 2⁻¹⁹ b, we fitted even polynomials to the first six and ten
cell centres separately. We used only the starting slice for the
electric energy. The table takes extrema over both stencils and all
four variants per phase.

| Reconstruction diagnostic | Phase 0 | Phase π/2 |
| --- | ---: | ---: |
| Largest initial ℰ estimate | 1.019 × 10⁻¹⁰ | 6.441 × 10⁻¹⁰ |
| Largest C estimate | 0.4693 | 1.101 |
| Largest S estimate | 0.000167 | 0.0310 |
| Smallest conformal cell spacing / disk radius | 3.01 × 10⁷ | 4.70 × 10⁷ |

We retain the leading regular static background W₀ = N₀x, R₀ = b,
with constant N₀, and use static proper spacing divided by N₀ as
conformal spacing. For each monomial (x/ρ)ⁿ, the scaled jth derivative
tensor is bounded by (√2/3)ʲ n!/(n−j)! for j ≤ n. To see this, write
xⁿ as a product of n/2 copies of the squared radius. Each Cartesian
component of a derivative on the unit disk is bounded by replacing
the factors and their first two derivatives by 1, 2 and 2. Counting
ordered derivatives gives the falling factorial. There are 2ʲ tensor
components. We sum absolute polynomial contributions, apply the product
rule to V and F and multiply initial suprema by the square root of the
disk area for the energy norms. Floating point interpolation, static
background truncation and the unsampled region all limit this check.

**A smooth invisible perturbation.** Put z = x/(3T⋆). On the initial
slice add 0.001 T⋆ exp(−z²/(1−z²)) to Π for z < 1 and zero outside.
Every mesh value is unchanged, yet T⋆ times the absolute change in
Π_xx(0) is 0.002/9. Even after multiplication by the model's 2√κ/m
this exceeds 10⁻⁵. By the trace inequality the perturbation alone
also exceeds the initial energy ceiling. This illustrates a sampling
ambiguity. It does not construct constraint-satisfying data.

The next useful test is to propagate the required regularity from
an earlier slice whose causal domain is resolved, including the
metric and scalar equations. Agreement between the two extrapolations
cannot replace that step. The slice must lie well before the start used here,
where the disk is resolved. The transverse reversal then falls in between, so the
estimate must also hold while −u′ changes sign. The argument above assumes −u′ ≥ 0.1
throughout and cannot start before the reversal.

Run from the repository root to rebuild the incoming states and replays.

```bash
OPENBLAS_NUM_THREADS=1 python -m experiments.closure_ledger.vortex_characteristic_probe --out /tmp/vortex-characteristic
OPENBLAS_NUM_THREADS=1 python -m pytest -q tests/test_vortex_characteristic.py tests/test_vortex_bounds.py
```
