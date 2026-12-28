# A fixed analytic strip for the closed packet launches

**Both constrained Fourier launches now have continuum error bounds
through t = 1/8. The axis radius increases throughout the first 1/32.**
The calculation covers 32 times the [previous interval](vortex_continuum.md)
while retaining a positive spatial radius throughout. It still loses
control before 1/4. The inward b/2 crossings near t = 38 remain numerical.

[Protocol](vortex_strip_protocol.md) · [Characteristic estimates](../experiments/vortex_strip/strip.hpp) ·
[First variation](../experiments/vortex_strip/slow.hpp) ·
[Slabs](../experiments/vortex_strip/verify.cpp) ·
[Replay](../experiments/vortex_strip/certificate.py) ·
[Archive](../experiments/vortex_strip/bounds.json) ·
[Tests](../tests/test_vortex_strip.py)

## Results

The following bounds use the registered half-width ρ = 1/64 in
conformal x. The comparator is the explicit affine predictor of
[#451](vortex_continuum.md). Take the larger error and smaller rate
bound over steps 2⁻¹⁴ and 2⁻¹⁵. Times are cumulative from launch.

| Quantity | Phase 0 | Phase π/2 |
|---|---:|---:|
| Lower bound on ∂t log R at the axis through 1/32 | 0.000388 | 0.000209 |
| Uniform log R error through 1/32 | 0.0000162 | 0.0000180 |
| Through 1/16 | 0.000183 | 0.000206 |
| Through 1/8 | 0.0260 | 0.0286 |

The rate estimate has lost its sign at 1/16. In particular the negative
lower bounds in the archive give no evidence for the time of turnaround.
The radius cannot already have halved by 1/8. The bare axis log radius
exceeds −2.303 by summing its Fourier coefficients, the predictor
increases there and the error is below 0.029.

| Method at ρ = 1/64 | Last passing protocol time | First missed time |
|---|---:|---:|
| Direct null derivatives | 1/32 | 1/16 |
| Radial terms integrated along rays | 1/16 | 1/8 |
| Same with affine reference and linear residual | 1/8 | 1/4 |

For the last method the first failed slabs begin between 0.136 and
0.138. A wider strip **helps** in this range. At ρ = 3/128 both
log R errors through 1/8 are below 0.012 and the first failed slabs
begin between 0.152 and 0.154. A wider strip puts the bounding lines
farther from the coordinate poles but increases the complex sizes of
the launch fields.

The direct 1/32 test was registered. The radial factors, reference
subtraction, sharper launch estimates and width comparisons were
developed after seeing the growth. Earlier exploratory estimates with
looser polar constants lost control around 0.05 and 0.07. Subtracting
only the slow fields with a fixed speed still missed 1/8. Preliminary
width trials between 19/1024 and 32/1024 did not fix that problem.
The archive reruns the three methods above with common sharpened
input bounds. Stops report either failure to find a strict upper
solution or an arithmetic range limit. Neither is a spacetime event.

## Why the strip persists

On the periodic reflection of the closed slice, follow the two
horizontal lines x ± iρ. A real null translation by ±t preserves
each line. In contrast, a Taylor series centered at a single time
must pay for translation from its radius of convergence.

Use the [#447 real contraction](vortex_launch.md) and the
[#451 spatial jets](vortex_continuum.md), with the following
refinements in the [shared calculation](../experiments/vortex_continuum/launch.hpp).

* The driver checks the real image below 1.38 × 10⁻⁶. Hence
  |ψ/N| ≤ 1.75 times that number. Bound the uncorrected kinetic
  coefficient and packet energy as full analytic expressions before
  adding the changes due to ψ and the velocity correction. The change
  of the kinetic polynomial in the latter correction v is
  4(f_s + f_w + 3f_r)v + 10v².
* For each proper cell of length d the proper Taylor radius is
  d + (65/64)ρ. Recheck the strict conformal composition inequality
  on every cell. This also leaves a neighborhood for the initial
  analytic data by strictness of the inequalities.
* Write W for the bare circle radius. Bound W, W′, W″, W‴ using
  the same jets. At distance x from the nearest axis, let M₂,M₃
  bound its last two derivatives, and let Wmin bound W below on
  the corresponding real cell. On the displaced lines the modulus
  of W is bounded below by the larger of

      Wmin − ρ² M₂/2,
      ρ [1/1.84 − M₃ (x²/2 + ρ²/6)].

  The first follows from the real part. The second uses the imaginary
  part, W′(0) = N(0) and W″(0) = 0. Use the upper cell distance for x.
  If the second bound is positive its bracket stays positive toward
  the real axis. Thus the only interior zeros are at the real axes.
  In the first chart Wmin uses the left sine and a lower bound on its
  regular exponential factor.

### Why the two lines describe one physical solution

On each line the first-order system below is semilinear with constant
transport speeds. The only prescribed coefficients with poles involve
the bare W, which is bounded away from zero there. The initial
characteristic definitions are preserved by the first-order equations.
Translation and time integration give local Picard iteration in the
periodic sup norm, and a finite bound permits continuation on a
finite real time interval.

One also needs real analyticity in **time** on those lines. Here are
details because independent bounded solutions on two lines would not
suffice. On any certified interval, enlarge the bounded range of the
solution by one. The analytic sources are uniformly Lipschitz there
in a small neighborhood of each line. Starting with slightly shifted
data and coefficients, the difference bound along real translations
is at most the initial and integrated coefficient differences times
a finite exponential in the interval length. Choose the shifts small
enough for the difference to stay below one. Picard iteration on
successive short real intervals then gives holomorphic dependence on
the spatial shift. At any such time Picard iteration along complex
time segments converges locally on a smaller spatial neighborhood,
since the characteristic shifts cost at most the time segment length.
This last local argument requires no quantified lower bound for the
extra neighborhood over long times.

For a periodic component let k be a signed spatial frequency and let
a₊,a₋ be the corresponding Fourier coefficients on the two lines.
Initially, and for **every time derivative** at zero,

    exp(kρ) a₊ = exp(−kρ) a₋.

Indeed differentiate the absolute equations recursively. Their spatial
coefficients extend through the strip. The apparent poles at the axes
are removable at each order by the parity, constraint and elementary
flatness induction of #451. Away from the axes the formal recursion
agrees with both line systems. Contour translation proves the displayed
identity for every jet. Time analyticity therefore preserves it on
the entire bounded interval. The two sets of coefficients reconstruct
a common analytic solution in the open strip by exponential Fourier
decay, agreeing up to each line by local analyticity there.

In this argument use the periodic fields, including the Maxwell
derivatives below, rather than a globally single-valued magnetic
potential. The equations extend from the lines into the strip away
from the axes by analytic uniqueness. Reflection identities, equality
of the two metric perturbations at the axes and vanishing constraints
persist by time analyticity from the same initial jets. Equivalently
one may use the weighted Bianchi identities off the axes. This justifies
using the maximum principle for the regular components on the real
slice. There is no imposed boundary condition at a fictitious inner radius.

## Transport equations

Use bare background fields N,W,R,g,χ and primes for x derivatives.
Put u = W′/W, l = R′/R, B = β/R³, Ω = N²/W². The evolving log
perturbations of lapse, circle and sphere are s,w,r. As in
[#448](vortex_energy.md) take Q = s + 3r, Z = w + 3r. Use c for the
change of χ, j for the actual change of g and φ,Π for the packet.
For the change a of Aθ evolve e = a_t/W and m = a_x/W. They obey

    e_t − m_x = 3l m + (6r_x−Z_x)(B+m) − (6r_t−Z_t)e
    m_t − e_x = u e.

The second equation is compatibility. Integration recovers a with
its regular axis value. The Maxwell null pair is e ± m.

For other components the direct pair is f_t ± f_x. Write
[f,k] = f_x k_x − f_t k_t. Its absolute value costs at most the
product of the two maximum null norms by pairing opposite signs.
This also bounds m²−e² by the squared Maxwell norm. The direct
implementation expands [the eight sources](../geometrodynamics/waves/vortex_energy.py)
using these variables, including the [#450 reference forces](vortex_background.md).
For instance the derivative quadratic terms in Q and Z reduce to
6[r,r] and [Z,Z] respectively for the log fields. The magnetic
increment cancels in Z.

### Integrating the radial terms

For Z and j replace the pair by f_t ± (f_x + u f). For Z the
2u Z_x term now gives diagonal transport ±u times the corresponding
pair member. The remaining linear radial terms are

    6l (Z_x + u Z) − (W″/W + 6lu) Z.

For j the terms u j_x − Ω j give ±u j_t in the pair equations
together with −(u′ + Ω)j. Including the sphere derivative leaves

    3l (j_x + u j) − (u′ + Ω + 3lu) j.

The singular parts of u′ and Ω cancel. The verifier combines these
expressions before summing absolute coefficients. For the other
scalar waves except Q the diagonal transport is ±u/2. The same holds
for Maxwell. In each half-weight case there is also a term of
magnitude |u|/2 times the opposite member. Q has no such term.

Write U = sup|W′| sup|1/W| on the two lines. The exact diagonal
integrating factor over a ray of length d has modulus

    |W(source)/W(destination)|^β ≤ 1 + β U d,

where β is 0, 1 or 1/2 according to the preceding cases. For the
opposite-member term the factor times |u(source)| is at most U,
by the geometric mean of the two inverse radii. The initial uZ term
has the same cancellation at full weight. Thus the kernel multiplying
the remaining source bound F is linear in elapsed time. Keep its
slope integral as a separate variable instead of restarting this
factor on each time subdivision.

More precisely, let P bound the pair and Y the position error.
For the half-weight fields let C = UP/2, otherwise C = 0. With
M initially βU times the initial pair bound before adding |u Z|,
integrate the upper system

    M′ = β U F,    P′ = F + C + M,    Y′ = P.

There is no separate Y for Maxwell. For the direct method set
M = C = 0 and include all polar terms in F. The interval checker
uses the slab upper box in F and C, the new M in the P increment
and the slab P in the Y increment. A strict enclosing box is
required for every active component. Only the final inequalities
are trusted, not the floating proposals.

## The moving reference and its error

For the sharpest estimate subtract the uncorrected affine launch with
the **same** negative λ as the true solution, keeping the prescribed
packet positions and rates. The real contraction gives
0.006 < −λ < 0.0062. This choice cancels the common unknown speed in
the initial error. The predictor is a comparison function only.

For example the magnetic predictor has

    e = λ W f_z,    m = λ t (2W′ f_z + W f_z′).

The [first variation](../experiments/vortex_strip/slow.hpp) evaluates
the static linear wave operator on the slow direction before taking
absolute values. For the scalar reactions form the columns in
Q,Z,r,c,m,j. The part proportional to j/W in the winding increment
is bounded separately on the displaced lines. The Maxwell spatial
residual uses (2W′ f_z + W f_z′)′. For the j equation combine the
singular terms using (f_s−f_w)/sin²θ, evaluated by the finite
squared-sine identities of #451. The packet linear operator acts on
the prescribed positions or velocities according to phase. Its two
off-diagonal terms are bounded separately. Independent tests compare
these coefficients with a complex-step derivative of Packet.rhs.

In the error equations retain the bare residual, the first variation
on the predictor, and the linear action on the error. Bound all
higher terms on the **full** fields. For instance for the flux
exponential the remaining multiplier costs x² exp(x)/2 with
x = 2|s|+6|r|. Trigonometric changes use the corresponding complex
exponentials. No exact equilibrium or eigenvector is assumed.

### Interpreting the archive

The two explicit error arrays refer to the #451 comparison with
λ = −0.0061. Add the speed discrepancy of at most 0.0001 after
propagation. This costs 1/64 of the slow-rate allowances built with
speed 0.0064, times t for positions. The field order is log lapse,
log(W/x), log R, χ, Aθ/x², g/x, φ, Π. To return to polar fields use
the oddness of e,j and j_t. Dividing by x costs at most 1/ρ by the
maximum principle on the axis disk. Also

    a/x² = ∫₀¹ s (W/x)(sx) m(sx) ds.

Here (W/x)(sx) denotes the regular ratio evaluated at sx. Its norm
is bounded by sup|W′|. The axis rate lower bound uses λ f_r(0)
minus the propagated rate error before changing the comparison speed.

The tail entries bound the absolute sums for the **solution** from
x¹⁰ onward on |x| ≤ ρ/8, including all eight positions or rates.
On the outer disk subtract the launch center constant for positions
and bound the remaining reference by ρ times its initial spatial
derivative allowance plus t times its rate allowance. Add the
propagated errors. Cauchy's inequality and parity cost a factor
8⁻¹⁰/(1−8⁻²). These are early tails, with no assertion about the
later clock or incoming fit.

## Reproduction and remaining gap

Run from the repository root with the [#446 arithmetic assumptions](vortex_enclosure.md)
and a C++20 compiler.

```bash
python -m experiments.vortex_strip.certificate
python -m pytest -q tests/test_vortex_strip.py
```

The width no longer shrinks with elapsed time. The obstacle is now
growth in a comparison that discards the signs and spatial correlation
of the coupled linear reaction and the opposite traveling waves.
A next test is to propagate a signed linear response on a time slab
and enclose only its defect and nonlinear remainder with these strip
bounds. It must retain both directions and the high-frequency tail.
There is still a large gap before the #450 incoming boxes can be
applied to the original launches.
