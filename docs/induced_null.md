# Can incoming waves switch the sign of null curvature at a neck?

[Registration](induced_null_protocol.md) · [Geometry](../geometrodynamics/bulk/induced_null.py) ·
[Probe and records](../experiments/induced_null/) · [Tests](../tests/test_induced_null.py)

**At the registered weak energy, the two phases change the strength of defocusing. Both remain defocusing throughout
the incoming test.** At the same packet energy a scalar pulse alone makes a larger
peak change than either combination. In a separate experiment on four loaded spaces,
the early defocusing integral gives the wrong ordering of later neck radii on three
after refinement. One counterexample already passes both original grids.

The observable is a local Ricci contraction on a particular four-dimensional section
through an existing axis. A negative value contributes to increasing the expansion
of a twist-free light bundle. Shear and expansion also enter Raychaudhuri's equation.
We did not establish a throat for the full null congruence, confinement to this section,
or creation or capture of a handle.

![Phase difference of the induced curvature and its two terms. At equal energy the scalar alone gives the largest change.](../experiments/induced_null/phase.svg)

P1 checks consistency with the nonnegative matter sum. At this small amplitude
the leading stress is quadratic, so splitting the budget between channels also
dilutes each single-channel response. The signed changes at the largest absolute
peaks are +0.004384 for the scalar and −0.002079 for the electric channel, versus
+0.002809 and +0.002795 for the pairs. P3 tests whether interference overcomes
that dilution in this example.

The left plot subtracts two negative contractions. A zero of this difference means
that the two phases agree. The right plot measures departure from each launch value.

## Predictions

| Test | Result | Measurement |
|---|---|---|
| P1. Bulk null convergence | Yes | Minimum scaled contraction 0.95872 across incoming runs |
| P2. Different durations of negative induced curvature | No, as suspected | Both signs negative at all 131 encounter samples on both grids |
| P3. Enhancement over either single pulse | No | Larger pair peak 0.002809, scalar 0.004384, electric 0.002079 |
| P4. Phase contrast disappears without coupling | Yes | Peak 0.000336046 with coupling, zero to machine precision without |
| P5. More early defocusing identifies the wider neck later | No | R3 contradicts it, L1 agrees, K4 and K5 unresolved on original grids and contrary on finer grids |
| P6. Contrast survives one tensor distortion | Yes, linear order | Both signs preserve the contrast to within 0.017% at the round peak |

## Geometry and sign

Use the round six-dimensional metric
`exp(2S)(−dt²+dx²) + W² dθ² + R² dΩ₃²`. A meridian continues through a pole
on the opposite azimuth. Intersect it with a great two-sphere in each three-sphere.
Both restrictions are fixed sets of reflection isometries of the metric, so their
second fundamental forms vanish. The construction is local on the cover. It makes
no claim that the material fields are confined to either section.

Use the radial null direction with unit local time component. Let
A = b² Hess(R)(k,k)/R and B = b² Hess(W)(k,k)/W, where b is the reference neck radius.
The two-dimensional base Ricci tensor is proportional to the base metric. Each
warped angular direction therefore contributes minus its normalized Hessian to
the null contraction. With H, L, C denoting b² Ric(k,k) in six, five and four
dimensions respectively,

    H = −3A − B,       L = −3A,       C = −2A.
    E = b² Weyl(n,k,n,k) = −B − H/4
    L = 3H/4 − E,      C = H/2 − 2E/3.

Here n is the circle direction normal to the meridian, taken by a smooth limit.
The second equality for C also uses the round three-sphere. The sign follows from
the [Gauss projection](https://arxiv.org/abs/gr-qc/9910076) with the six-dimensional
Ricci subtraction 1/(6−2). Reversing n changes neither E nor the contraction.
The full angular area is proportional to WR³ and vanishes at the axis. A minimum
of R alone need not be a minimum of that area.

At the pole write W = x exp(U) with regular even U. Elementary flatness gives
U(t,0) = S(t,0). The mixed null Hessian terms cancel in the limit. With V = log R,

    A = b² exp(−2S) [V_tt + V_t² + V_xx − 2 S_t V_t],
    B = b² exp(−2S) [U_tt + U_t² + 3 U_xx − 2 S_xx − 2 S_t U_t].

The code splits off the empty reference. Its contributions in proper distance are
R″/R and W‴/W′ − N″/N from the static Taylor coefficients. For loaded solutions
the reference stays fixed and the magnetic field used in the matter check changes.
An independent contraction of the fields uses the magnetic field squared, vortex
gradient squared, sigma kinetic term and two packet kinetic terms. The radial derivatives of the even scalars,
angular magnetic three-form contribution to null stress, and radial momentum
vanish at the axis. The sigma velocity need not vanish. I corrected this omission in
the first version of the independent check and repeated all 32 runs. The axis
residuals changed. Every trajectory and all six scores stayed identical. The
largest corrected incoming discrepancy in H was 8.05·10⁻⁸ or less, below 10⁻⁵.

## Incoming tests on D

Use the [earlier shell](incoming_neck.md). Now both fields start inward in the
principal part. With f the compact scalar profile, set φ = f and Π = ±m R³ f,
and differentiate each whole profile for its initial velocity. In particular the
electric derivative includes 3 R_x/R. Let p = κ [φ_x² + Π_x²/(m²R⁶)].
The added energy density in conformal constraint units is

    p + κ N² [μ² φ² + (Π−hφ)²/R⁶]/2.

Use the actual p in the momentum constraint and adjust the second magnetic field
and exterior motion as in #457. Its flux integral is restored to within 2·10⁻²⁰.
Each primary pulse has initial integrated packet energy 2.453119606·10⁻⁸ in
these units, with the WR³ weight. Phase changes the electric square on the
initial slice. Matching the integral changes the amplitudes to 0.003367 and
0.003344. The inward momentum integrals are 2.4300 and 2.3967 times 10⁻⁸.
These are overlapping channels in the same shell, with different local stresses.
This experiment does not address head-on collisions of separated shells.

Times are measured by the axis clock divided by its initial lapse. On D the
lapse is 0.54455. The peak phase contrast occurs at u = 0.45. At that time,
subtracting negative electric phase from positive,

    ΔC = ΔH/2 − 2ΔE/3
       = −0.000041751 − 0.000294295.

Thus 87.6% of this particular difference comes from the Weyl term in this
decomposition. This fraction is exploratory. The two terms follow from the
same metric. The fraction varies with time. Neither phase defocuses more throughout.
Simpson integration of ΔC over the encounter gives −0.182 times the integral of
|ΔC|. The split gives no separate source of energy. On refinement the maximum
change of the phase difference is 3.83·10⁻¹¹. The #457 original velocity-only
electric starts have peak contrasts 0.00020144 and 0.00020147 under magnetic
and metric compensation. Those starts have equal stress between signs.

**Two different initial geometries.** The [#456 pair](flux_activation.md)
already excites a shallow neck. Both time directions start at an inflection in
the tip radius. Let j = ∂³τ log R there. Initially the geometry is stationary,
so ∂τ A = b² j. The scalar equation gives ∂τ H = −2 b² j, hence
∂τ E = 3 b² j/2. These identities concern that launch only. Replaying its two
signs at 24 and 48 modes gives the following unscaled contractions at equal
proper time τ = 0.01. Zero crossings are interpolated on the axis clock.

| Sign of Π | H/b² | E/b² | C/b² | First zero of C |
|---|---:|---:|---:|---:|
| + | 336.430 | 249.112 | 2.140 | 0.007956 |
| − | 329.526 | 254.240 | −4.731 | 0.017044 |

The signs are time reversals up to joint field reversal. The registered weak pulses reach
an initially quiet neck where C starts near −0.833. The measured shifts are too
small to cross zero. The peak contrast is 0.0404% of the magnitude at rest. No change of topology is involved.

**Strength matters.** The [review](https://github.com/davidmdrpi/geometrodynamics/pull/459#pullrequestreview-6568559391)
found a sign switch on D with the same profile at 175 times the registered energy.
It reports maxima of about +0.016 and −0.012 and a positive interval of about
0.006 for the plus phase. This exploratory interval is shorter than P2 requires.
The weak test gives no upper bound on stronger launches.

## A prediction about a later radius

For four [loaded cases](loaded_space.md) use their actual adjusted fluxes and
constraint solves. T is the exchange time for that space. Integrate −C in u/T
over the first quarter. Compare to the mean log(R_tip/b) in the last quarter.
Each entry subtracts phase π/2 from phase zero. The control uses the early
mean log radius. The last two columns are means, not changes from launch.

| Space | Nodes | Early integral gap | Early radius gap | Later radius gap |
|---|---|---:|---:|---:|
| R3 | 40, 48 | +3.0432·10⁻⁶ | +2.0698·10⁻⁶ | −1.5401·10⁻⁶ |
| L1 | 40, 48 | −3.8397·10⁻⁶ | +5.4408·10⁻⁵ | −2.9226·10⁻⁴ |
| K4 | 56, 64 | +3.2604·10⁻⁷ | +1.3233·10⁻⁶ | −1.9015·10⁻⁴ |
| K5 | 56, 64 | −4.1078·10⁻⁶ | −1.5489·10⁻⁵ | +2.1967·10⁻⁴ |

R3 alone refutes P5 on the original grids. The changes of its first and last
gaps on refinement are 5.1·10⁻¹⁰ and 1.9·10⁻¹⁰. The independent curvature check
exceeded 10⁻⁴ on K4 at 40 and 48 nodes and K5 at 40 nodes. The last two rows
are follow-up refinements, kept separate in the archive. On those four extra
grids the checks pass. The original K4 discrepancies in H were 7.44·10⁻⁴ and
1.05·10⁻⁴, falling to 8.07·10⁻⁵ and 1.08·10⁻⁵ on refinement. K5 went from
1.89·10⁻⁴ and 7.19·10⁻⁵ to 2.28·10⁻⁵ and 9.39·10⁻⁶. All four spaces reverse the early radius ordering. That
observation is exploratory. These short runs test phase ordering within a space.
They do not predict the known long-time survival labels. The window matters.
For example, on K4 at 64 nodes, moving the early endpoint from 0.20 through 0.25
to 0.30 changes the integral gap from −4.93 to +3.26 to −6.03 in units of 10⁻⁷.
Only the middle endpoint was registered.

## One gravitational shape mode

The tensor test uses the degree-two transverse traceless harmonic on the unit S³.
Identify S³ with unit quaternions and take diag(1,−1/2,−1/2) in each of the
left and right invariant orthonormal frames. Average the tensors. Reflection
q ↦ −q̄ exchanges them, so the great sphere Re(q)=0 stays totally geodesic.
At q=i the normal eigenvalue is 1 and both tangential ones are −1/2.
The invariant tensors have zero divergence by antisymmetry of the connection,
and rough Laplacian eigenvalue −6 (the spin-two rotation Casimir).

For angular metric perturbation 2ε R² h Tᵢⱼ, the trace-free mixed Einstein
equation on the evolving solution is

    h_tt = h_xx + (log WR³)_x h_x − (log WR³)_t h_t
           − exp(2S) (8 + 2F sin²χ) h/R².

Here 8 = 6 + 2 is the tensor curvature term as in
[Kodama and Ishibashi, §5.1](https://arxiv.org/abs/hep-th/0305147).
The circle adds its weight W in the divergence. The mixed angular sigma stress
F sin²χ δⁱⱼ/R² varies by −2ε F sin²χ h Tⁱⱼ/R² because its covariant angular
gradient product is fixed. The volume variation vanishes and isotropic mixed
stresses have no tensor part. The scalar and momentum constraints have no
first-order tensor source. At q=i the two angular lengths change by −εh/2,
giving the following correction at the axis.

    δC = ε b² exp(−2S) [h_tt + h_xx + 2(V_t−S_t) h_t].

Launch h=1 and h_t=0. The maximum sampled |εh| is 0.001132. At the round peak
the contrasts for ε = −0.001 and +0.001 are −0.000335989 and −0.000336102.
The common shift of C is much larger than the change in contrast. The tensor
correction on an individual trace reaches 0.01664, nearly six times the peak
change due to the round packet. Cancellation between phases protects the
contrast here. This is linear response in one harmonic at a specified direction. No bound on
second-order feedback, scalar shape modes or long-term stability follows.

## Numerical record

The static Taylor inputs are sampled at ℓ/b = 3·10⁻⁵, the background solver cutoff.
Moving the sample to twice that distance changes either scaled background term by
less than 8·10⁻⁹ across the five spaces. Solving D again with half the cutoff and a
tighter tolerance changes them by less than 2·10⁻¹². These are sensitivity checks.
The [records](../experiments/induced_null/traces.jsonl) give the trajectories
on the common clocks defined in the [protocol](induced_null_protocol.md).
Incoming errors are maxima of b² times the Hamiltonian and momentum residuals,
axis mismatch and absolute H discrepancy. Loaded errors are the maximum spatial
median of b² times absolute Hamiltonian, axis mismatch, absolute H discrepancy
and maximum b² times absolute momentum. All are sampled checks. See the
[scores](../experiments/induced_null/results.json) and [controls](../experiments/induced_null/checks.json).

Run from the repository root. The first command only rescores. The second runs
all 32 evolutions or paired evolutions plus the unscored checks.

```bash
python -m experiments.induced_null.probe
OPENBLAS_NUM_THREADS=1 python -m experiments.induced_null.probe --output /tmp/induced-replay --workers 2
python -m pytest -q tests/test_induced_null.py
python -m experiments.induced_null.plot
```

For a radial angular bundle the round four-dimensional section has zero shear
and area proportional to R². The full six-dimensional angular bundle has area
proportional to WR³ and a caustic at the pole. A bundle launched with parallel
rays has different initial optical data. Its Jacobi fields can be propagated
through the encounter to measure both shear and expansion.
The integral here samples successive rays at one worldline.
