# What can be validated from the packet launch?

[Protocol](vortex_launch_protocol.md) · [Initial data](../experiments/vortex_launch/data.json) ·
[Interval check](../experiments/vortex_launch/initial.cpp) ·
[Contraction](../experiments/vortex_launch/certificate.py) ·
[Replay](../experiments/vortex_launch/replay.py) · [Tests](../tests/test_vortex_launch.py)

**The original time-zero to b/2 evolution remains unverified.** We can
now give two smooth closed launches with exact constraints, starting from
the free fields of the two fine numerical launches. We also found that
the original time integrator fails the registered half-step test and
the original [#446](vortex_enclosure.md) target intervals are too narrow
to include all the new numerical transfers. Wider intervals still
certify one reversal and collapse **starting at b/2**.

| Part of the argument | Status |
| --- | --- |
| Smooth closed constraint solve at t = 0 | Computer-assisted for the two specified Fourier inputs |
| Identification with the ideal packet and static equilibrium | Numerical approximation |
| Whole-space evolution and local patch to b/2 | Numerical only, sensitive to time discretization |
| Analytic tail of the actual evolved slice | Open |
| Continuation from the enlarged low intervals with the #445 tail and constraints | Both phases pass on both time meshes |

## Which launch?

Keep the [original prescription](vortex_packet.md) with J/b³ = 0.01,
the two quadratures, empty dressed detector and negative compensating
velocity. Take the slow direction from 96 nodes at phase zero and 128
at π/2. The packet basis has 56 modes. A smooth continuum input needs
more specification than the arrays passed to the original integrator.

* The background interpolator clamps below ℓ = 3 × 10⁻⁶. Taken literally
  W there is positive even at zero. This is a numerical cutoff.
* The nonconstant packet polynomial in asinh²(ℓ/b) satisfies the
  Neumann condition at the equator E. Its literal reflection cannot
  be smooth to all orders. Otherwise all odd derivatives vanish there.
  Real analyticity then forces even symmetry about E on the whole real
  line. Even symmetry about zero gives period 2E, impossible for an
  unbounded polynomial in asinh². This applies to the displacement or
  the prescribed scalar momentum profile, according to phase.

These facts concern literal interpolants. They do not exclude a regular
continuum mode or a finite-regularity evolution. We use an explicit
[Fourier lift](../experiments/vortex_launch/freeze.py) to fix the input
unambiguously. Put θ = ωℓ, ω = π/(2E). Sample 4,096 half-cell points,
reflect across the equator and retain frequencies through 240. The
stored decimals define the new free data exactly. No exact static
background, eigenmode, packet action or detector projection is assumed
after this projection. In particular the resulting magnetic flux is
defined by integrating the prescribed field.

The five base rows represent log N, log(ωW/sin θ), log R, χ−π/2 and
g/sin θ. Odd reflection uses odd cosine frequencies for χ−π/2 and
even reflection uses even frequencies. Set the constant of the second
row so W has unit proper derivative at zero. Write f for six slow
velocity profiles in the [original regular variables](two_flux_evolution.md).
Use odd reflection for fχ and fz, and set the constant of f_s to give
f_s(0) = f_w(0). The two packet rows prescribe either (φ,0) or the
canonical rates (p,bₑ) in background units. Set Π = 0 initially. At
phase π/2 take φ = 0 exactly. Use κ = 3/16, Q² = 0.00007, h² = 8Q²,
μ = 2.25 and the exact decimal couplings in the verifier. The magnetic
field is B = 0.005335967691207192/(NR³), with Aθ,ℓ = BW.

## Solving both constraints on the full closed slice

Use dx = dℓ/N from the uncorrected background. Primes denote x
derivatives. Write a = (log N)′, P = WR³, D = P′/P, L = f_w+3f_r,
V = Λ + U(g), H = 4Q²/R⁶. All these quantities refer to the prescribed
background. Correct the three log metric positions by the same ψ.
Use conformal-time velocities

    (S_t, U_t, V_t) = λ (f_s+u, f_w+u, f_r+u)
    (χ_t, Aθ,t, g_t) = λ (fχ, W²fz, Wfg).

Here U_t and V_t stand for log circle and log sphere rates. Keep
packet momenta fixed, giving φ_t = p exp(−4ψ), Π_t = bₑ exp(2ψ)
in the velocity quadrature and zero velocities otherwise. Thus the
packet contributes no momentum density at either phase.

Let C₀ be the full Hamiltonian constraint with no velocities or packet,
before correction. Let M₀ be the momentum constraint with the unit
direction f and zero corrections. Keep both residuals, including the
nonzero static error. The momentum equation becomes

    u′ − (a+ψ′)u = M₀/4 + ψ′ f_s − (exp(−2ψ)−1) NBWfz/4.

Solve from u = 0 at the equator with integrating factor exp(−ψ)/N.
In particular no interior equation needs to be dropped. For the
Hamiltonian define

    A = (f_s+u)(L+4u) + 3(f_r+u)(f_w+f_r+2u)
        − [F fχ² + exp(−2ψ)(Wfz)² + (Wfg)²]/2
    δ = N²(−2V+2H+B²) − 4(a′+Da)
    r(t) = exp(t)−1−t
    Y = C₀ + δψ − 6ψ′² − N²[V r(2ψ) + H r(−4ψ)/2 + B² r(−2ψ)/2] − Eψ.

Eψ is the positive packet cost. With the common prefactor κ/2 removed
its two alternatives are

    φ′² + N²[μ exp(2ψ) + h² exp(−4ψ)/R⁶] φ²
    exp(−8ψ)p² + exp(−2ψ)bₑ²/(m²R⁶).

The spatial derivative terms from the common correction are
−4ψ″ − 4(D−a)ψ′ − 6ψ′². Completing the divergence gives the exact
constraint

    4(P N z)′ = P(Y + λ² A),     z = (ψ/N)′.

For a trial continuous z set ψ/N to its integral from the equator,
solve for u, then set λ² = −〈Y〉/〈A〉, where brackets are averages
with weight P dx. Choose the negative root. The new z is the integral
of the right side from the axis divided by 4PN. The numerator vanishes
at the equator by construction and vanishes quadratically at the
axis. This is a map of one continuous function. The shooting parameter
and both endpoint conditions are determined inside it.

### Uniform bounds

The [spatial certificate](../experiments/vortex_launch/bounds.json)
uses 2,048 equal cells in ℓ. It evaluates the full constraint identities
with the degree-eight interval arithmetic of [#446](vortex_enclosure.md).
Each Fourier mode uses its Taylor expansion on the cell through degree
seven with the eighth derivative bounded by the appropriate frequency
power. At left endpoints reduce by integer quadrants, then use sine
and cosine Taylor polynomials of degrees 27 and 26 on [0,π/2] with
error below 10⁻²¹. For cos(2χ−π) divide the argument by eight, use
degree 20 with error below 10⁻²⁶ on [−1/2,1/2] and double three times.
Take π between the widened endpoints of the binary64 approximation.
All claims about the computation have the same arithmetic assumptions
as #446.

The apparently singular cotangent terms are finite polynomials. For
positive j use

    cot θ sin(2jθ) = 1 + cos(2jθ) + 2 Σ₀<ᵢ<ⱼ cos(2iθ)
    cot θ [cos(2jθ)−1] = −sin(2jθ) − 2 Σ₀<ᵢ<ⱼ sin(2iθ).

For a function f write I(f) for the integral of Pf from zero to x
divided by PN, without the factor four. Use cell ranges for the
integrals with dx = dℓ/N, including a partial last cell. On the first
cell cancel the sine by sin θ′/sin θ ≤ 1 for 0 ≤ θ′ ≤ θ. Elsewhere
use the left endpoint sine for the denominator.

| Uniform quantity | Bound for both phases |
| --- | ---: |
| x length, N, 1/N, |a| | 1.75, 1.01, 1.84, 2.35 |
| N² times |V|, H, B² respectively | 0.03, 84, 29 |
| |C₀|, |δ|, |M₀| | 2 × 10⁻⁸, 4 × 10⁻⁸, 4 × 10⁻⁸ |
| |Wfz|, |NBWfz|, |f_s|, |4(f_s+L)| | 1, 2, 0.75, 12 |
| 〈A₀〉 at ψ=u=0 | [0.113, 0.115] |
| I(1), I(|A₀|) using pointwise absolute value | 0.7, 0.25 |
| E₀ | 0.000061 |

Take reference squared speeds c = 36830 or 37545 times 10⁻⁹.
For R₀ = C₀+cA₀−E₀ the absolute mean is below 1.8 × 10⁻⁸ and
the supremum of |I(R₀)| below 5.4 × 10⁻⁶. Retaining this cancellation
is useful.

[Exact rational arithmetic](../experiments/vortex_launch/certificate.py)
checks the following calculation. On the sup ball X = 2 × 10⁻⁶ in z,
ψ and ψ′ have Lipschitz constants 1.8 and 5.5 since ψ′ = Nz+aψ.
All correction exponentials are below e = 1.001. In the momentum
integral the factor outside the source is bounded, including integration
length, by 1.75 · 1.01 · 1.84 · e. The source Lipschitz constant is at
most 0.75 · 5.5 + e · 1.8 and the zero-input cost at most 10⁻⁸.
Differentiating the integrating factor costs another 2 · 1.8 times
the source bound. This gives |u| < 3.87 × 10⁻⁵.

The change in A costs at most 12|u|+10|u|²+1.8eX. The change in Y
is bounded by lX+qX² with

    l = 1.8 (4 × 10⁻⁸ + 8e · 0.000061)
    q = 6 · 5.5² + e · 1.8² (2 · 0.03 + 4 · 84 + 29).

Use the corresponding differentiated bounds for differences. In
particular if α bounds the A change and ε the sum of the Y change
and cα, then

    |λ²−c| ≤ (1.8 × 10⁻⁸ + ε)/(0.113−α)
    ||new z|| ≤ [5.4 × 10⁻⁶ + 0.7 ε + (0.25 + 0.7 α)|λ²−c|]/4.

The denominator and both squared speeds stay positive. Differencing
the quotient gives an image radius below **1.379 × 10⁻⁶** and a
Lipschitz constant below **0.0112**. This proves existence and
uniqueness on the ball for the specified free profiles and branch.

The solution is analytic locally. At zero P is x times a nonvanishing
even analytic factor. With λ and the central ψ,u fixed, the local
integral equations for ψ,u,z contract on a sufficiently small complex
disk. Every integral gains one radius, including the z equation since
the numerator gains two before division by P. The map preserves
even ψ,u and odd z. Ordinary analytic ODE uniqueness applies away
from zero. Equatorial reflection follows from ψ′ = z = 0 there,
the prescribed parities and uniqueness. Reflect the Maxwell potential
about its equatorial value as in #445. The unit winding, regular axis
and closed reflection are preserved.

## Numerical attempt to propagate the launches

[Integral iteration](../experiments/vortex_launch/compare.py) ·
[Initial comparison](../experiments/vortex_launch/comparison.json) ·
[Refined transfers and enclosures](../experiments/vortex_launch/replay.json)

We compared nine numerical iterations on 8,192 proper-coordinate
subintervals with the original Packet.launch on its nodes. The largest
absolute differences in **perturbation variables** were below 1.12 × 10⁻¹²
in positions and 4.0 × 10⁻⁸ in velocities. The largest velocity difference
was in the regular Maxwell variable. The numerical negative speeds were
−0.00606870 and −0.00612733. This compares deviations on their respective
backgrounds. It does not enclose differences of the absolute metric or
the error of a continuum eigenmode. A test also differentiates the
reconstructed fields and uses the separate absolute constraints of #445.
It exposed a missing factor N in the numerical derivative of ψ. The
correct expression is ψ′ = Nz + aψ. The affected comparisons were rerun.

### Plain refinement failed

Keep the two original numerical launches. Halve both the Radau IIA
maximum time step and the explicit ceiling before the patch. The same
iteration check as #445 stops both runs in the implicit stage. The final
acceleration corrections were 2.44 × 10⁻⁹ and 3.66 × 10⁻⁹ against
2 × 10⁻⁹. Even allowing 2 × 10⁻⁸ in exploratory retries led to failures
at 2.34 × 10⁻⁷ and 2.72 × 10⁻⁸. All subsequent tests keep the original
tolerances.

A diagnostic explains why time refinement alone is unsafe. For each
eigenvalue of the initial acceleration matrix L, take both square roots
s. At time step h the linear amplification is

    R(z) = (1 + 2z/5 + z²/20)/(1 − 3z/5 + 3z²/20 − z³/60),   z = hs.

| Phase | Nodes | Half step | Worst s at half step | log₁₀ gain to incoming checkpoint |
| --- | ---: | ---: | ---: | ---: |
| 0 | 96 | 0.014496 | 2.027 + 120.65i | 25.79 |
| π/2 | 128 | 0.010498 | 1.828 + 157.54i | 22.68 |

At the original steps the largest gain rounds to one. This is a
linearized, finite-matrix calculation. It neither bounds a nonnormal
propagator nor identifies a physical instability.

### Exploratory damping control

A Chebyshev filter on the state failed the phase-zero incoming
constraint gate. Filtering the full state using the matrix L failed
a momentum check for each phase. We then applied the correction to
the acceleration and its time derivative, leaving stationary states
unchanged. For τ = 0.65h and B = −τ²L(I−τ²L)⁻¹ form

    F = τ²(2I−B⁶) B⁵ (I−B).

After each implicit step add F times acceleration to position and F
times jerk to velocity. Compute jerk by a complex directional derivative
along (velocity, acceleration). On the static linearization this multiplies
R by (1−B⁶)². The extra term is order h¹² at fixed spatial resolution.
The largest linear eigenvalue gain again rounds to one. This was chosen
after seeing failures. No estimate for the discarded continuum signal
follows from this filter.

Both **original** launches now pass all inherited checks down to b/2.
Use the unchanged local solver and clock convention. The stored time in
the [96](../experiments/vortex_launch/b96.json) and
[128](../experiments/vortex_launch/b128.json) transfers is the incoming
6b patch time. The local event is at b/2. Here are the amounts by which
the fits extend beyond the registered target. The same independent
correction allowance as #446 is included on the new fits.

| Phase | Degree | Misses in normalized z coefficients, rounded up |
| --- | ---: | --- |
| 0 | 4 | φ₀ 7.31 × 10⁻⁸, Π₀ 1.25 × 10⁻⁷, qΠ,₁ 2.31 × 10⁻⁷, vφ,₀ 3.87 × 10⁻⁸ |
| 0 | 6 | Same bounds plus L₁ 7.94 × 10⁻¹⁰ |
| π/2 | 4 | φ₀ 1.87 × 10⁻⁹, L₁ 7.86 × 10⁻⁹, vχ,₁ 1.05 × 10⁻⁹ |
| π/2 | 6 | φ₀ 1.87 × 10⁻⁹ |

A miss measures sensitivity of the target. It does not establish where
the continuum packet lies. After recording the misses we formed a
second hull per phase containing the four earlier and two new fits,
with the same padding rule. Each new frozen polynomial passes the #445
initial correction. At both #446 step sizes the combined hull passes.
All intermediate ratios are below 0.975 and all low entry ratios below
0.993. Reversal is enclosed in [2.80520, 2.80607] × 10⁻⁵ b and
[9.40406, 9.40705] × 10⁻⁶ b respectively. For application to any other
slice, constraints, regularity and the initial tail from degree five
onwards are still required.

### Continuum-to-grid sampling control

As a separate test, sample the numerical integral solution for the
smooth free data on the launch grid. Keep the old background in the
evolution code. This transfers only the perturbation variables. At
phase zero the half-step damped replay passes. At π/2 direct sampling
fails the incoming momentum test at 1.98 × 10⁻⁶ against 10⁻⁶.
The original step schedule gives 1.63 × 10⁻⁶. Low-pass filtering the
initial sample in the Chebyshev basis also leaves 1.98 × 10⁻⁶.
Neither a phase comparison nor a grid projection can certify this
part of the evolution. The [later background check](vortex_background.md)
traces this spike to evolving the sampled fields with a different
background. Restoring the absolute residual removes the numerical spike.

We also apply the original grid constraint solve to the sampled
support direction with the sampled packet positions and canonical
momenta held fixed. This adjusts the common log displacement, common
velocity and speed. At 128 nodes the initial b²-scaled Hamiltonian
and momentum residuals become 1.65 × 10⁻¹⁸ and 2.22 × 10⁻¹⁷ or less.
This near-agreement with Packet.launch is expected since the grid
solver redetermines the dependent data. It does not measure errors
in the original background or propagation.

Both projected launches reached b/2. The [sampling controls](../experiments/vortex_launch/controls.json)
show that all four projected fits lie inside the enlarged hull. In
contrast the direct phase-zero sample exceeds it by 5.06 × 10⁻⁶
or less in Π₀ and also misses other bounds. We therefore repeated
the interval test with **all** successful controls included. That
larger hull still passes, with intermediate ratios below 0.975 and
entry ratios below 0.993. Its phase-zero reversal bracket widens to
[2.80518, 2.80611] × 10⁻⁵ b. There is no accepted direct π/2 sample
in that test.

## What remains

A continuum result needs a stable evolution estimate in a norm that
can bound the analytic coefficients on the incoming disk. The
numerical step filter has no such estimate. A concrete next target is
to replace the whole-space collocation derivative by a discretization
with a boundary energy identity, keeping all eight fields. First test
whether the positive-real-part high-frequency branch disappears under
spatial refinement without the time filter. Then bound the continuum
residual of an interpolated trajectory and the propagated error,
including the switch to the moving patch. The b/2 coefficient checks
must apply to that error enclosure before one can invoke #446.

## Reproduction

The protocol was committed locally before refinement. Damping, the
Fourier constraint construction and sampling controls are exploratory.
Python and a C++20 compiler with IEEE binary64 are required.
The check uses the archived free decimals. Regenerating them from
numerical eigenvectors may change the last digits.

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -m experiments.vortex_launch.freeze > /tmp/free.json
python -m experiments.vortex_launch.certificate
python -m experiments.vortex_launch.compare
python -m experiments.vortex_launch.replay
python -m experiments.vortex_launch.replay --controls
python -m experiments.vortex_launch.replay --from-launch damped
python -m experiments.vortex_launch.replay --from-launch projected
python -m pytest -q tests/test_vortex_launch.py
```

Use `--from-launch plain --phase 0` or `--phase 1` to try the failed
half-step runs. Use `--from-launch sampled` with a phase to bypass
grid projection. Failures raise and stop. Long runs and exact failure
steps depend on floating-point linear algebra. In the archives b, s
and p denote damped, directly sampled and grid-projected transfers.
The numerical driver uses the original late solver only up to b/16
to determine the clock. The subsequent bounds come from the interval
verifier.
