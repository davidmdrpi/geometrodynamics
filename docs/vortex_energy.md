# How far can we propagate the launch error?

Both original **numerical** launches reach the inward b/2 slice using a
weighted Galerkin solver on the closed space. Halving the time ceiling
and doubling the spatial dissipation separately leave all twelve
degree-four and degree-six fits inside the widest [#447 bounds](vortex_launch.md).
There is a positive energy estimate for the coupled error. Its
interval evaluation covers only an initial segment of the finite
system. The continuum implication from launch to b/2 remains open.

[Protocol](vortex_energy_protocol.md) · [Spatial solver](../geometrodynamics/waves/vortex_energy.py) ·
[First interval calculation](../experiments/vortex_energy/bound.py) ·
[Transfer](../experiments/vortex_energy/handoff.py)

## Wave operator and boundary work

Use the static conformal coordinate dx = dℓ/N, θ = πx/(2x_max).
Let s,w,r denote the logarithmic perturbations of lapse, circle
and sphere. Use Q = s+3r, Z = w+3r, then r and the five unchanged
matter perturbations χ, A, g, φ, Π of Packet. Write Y for this vector
and P = WR³ for the unperturbed volume factor. Direct substitution gives

    Y_tt = h⁻¹ (h Y_x)_x + F(Y,Y_x,Y_t)
    h = (1, P², P, P, W²P, W²P, P, W/R³).

For example, write u = W_x/W and l = R_x/R on the background.
The linear derivative terms in the w,r equations are
(u+3l)w_x + u Z_x and (u+3l)r_x + l Z_x. In Z they give
2(u+3l)Z_x. In Q all u terms cancel, leaving 12l r_x. This is
why the transformation precedes discretization. F contains all
remaining terms including the winding force. The alternative used
in the successful transfers takes h = sin(θ)^p with
p = (0,2,1,1,3,3,1,1). Add the difference of logarithmic derivatives
times Y_x to F. These are the same differential equations with
different finite projections.

Each field uses n cosines of frequency 2j, except χ and A which use
2j+1, starting with j = 0. At the equator each field has either
zero derivative or zero value and velocity. At the tip all derivatives
vanish. Thus the surface work vanishes. This does not impose elementary
flatness Q(0)=Z(0), which must be monitored separately.

Use 3n positive Gauss–Legendre weights multiplied by h and the
coordinate Jacobian in the diagonal H. With T and D the value and
x-derivative tables, form M = TᵀHT and A = DᵀHD. The modal equation is

    M y'' + A y + GᵀG y' = TᵀH F(Ty,Dy,Ty').

For M-orthonormal eigenvectors V of A relative to M, use
G = diag(√σ) VᵀM with σ_j = γ (λ_j/λ_max)^12 within each field.
This is extra spatial viscosity. It must count in any consistency
estimate against the undamped equations. With v = y',

    d/dt (vᵀMv + yᵀAy)/2 = (Tv)ᵀH F − |Gv|².

This identity holds even with inexact quadrature. The pointwise
nonlinearities need no discrete product rule. It gives an
energy-stable wave discretization with explicitly accounted source
work. It neither makes that work negative nor changes the opposite
signs of the physical slow-mode energies.

## What spatial refinement did

[Spatial spectra](../experiments/vortex_energy/spectra.json) use both
time roots in the undamped calculation and the full first-order
matrix with viscosity. Entries are the largest real parts, before
any time integrator.

| n | Volume weights, γ=0 | Volume, γ=5 | Sine, γ=0 | Sine, γ=5 | Sine, γ=10 |
|---:|---:|---:|---:|---:|---:|
| 64 | 0.4634 | 8.88e−7 | 2.369 | 0.819 | 0.125 |
| 96 | 0.2774 | 4.87e−10 | 2.315 | 0.217 | 0.0482 |
| 128 | 0.1061 | 1.31e−10 | 2.287 | 0.0268 | 0.0220 |

The high branch survives undamped. In particular the 128-mode
transfer scheme still has a growing root near 224i even at γ=5.
Both slow frequencies survive near 0.0273097 and 0.0599280.
Eigenvalues alone give no norm bound on the nonnormal evolution.

## Propagated error

The following test works for a finite Galerkin trajectory with an
optional additional force bounded in the dual mass norm. It uses
no linearization of the matter. For each field use

    E_i² = |e'_i|²_M + |e_i|²_(A+M)

where e is the error relative to a twice differentiable comparison
path p. Positive mass on position controls the constant modes.
Subtract the equations, multiply by e' and use the wave identity.
The map TᵀH from nodal forces to weak forces has norm one from
H to M⁻¹ by orthogonal projection. Consequently, with F₀ the source
at the start of the comparison path,

    E'_i ≤ E_i + |M p'' + A p + GᵀG p' − TᵀH F₀|_(M⁻¹)
                + |F(exact) − F₀|_H + b_i.

Here and below the right side is per field. The upper right derivative
at zero obeys the same estimate. b_i covers external weak residuals.
To use this for a projection z of a smooth exact solution, b_i must
bound the norm of

    M z'' + A z + GᵀG z' − TᵀH F(Tz,Dz,Tz').

This includes the omitted spatial tail in the nonlinear force,
coordinate and background error, viscosity and quadrature. A separate
bound on the difference between the full field and its projection is
also required. Setting b=0 below selects the exact finite ODE.

### A computable bootstrap

On each slab of duration τ use p = q + tv + t²a/2, where a is the
numerically proposed acceleration. Compute the three coefficients
of the weak residual with F₀ fixed. Bound their dual norms separately,
including any inaccuracy in a. For a proposed vector R bounding all
E_i, enclose the values and derivatives of p on the slab and enlarge
each nodal interval using the corresponding row norm of T or D in
the dual position or velocity metric. Also carry a bound S on |e|_M.
Since |e|_M ≤ S_in + τR, intersect the position and derivative
estimates with those obtained from this second bound. Evaluate the
same source on the resulting intervals. Denote the last three terms
in the inequality by their uniform upper bound B(R).

    E_in + τ (R + B(R)) < R     componentwise

suffices by first exit and finite-dimensional continuation. The left
side bounds the endpoint. Add the norm of the restart rounding jump
before the next step. No error is reset. At the requested endpoint
also add the distance to the actual DOP853 output, evaluated by dense
output if necessary. Its accuracy is not assumed.

[Interval kernel](../experiments/vortex_energy/interval.py) and
[results](../experiments/vortex_energy/bounds.json) treat the computed
binary64 T,D,H,G and sampled background coefficients as exact inputs.
M,A and the damping form in the proof are their mathematical Gram
products. The proof does not assume the stored floating-point inverse,
damping matrix or eigenvectors are exact. For each metric J take a
numerical inverse Cholesky factor B, then check by interval products
that every absolute row sum of BᵀJB−I is below 0.01. Hence B is
invertible and |f|_(J⁻¹) ≤ 1.006 |Bᵀf|. This supplies all dual and
evaluation bounds.

Arithmetic assumes IEEE binary64 nearest rounding, gradual underflow,
correctly rounded square root and ordinary binary64 dot products
(possibly fused, no reduced precision or fast matrix algorithms).
Scalar endpoints expand by one representable number. For dot products
of length at most 2048, the standard relative bound on the absolute
product sum is below 5e−13. The kernel expands about lower endpoints,
allows 1e−10 times the absolute sum for the central product, inflates
the two variation products by 1e−9 and adds 1e−300 for underflow.
The exponential uses degree 13 on |x| ≤ 1/8. Sine and cosine use
degrees 35 and 34 on |x| ≤ 4 with the unit derivative bound for
extension from the left endpoint. Out-of-range arguments reject a slab.

### Measured reach of the estimate

Start with an allowed energy error of 10⁻¹⁴ per field about the
computed modal input. This includes the input itself. It is **not**
an estimate for the distance to the #447 constrained solution.
For sine weights, n=128, γ=5 and the original numerical inputs, the
following are upper bounds on the Euclidean norm of the eight endpoint
energy errors. Each row restarts at launch with the indicated subdivision.

| Endpoint | Slabs | Phase 0 | Phase π/2 |
|---:|---:|---:|---:|
| 1/2048 | 16 | 2.43e−7 | 2.46e−7 |
| 0.012 (binary64) | 64 | 6.10e−5 | 6.15e−5 |
| 1/32 | 128 | 0.00218 | 0.00220 |

The last row uses steps of 1/4096. Continuing the same test, both
phases first reject the slab starting at 200/4096, when a local
exponential argument interval extends beyond ±1/8. The 1/32 bounds
are already large, mostly in Q. The 0.00220 here has different units
from a normalized constraint or a coefficient tolerance. Increasing
the allowed exponential range alone would not restore precision.
With volume weights and sampled Fourier launches at 96 and 128 modes
the same short check at 1/2048 gives less than 2.43e−7 in each case.

## Numerical transfer and failed controls

[Driver](../experiments/vortex_energy/run.py) · [Sampling failures](../experiments/vortex_energy/sampling.json) ·
[Accepted runs and fits](../experiments/vortex_energy/handoff.json) ·
[Combined interval check](../experiments/vortex_energy/combined.json)

Keep the negative speed branch and packet action 0.01b³. For the
originals, evaluate the 96 and 128 node Packet.launch polynomials on
4n midpoint angles and project onto the retained cosines. For the
smooth inputs, sample the #447 numerical integral iteration at those
angles by cubic spline and use reflected cosine transforms. Both
transfer perturbations onto the numerical static background. The
coordinate map uses Simpson integration on 16,384 subintervals and
cubic interpolation. Evolve all eight fields by DOP853 with relative
and absolute tolerances 10⁻⁹ and 10⁻¹³. There is no added time filter.

Monitor both constraints on 2n independent midpoint angles using
Packet and the exact derivatives of the retained cosine expansion.
Use composite interpolatory midpoint quadrature in blocks of eight
for both integrated checks. Evaluate the axis directly. Test launch,
accepted time nodes and the inward 6b crossing from dense output.
Keep the [same thresholds](../experiments/closure_ledger/vortex_opening_probe.py)
of 10⁻⁶ for b²-scaled Hamiltonian and momentum, axis difference and
rate, and 0.02 for the two normalized energies. These are sampled
diagnostics. A failed run can continue for diagnosis but cannot seed
the patch. The quadrature, radial nodes and time sampling differ
from the earlier checks.

The choices of coordinate, viscosity, weights and resolution were
exploratory. An initial pilot with a mistaken reflection of the
launch array was discarded and corrected. With volume weights and
γ=5 the direct samples failed around t=1.53. The first phase-zero
momentum spike persisted on halving the time cap. Constraining
accelerations by mass projection onto Q(0)=Z(0) worsened the
Hamiltonian drift. Even with the original numerical inputs the
volume-weighted scheme at 96 and 128 modes first failed at about
38.48 and 35.45 respectively. With sine weights and γ=1 the original
128-mode runs failed near 10.8. Small linear growth alone is a poor
guide to the size of the nonlinear constraint errors.

For the accepted runs use sine weights and 128 modes for **both**
launches. At the inward 6b crossing evaluate the cosines directly
on the existing fine patch. Keep its independent checks through b/2
and the #447 clock convention. Each row gives the two crossing times
and the worst scaled constraints over both incoming trajectories.

| Time cap | γ | Time at 6b, phase 0 | Time at 6b, phase π/2 | Hamiltonian | Momentum |
|---:|---:|---:|---:|---:|---:|
| 0.012 | 5 | 38.49472631464 | 38.06794031146 | 1.59e−10 | 7.70e−9 |
| 0.006 | 5 | 38.49472631440 | 38.06794031134 | 2.99e−10 | 7.92e−9 |
| 0.012 | 10 | 38.49472631445 | 38.06794031137 | 2.24e−10 | 7.43e−9 |

The axis and rate errors stay below 1.01e−10 and 2.72e−9.
The two energy diagnostics stay below 0.00151 and 0.000695.
Every fit passes the #445 correction check and lies inside the
**already padded** #447 hull including its sampling controls. We
also recomputed the interval test after including the new fits in
the hull construction. At both step sizes the intermediate ratio
is below 0.975 and entry below 0.993. The inclusion statement is
about fitted polynomials. It does not enclose the fit residual or
prove an analytic tail for a numerical solution.

Now change only the input construction to the direct smooth samples
with the same 128 modes, sine weights, γ=5 and cap 0.012. Both fail
at about **t=1.527**. Peak momentum residuals are 6.84e−6 and
6.89e−6 or less, both over six times the limit. The [review](https://github.com/davidmdrpi/geometrodynamics/pull/448#discussion_r5076328470)
identified the inconsistent background subtraction. The smooth
launch compensates for the Fourier background's Hamiltonian defect,
but the perturbation solver treats the reference as an exact equilibrium.
In the reviewer's control, omitting C₀ and δ from the launch suppressed
the spike. Dropping the momentum residual alone left it in place.
The first control changes the constrained slice. To evolve the #447
prescription, keep that compensation and restore the background terms
in the equations and diagnostics.

## Remaining gap

The [follow-up](vortex_background.md) restores the missing background
terms and resolves the first constraint spike numerically. The residual
of the continuum projection still needs a bound. A longer
propagation test needs a sharper treatment of the linearized source
than independent interval ranges, for example evolving its coupled
linear part and bounding the nonlinear remainder. Even a successful
finite trajectory needs the continuum tail, crossing-time error,
transfer to the moving patch and control of the analytic coefficients
on its disk before the reversal theorem can apply.

## Reproduction

Run at the repository root. Long replays can vary with floating-point
linear algebra. The two stress runs intentionally raise on loss of
the bound.

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -m experiments.vortex_energy.run
python -m experiments.vortex_energy.run --sine
python -m experiments.vortex_energy.run --sine --damping 10
python -m experiments.vortex_energy.bound
for phase in 0 1; do
  python -m experiments.vortex_energy.run --phase "$phase"
  python -m experiments.vortex_energy.run --phase "$phase" --sine --n 128
  python -m experiments.vortex_energy.handoff --phase "$phase"
  python -m experiments.vortex_energy.handoff --phase "$phase" --step .006
  python -m experiments.vortex_energy.handoff --phase "$phase" --damping 10
done
python -m experiments.vortex_energy.handoff --verify experiments/vortex_energy/handoff.json
python -m pytest -q tests/test_vortex_energy.py
python -m experiments.vortex_energy.bound --stress 0
python -m experiments.vortex_energy.bound --stress 1
```
