# A detector packet moves the circle before it transfers

[Protocol](vortex_packet_protocol.md) · [Field equations and launch](../geometrodynamics/waves/vortex_packet.py) ·
[Probe](../experiments/closure_ledger/vortex_packet_probe.py) ·
[Data](../experiments/closure_ledger/runs/20261226_vortex_packet_probe/probe.json) ·
[Tests](../tests/test_vortex_packet.py)

**One exchange survives a large change of geometry.** With the [#428](smooth_neck.md)
small packet, the circle crosses the 0.00512 log-displacement reference from
[#434](vortex_push.md) within 4.3% of the nominal exchange time. Extending these runs
to one exchange gives a detector action 0.777 to 1.040 times the initial wave action.
The physical circle radius changes by about 11.5–11.8%. The extension is exploratory.
It covers one exchange only. [Longer runs](#after-the-first-exchange) at this size
do not stay near the static space.

## Registered test

The detuned vortex background has b = 0.1, q²/b⁴ = 0.70, vortex mass times b = 3,
and second-flux tip fraction 0.520. All eight radial fields evolve. The positive
energy of the wave has to be balanced on this closed slice. We put the compensating
motion in the negative-energy slow mode and solve for its velocity together with
the local constraints. We choose no free fast mode and zero initial equatorial
displacement. The constraints allow other initial data.

Launch the lowest scalar wave with the dressed detector empty, as in #428. The
two larger actions match the scales of #428 and [#429](kept_action.md). The
background and scalar mass prescription have changed. #429 also used a mixed
initial mode for its primary test. For each action use both wave phases 0, π/2
and both signs of the circle velocity. T = 19.9968 is the half-beat time of the
**empty static** geometry. Times use the conformal coordinate, normalized by
the static equatorial clock. Stop at T or the first step reaching |δ log W| = 0.05.

| J/b³ | Initial slow excursion | Time to 0.00512 | Stop time | Detector action / J at stop |
|---|---:|---:|---:|---:|
| 0.10 | 0.703–0.7095 | 0.264–0.267 | 2.53–2.67 | 0.032–0.053 |
| 0.01 | 0.222–0.224 | 0.834–0.846 | 8.06–8.52 | 0.340–0.387 |
| 0.000001 | 0.00222–0.00224 | no crossing | T | 0.984–1.011 |

Ranges use the finer grid. All three predictions pass. Both larger packets cross
early, and the weak control stays within 0.0013 of the corresponding static
action ratio. The old 0.00512 reference was a passing **initial displacement**
in a two-mode doubling test. Here we measure displacement during a packet
launch with different initial velocities. Crossing the reference alone provides
no evidence of instability. The projected excursion is a linear diagnostic,
especially at the largest size.

## Exploratory continuations

![Circle motion and detector response over one exchange](vortex_packet.svg)

We extended the 0.01 packet to T with a 0.20 log-displacement guard. All four
launches reached T. We also tried two small actions near the crossing predicted
by the slow mode. Each extension was repeated with finer space and time steps.

| Phase | Initial circle velocity | Detector action / J at T | Packet energy / initial energy at T |
|---|---|---:|---:|
| 0 | positive | 0.7772 | 1.0039 |
| 0 | negative | 0.7988 | 0.9831 |
| π/2 | positive | 1.0400 | 1.0381 |
| π/2 | negative | 0.9247 | 0.9936 |

These are projections onto the static dressed detector at the nominal transfer
time. The detector readout can exceed one because its denominator is the
initial action and that action is not conserved. The packet energy includes
the scalar, vector and coupling, evaluated using the instantaneous metric in
the same time coordinate. It exchanges energy with gravity. A projection onto
a static mode on a moving geometry cannot establish how much is permanently
stored or how much of the instantaneous packet energy is in the detector.

At J/b³ = 0.000018 all four launches stay below the reference through T
(peak 0.00489–0.00496). At 0.000020 all four cross it between t = 19.56 and
19.87. Both sets give detector action ratios between 0.979 and 1.016. For a
single exchange, a packet around **500 times smaller in action** than #428's
small example is close to the reference. This is specific to the chosen data
and time interval. No minimum physical action has been derived. The slow swing is
not over at T. At 0.000018 its full size is d* = 0.0094, so the circle passes the
reference soon after T.

### After the first exchange

Review runs continued some launches past T with the same solver. They are single
exploratory runs without the grid comparison used above, except where stated, and
they are not in the archive. T is the exchange time.

| J/b³ | Launches | Behaviour after T |
|---|---|---|
| 0.01 | both phases, negative circle velocity | the neck opens suddenly near 1.76 T |
| 0.01 | both phases, positive circle velocity | the circle keeps growing, to a log change of about 0.3 at 3 T |
| 0.001 | phase 0, both velocities | the first return works, then the circle runs away by about 8 T |
| 0.0001 | phase 0, both velocities | bounded for 14 T, about 1.2 slow periods, with repeated exchange |

The opening time of the negative launch at phase 0 is the same, 1.775 T, on 60 and
96 nodes. The checks fail during the opening itself, so these runs give its start and
not its end. The 14 T window does not establish a safe launch size.
The [#456 review](https://github.com/davidmdrpi/geometrodynamics/pull/456)
reports later escapes at 0.0001 for both velocities on two grids, and one
0.00005 run bounded for 100 T. Those longer checks are exploratory and
unarchived. Even the 14 T runs reach a log change of 0.034, above the
0.00512 reference for a different perturbation.

All of these runs start from a space that is at rest when it is empty. If the two
fluxes are set so that the space is at rest with its packet instead, the same
couplings [survive 0.057 b³](loaded_space.md) for at least 100 T.

## Coupled radial equations

Use the [#432 notation](two_flux_evolution.md) S, U, V for log conformal scale,
circle radius and sphere radius. Let R = exp(V), W = exp(U), κ = 3/16 and
h = √2 · 2q. Keep the original magnetic three-form and the supporting Maxwell
field separate from the detector. The new fields are a real scalar φ and the
dual electric flux Π of a massive two-form with a circle index. Eliminating
the nondynamical vector components gives the following addition to the action
per unit angular volume, up to the fixed normalization of the circle.

    2 L = W R³ [φ_t² − φ_x² − exp(2S) μ φ²]
          + W/R³ [(Π_t² − Π_x²)/m² − exp(2S)(Π−hφ)²].

The reduced potential retains the full electric square. The constant μ = 9/4
sets the scalar mass to 1.5. The old curvature-at-rest profile was prescribed
on a different geometry. Freezing a nonconstant mass in space would introduce
an external force in the moving problem. Both fields are even at the axis
and equator. There is no detector drive or damping term.

With D± f = f_tt − f_xx + (U_t ± 3V_t) f_t − (U_x ± 3V_x) f_x,

    D+ φ = exp(2S)[−μ φ + h(Π−hφ)/R⁶]
    D− Π = −exp(2S) m²(Π−hφ).

Define P = exp(2S) μ φ², F = exp(2S)(Π−hφ)²/R⁶ and
B = (Π_t²−Π_x²)/(m²R⁶). The additions to the circle, sphere and base trace
equations before substitution of the radius accelerations are respectively

    κ(P/4 − F/2 + 3B/4),   κ(P/4 + F/2 − B/4),
    κ(P/2 − F + B/2 + φ_x² − φ_t²).

Subtract κ[P+F+φ_t²+φ_x²+(Π_t²+Π_x²)/(m²R⁶)]/2 from the Hamiltonian
constraint and κ[φ_t φ_x + Π_t Π_x/(m²R⁶)] from the momentum constraint.
The kinetic density of each field is also the weight of its canonical velocity.
The integrated constraint uses the same static lapse and subtraction as #434.

## Initial data and a prediction from the constraint

A variational solve uses even polynomials in asinh(ℓ/b) with vanishing slope
at the equator, separate from the strong equations used for time evolution.
In the quadratic potential write the stiffness blocks as A, −X, −Xᵀ, B₀.
Completing the square gives the scalar displacement φ − LΠ, L = A⁻¹X, and
the dressed vector stiffness B₀ − XᵀL. Its lowest normalized mode f is the
detector. Its momentum is the projection of p_Π + Lᵀ p_φ onto f. In particular,
at phase π/2, setting Π_t to zero would seed the detector. We set the dressed
momentum to zero and hold the canonical launch data fixed during the solve.

Equal participation in the lowest pair fixes the vector mass at 2.66359.
The scalar frequency is 1.50495, dressed detector 1.52941, and the two coupled
frequencies are 1.43197 and 1.58907. These parameters are chosen once per
background. The static readouts at T are 0.98498 and 1.01049.

Let E be the packet energy on one half with the equatorial circle factor
divided out. The integrated constraint uses twice the action in gravitational
units, hence the leading balance is

    Kₛ vₛ² + 2 κ W_eq E = 0,
    d* = |vₛ|/ωₛ = √(2 κ W_eq E / |Kₛ|) / ωₛ.

Here Kₛ ≈ −0.021515, ωₛ ≈ 0.027310 and W_eq ≈ 0.140403. To first order
the log-circle displacement is ±d* sin(ωₛ t). This explains the square-root
dependence on packet action, including the small one-exchange crossing scale.
The initial velocity is then corrected by solving the local equations and
integrated balance iteratively. The full projected excursion agrees with d*
within 0.0024%. That agreement checks the initialization. The subsequent
crossing times and detector action come from free evolution.

## Numerical checks and scope

We used 48 and 60 radial nodes with maximum steps 0.038 and 0.026. For
velocity-phase launches at the two larger sizes we needed 80 and 92 nodes
and maximum steps 0.018 and 0.014. Reducing the time step alone on a coarse
grid can expose growing high-frequency collocation errors. Diagnostic failures
are retained in the archive. The longer π/2 extension used 96 and 108 nodes,
steps 0.013 and 0.011, and an acceleration iteration tolerance of 2·10⁻¹⁰
after the 10⁻¹¹ iteration stalled. All registered runs used 10⁻¹¹.

At every accepted step we interpolated to 14 additional nodes for the
Hamiltonian, momentum and integrated checks. Registered maxima of b²|C|,
b²|M|, axis mismatch and its time derivative were respectively 1.18·10⁻⁷,
9.40·10⁻⁷, 1.23·10⁻⁷ and 5.07·10⁻⁷. The integrated defect stayed below
0.134% of the initial packet scale. Crossing times changed by less than
0.0004% and endpoint action ratios by less than 0.0006 across grids. The
implicit integrator dissipates rapid waves. No radiation rate is inferred.

The investigation covers only reflection-even, round, fixed-winding data.
The antipodal rule is imposed. The detector mass and the classical input
action are supplied. The next question is whether the detector gives the
action back on the return beat when the circle and packet evolve together.
[Return beat](vortex_return.md) measures this.
Neither lasting retention, nonlinear stability, probabilities nor ħ follow
from a single transfer.

## Reproduction

The archive contains 24 registered runs, 24 exploratory extensions and 18
resolution diagnostics. The CSV files sample each accepted trajectory.
Crossing times use linear interpolation between consecutive steps. The plot
reads the archived extensions.

```bash
OPENBLAS_NUM_THREADS=1 python -m experiments.closure_ledger.vortex_packet_probe --extended --out /tmp/vortex-packet
OPENBLAS_NUM_THREADS=1 python -m pytest -q tests/test_vortex_packet.py
python -m experiments.closure_ledger.plot_vortex_packet
```
