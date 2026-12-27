# Vortex support weakens the resonant growth of the radial pair

[Protocol](vortex_push_protocol.md) · [Equations](../geometrodynamics/bulk/vortex_evolution.py) ·
[Probe](../experiments/closure_ledger/vortex_push_probe.py) ·
[Measurements](../experiments/closure_ledger/runs/20261226_vortex_push_probe/probe.json) ·
[Tests](../tests/test_vortex_push.py)

**Keep the vortex in contention.** The slow mode still carries negative energy in all
six samples. Yet at a 0.002% push, even the resonant vortex pair grew by at most 0.71%
in eight slow periods. In two exploratory pure-flux controls with the same launch
convention, one amplitude doubled within a single slow period. The backgrounds have
different charges and couplings, so this comparison cannot isolate the effect of
adding the scalar at fixed parameters.

## How large a push?

Use the second row of the table below. The push is a positive change d in the log
of the equatorial circle radius, measured as 100(exp(d)−1) percent. As in
[#432](two_flux_evolution.md), displace the slow mode and give the fast mode a
velocity fixed by the nonlinear constraints. Reverse all velocities for the second
phase. A pass requires **neither amplitude to double in either phase** during eight
slow periods. Ratios use each mode's own initial amplitude. The test follows the
whole radial state and measures the two amplitudes by linear projection at every step.

| Tip fraction | Frequency ratio | Largest tested pass | Next tested push | Fine-grid result at the next push |
|---|---:|---:|---:|---|
| 0.517647751 | 2.000 | 0.12808% | 0.16013% | Fast mode doubles at 7.424 slow periods |
| 0.520000000 | 2.194 | 0.51331% | 1.02926% | Unresolved, energy error exceeds 6% |

**The two passes mean different things.** At resonance the pass holds only for the eight periods
tested. In exploratory longer runs on 44 nodes, smaller resonant pushes still double, later.
A push d of 0.0016 (0.160%) doubles at 7.43 slow periods, 0.0008 (0.080%) at 14.5 and 0.00064
(0.064%) at 17.6. So there is no permanently safe push at resonance, as the
[amplitude law](#why-the-threshold-moves-an-exploratory-calculation) predicts. Away from resonance
the pass looks like a lasting bound. At d = 0.00448 (0.449%) both gains stayed below 1.37 for 30
slow periods with all checks passing. At 0.513% they also stayed bounded for 30 periods, but the
energy error reached 2.2%, just over the 2% limit.

![Mode gains under both orientations of the launch velocity](vortex_push.svg)

At resonance, the forward 0.12808% run reaches gains of 1.825 and 1.805.
At 0.16013% the slow gain is 1.954 when the fast mode triggers. Reversing the
velocities gives final gains of 0.642 and 0.645. Away from resonance the largest
gain at 0.51331% is 1.451 across both launches. The first resonant doubling
bracket and the larger detuned pass survive refinement. This resolves the
registered ordering even though there is **no resolved upper limit** away from
resonance. Growth of 45% may already matter for an application.

The 0.002% reference comes from [exploratory launches in #432](two_flux_evolution.md#larger-launches-away-from-resonance).
On the pure-flux background at b = 0.1 and q²/b⁴ = 0.5455, a launch with A = 10⁻⁵ ran away in
both phases, while A = 7·10⁻⁶ stayed bounded. The displacement is d = 2A = 0.00002, the same
size as the controls here. For a direct comparison we also ran the forward launch at d = 0.00002 in the two
pure-flux backgrounds of #432. At q²/b⁴ = 0.5454907413 the slow mode reaches
twice its initial amplitude by 0.9024 slow periods on the fine grid. At 0.54550
the fast mode does so by 0.9049. These are new controls with the present stopping
rule. The time units, mode energies and mapping from a physical packet to d
depend on the background.

## Where the energy signs come from

Take the [static vortex solutions](second_flux.md) with unit winding and evolve
their real magnitude g while keeping the circle untwisted. In the notation of
[#432](two_flux_evolution.md), denote the potential by
D(g) = M²(g²−v²)²/(8v²) and retain U for the log circle radius.
The scalar obeys

    Lg = −exp(2S) [g exp(−2U) + D′(g)].

Add exp(2S)D/2 to both radius equations and exp(2S−2U)g² to the circle
equation. The base trace for 2(S_tt−S_xx) gains exp(2S)D + g_x² − g_t²
before substituting the updated radius equations. The Hamiltonian constraint
loses exp(2S)D + [exp(2S−2U)g² + g_x² + g_t²]/2, and the momentum constraint
loses g_x g_t. Regularity requires g to vanish at the axis. Evolving
(g−g₀)/W₀ with even boundary conditions enforces it. No phase, twist or new
external force is evolved.

In the integrated constraint the extra kinetic term is
∫ W₀ R₀³ exp(w+3r−s) g_t² dx. The added spatial terms inside the same
weight are g_x² + exp(2S−2U)g² + 2 exp(2S)D. Remove the background and first
variation analytically, as for the metric. The quadratic coefficients below
use unit equatorial log-circle velocity on the half-slice. The fraction is
the second flux squared at the tip relative to the one-flat-neck normalization
in the previous scan. It differs from the integrated stress share.

| b | q²/b⁴ | Mb | Fraction | Slow kinetic coefficient | Fast kinetic coefficient |
|---:|---:|---:|---:|---:|---:|
| .05 | .70 | 3 | .520 | −.011386 | +.009621 |
| .10 | .70 | 3 | .520 | −.021515 | +.018370 |
| .15 | .70 | 3 | .520 | −.030790 | +.026532 |
| .10 | .70 | 5 | .490 | −.025426 | +.021198 |
| .10 | .70 | 10 | .477 | −.026126 | +.021704 |
| .10 | .80 | 3 | .352 | −.026259 | +.022652 |

On 48 and 64 radial nodes, the two frequencies agreed with the earlier
76-interval formulation using Maxwell flux within 0.008%. The spatial
quadratic energy divided by ω² agreed with the kinetic coefficient within
0.002%. The independent static equation residual in neck units was below
4·10⁻¹¹. The static solver starts at 0.00003 b with tolerance 3·10⁻⁸.

## Why the threshold moves, an exploratory calculation

After the first evolutions we projected the quadratic force at equilibrium
without using any evolved amplitudes as inputs. Normalize each real eigenvector
to unit equatorial w, with complex mode coordinates A and B multiplying
exp(iωt) and exp(2iωt), plus conjugates. Write c₁ and c₂ for the projected
coefficients of conjugate(A) B and A² in the two acceleration equations.
With kinetic coefficients K₁ < 0 < K₂, energy balance gives
ρ = (ω₁/ω₂) √(−K₁/K₂). On the growing ray B = iρ A with A real,

    dA/dt = G A²,     G = ρ c₁/(2ω₁) = −c₂/(2ρ ω₂).

Each projection gives G independently. On the 56-node grid at difference
scale 2·10⁻⁵ they give 0.4146477 and 0.4146474 for the vortex, and 131.7045
and 131.7063 for pure flux, reproducing the [earlier cubic result](two_flux_krein.md).
At fixed log-circle amplitude this is about a **318-fold reduction** in G.
The vortex also oscillates faster. With A(0) = d/2, doubling in eight periods
requires d ≈ ω₁/(16πG), giving 0.14145% physical circle change for the vortex.
This falls inside the observed bracket. The same law predicts delayed growth
for arbitrarily small resonant launches, so a longer test should move the
bracket down. The law cannot determine the eventual endpoint.

## Accuracy and scope

The scan used 44 nodes and at least 72 steps per fast period, then 56 and
144 at the endpoints. It solved the constraints only on the initial slice.
At roughly 129 samples per full trajectory, including the stopping point,
checks on 14 extra nodes gave maxima below 4.5·10⁻¹⁰ and 2.2·10⁻⁸ for the
background-subtracted Hamiltonian and momentum residuals in neck units on
accepted runs. The axis mismatch and its rate stayed below 3.4·10⁻⁸.
Integrated residuals stayed below 1.53% of the initial kinetic energy.
The resonant crossing moved from 7.431 to 7.424 periods with refinement.

At 1.02926% both orientations appeared to double. The integrated residual
already exceeds the 2% limit early in the run. For the forward launch, 72,
120, 192 and 288 steps per fast period gave maximum errors of 6.18%, 6.08%,
6.47% and 6.71%. Axis regularity also failed. The implicit integrator damps
rapid oscillations, and these trials cannot distinguish a physical loss of
stability from numerical error.

*Added after the review.* The error does not build up during the run. In a rerun of the
forward launch it appears within the first 0.3 slow periods and then stays flat. It is about the
same on 44 and 64 nodes, barely depends on the time step, and is about four times smaller
at half the push. Both grids double at 1.86 slow periods. So the doubling may be real, but this
does not prove it. One possible cause, not confirmed, is that the launch excites fast radial
modes whose energy the integrator then damps. Measuring the energy in those modes at the start
would test this. More time steps need enough nodes. With 28 nodes and 2,304 steps per fast
period even d = 0.00001 fails numerically, while 44 nodes do not over the same 0.12 periods.

There is no midpoint search across a failed
numerical check.

Only round, reflection-even, fixed-winding data were tested. Angular and twist
modes, the antipodal rule itself, detector response, and the emergence of a
quantum law remain open. The next physical test should use a packet with a
specified energy, solve its constraints and measure its projection and phase
on both modes. The circle threshold alone cannot settle that question.

## Reproduce

The archive contains 48 vortex launches, four pure-flux controls and three
time-step retries. Each JSON row points to its sampled CSV. Peaks use every
step, including steps between samples.

```bash
OPENBLAS_NUM_THREADS=1 python -m experiments.closure_ledger.vortex_push_probe --out /tmp/vortex-push
OPENBLAS_NUM_THREADS=1 python -m pytest -q tests/test_vortex_push.py
python -m experiments.closure_ledger.plot_vortex_push
```
