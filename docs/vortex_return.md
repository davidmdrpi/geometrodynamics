# The wave comes back early, and one branch starts to open

[Protocol](vortex_return_protocol.md) · [Readout](../geometrodynamics/waves/vortex_return.py) ·
[Probe](../experiments/closure_ledger/vortex_return_probe.py) ·
[Data](../experiments/closure_ledger/runs/20261226_vortex_return_probe/probe.json) ·
[Tests](../tests/test_vortex_return.py)

**There is no positive evidence of retention in this test.** With the circle
initially expanding, about 90–92% of the current packet energy is back in the
wave sector at the strongest sampled wave return. With the circle initially
contracting, substantial return happens even earlier. Then the neck radius
doubles. The registered verdict across all launches is **unresolved** because
the two contracting cases lose numerical accuracy before a complete return
window can be measured.

![Energy fractions and neck radius for the two initial velocities](vortex_return.svg)

The shading marks the registered window. The right panels use exploratory
shorter steps through the first doubling of the physical tip radius. Curves
end there. The plots show J/b³ = 0.01 and the finer grids.

## What happened in the registered window?

Use the [same packet launch](vortex_packet.md), including the compensating
slow velocity, with no reset or mass adjustment after loading. T = 19.9968
is the half-beat time on the empty static vortex background. We measure the
two original modes and the instantaneous packet energy. All times below
use the same conformal coordinate as the first exchange. The CSV files also
record the equatorial proper time.

All four 0.01 launches load the detector at T. A return requires three
conditions at the same sample, namely original wave action ≥ 0.70 J,
dressed detector action ≤ 0.25 J, and wave sector energy ≥ 70% of current
packet energy. Test 2T separately from the interval [1.75T, 2.25T].

| Initial circle velocity | Phase | Wave action / J at 2T | Detector action / J at 2T | Wave energy fraction at 2T | Window |
|---|---:|---:|---:|---:|---|
| Positive | 0 | 0.651 | 0.187 | 77.6% | Return |
| Positive | π/2 | 0.940 | 0.276 | 82.8% | Return |
| Negative | 0 | — | — | — | Unresolved |
| Negative | π/2 | — | — | — | Unresolved |

**Sampling only at 2T would miss both resolved returns.** Phase 0 misses the
wave threshold there, and phase π/2 misses the detector threshold. At the
largest wave-action sample in the window, both meet all three conditions.

| Phase | Time / T | Wave action / J | Detector action / J | Wave sector / packet energy | Packet energy / initial |
|---|---:|---:|---:|---:|---:|
| 0 | 1.831 | 1.062 | 0.220 | 90.1% | 0.995 |
| π/2 | 1.781 | 1.104 | 0.176 | 91.9% | 0.995 |

The static readouts ripple. For phase 0 the wave action swings by about 0.4 J every
0.1 T, so the three conditions switch on and off inside the window, and the samples in
this table are crests of the ripple. Whether 2T passes depends on where the ripple
is. The energy fraction moves slowly and carries the result better. It peaks near
1.8 T and is already falling at 2T.

The static-basis actions can exceed J and do not sum to a conserved quantity.
The current energy fractions sum to one. At T the detector sector held 90.2%
and 88.1% in these same launches. Neither maintains half of the initial action
and half of the current energy throughout the window.

The frozen controls recover 0.9985 and 1.0029 times the initial action in the
original wave at 2T. For J/b³ = 10⁻⁶, all four dynamical controls recover
0.9978–1.0033 on the finer grid, with detector action below 0.002 J. The
controls pass. The 0.01 result is specific to this background and launch.
It says nothing about permanent recurrence.

## Earlier return and rapid opening, exploratory

For the contracting circle we looked back at [1.25T, 1.60T] after the
registered integrations lost accuracy. Both phases satisfy the same three
return conditions during that earlier interval. Numbers below are from the
sample with the largest wave-sector fraction among those satisfying all
three conditions, on the finer grid.

| Phase | Time / T | Wave action / J | Detector action / J | Wave sector fraction | First tip doubling / T |
|---|---:|---:|---:|---:|---:|
| 0 | 1.513 | 0.890 | 0.221 | 77.4% | 1.74870 |
| π/2 | 1.506 | 0.832 | 0.234 | 72.1% | 1.72738 |

The early evidence is sampled, with the interval chosen after seeing the
trajectories. Through 1.60T the maximum sampled local or axis defect on
these grids and their coarser partners is 4.16·10⁻⁷ and the integrated
defect is below 0.011% of initial packet energy. The same launches at T
put 83.1% and 85.0% of the energy in the detector sector.

To check the ensuing acceleration we restarted from the last saved full
state before log(R_tip/b) reached 0.13. We changed only the time step,
to 0.0025 and 0.0018 on the two grids, with acceleration correction tolerance
2·10⁻⁹. Each continuation ends at the first step with R_tip ≥ 2b.
We interpolated the crossing times. The two resolutions differ by less
than 5·10⁻⁷ T in each phase. During these shorter-step segments the maximum
local or axis defect is 3.03·10⁻⁷ and the integrated defect is below 0.077%.
These differences are convergence checks, not bounds on the physical error.

At doubling the equatorial circle has shrunk by about 19% while the physical
sphere radius at the regular axis is increasing at about 0.52 per unit of
local proper time. The total packet energy in the evolution coordinates
is about 1.66 and 1.37 times the initial value. A rising detector readout
at that point cannot be interpreted as the original packet staying put.
The run establishes rapid opening through a finite radius. It does not
determine runaway, saturation, horizon formation or a singularity.

### The circle can also run away without a packet

Review runs launched the same vortex space with no packet and a small inward push,
the zero-energy launch of [#434](vortex_push.md) with the displacement reversed. The
circle reaches e times its size at 6.5 T and 9.9 T for a log change of −0.03, with the
initial velocities reversed and forward, and at 8.1 T for −0.02 with reversed velocities.
These runs are exploratory and not in the archive. Two grids agree to about 0.05 T, but
the local residuals pass 10⁻⁶ early, so they do not meet the standard used above. They
suggest that the slow growth on the expanding branch belongs to the space and not to
the packet. The sudden opening of the neck did not appear in them. They reached a log
change of only about −0.08, against −0.2 with the packet.

## How the energy is counted

In the [reduced action](vortex_packet.md) put W = exp(U), R = exp(V),
N = exp(S), and let h be the flux coupling. Write the scalar part of the
potential at fixed electric flux Π as a quadratic form in φ with operator
A and mixing X. Its minimum is f = A⁻¹XΠ. Solve this elliptic equation anew
at each readout, including gradients and the current geometry. With weight
W R³/(2 W_eq,0) integrate the following positive densities over x.

    Wave       φ_t² + (φ_x − f_x)² + N²(μ + h²/R⁶)(φ − f)²
    Detector   (Π_t² + Π_x²)/(m² R⁶) + f_x² + N²[μ f² + (Π − hf)²/R⁶]

Stationarity at f cancels the integrated cross term. This convention assigns
all scalar kinetic energy to the wave and all flux kinetic energy to the
detector. It includes higher modes. An initially empty dressed detector
can therefore have a small nonzero sector energy. The readout uses the
coordinate Hamiltonian. For comparison we retain the earlier static-lapse
integral, with an extra exp(−s) in the weight. Neither is a separate conserved
charge on the moving geometry. The full integrated constraint includes
gravity and the support fields.

The static wave projection uses the displacement φ − A₀⁻¹X₀Π and the
canonical scalar momentum. The detector uses the original dressed
two-form coordinate and its corresponding shifted canonical momentum.
An independent Gauss quadrature of the completed squares agrees with the
direct evolution-grid Hamiltonian to 4.84·10⁻⁸ relative on completed runs.

## Accuracy and reproduction

The weak control uses 48 and 60 nodes, maximum steps 0.038 and 0.026.
The 0.01 phase-zero runs use 80 and 96 nodes with steps at most 0.018
and 0.014. Phase π/2 uses 112 and 128 nodes with steps at most 0.012
and 0.010. An earlier 100-node run reached 1.46·10⁻⁶ momentum defect
even on the expanding branch and is recorded separately. Each full run
samples 361 times including T and 2T. The constraints are checked every
step on 14 additional nodes. For all completed comparisons the largest
local or axis defect is 8.65·10⁻⁷ and the largest integrated defect 0.247%.

For contraction the original phase-zero runs reach the |δ log W| = 0.5
stop after the accuracy checks fail. The phase π/2 implicit solve stalls
at both resolutions during rapid opening. We archive those failed traces
for diagnostics only. The shorter-step results end just before the return
window and do not replace its missing data. The overall verdict remains
unresolved. The treatment is round, untwisted, reflection even and classical.
The next question is whether this opening persists beyond twice the initial
radius when the near-axis time and space resolution follow the geometry.

Run from the repository root. The extended option includes the four
short-step continuations and the two 100-node diagnostics.

```bash
OPENBLAS_NUM_THREADS=1 python -m experiments.closure_ledger.vortex_return_probe --extended --out /tmp/vortex-return
OPENBLAS_NUM_THREADS=1 python -m pytest -q tests/test_vortex_return.py
python -m experiments.closure_ledger.plot_vortex_return
```
