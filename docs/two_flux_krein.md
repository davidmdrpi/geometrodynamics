# Opposite energies inside the two-flux window

[Protocol](two_flux_krein_protocol.md) · [Action and modes](../geometrodynamics/bulk/two_flux_krein.py) ·
[Probe](../experiments/closure_ledger/two_flux_krein_probe.py) ·
[Data](../experiments/closure_ledger/runs/20261226_two_flux_krein_probe/probe.json) ·
[Tests](../tests/test_two_flux_krein.py)

**The two slow modes oscillate with opposite quadratic energies.** At the point found in the
[review of #430](https://github.com/davidmdrpi/geometrodynamics/pull/430#pullrequestreview-6513494675),
the lower frequency is 0.009845 and the higher one is 0.023190. The lower carries negative energy.
Both fresh radii reproduce that ordering. The model uses the original sigma field, two magnetic
fluxes and one cosmological constant, with no added vortex.

**A complication appears inside the window.** The frequencies pass through 2:1. There the cubic
action couples two lower oscillations to one upper oscillation. The resonant equations admit
simultaneous growth with zero net quadratic energy. This gives a concrete nonlinear test even in
the absence of a radiative bath. It is a prediction of the leading amplitude equations. No finite
solution of the nonlinear Einstein equations has been evolved here.

**Follow-up.** The [nonlinear radial field calculation](two_flux_evolution.md) now finds
simultaneous growth for one phase and decay for its velocity reversal. Halving the initial
amplitude approximately doubles the time for the slower mode to double.

## Where the slow pair oscillates

For a mode exp(st) write λ = s². Let T and D be the sum and product of the two slow λ.
Both roots are real and negative when T < 0, D > 0 and T² > 4D. The implementation uses
the first two elementary symmetric sums of the four-root cluster, including the two permanent
zeros. This avoids dropping the physical mode as it passes through zero. At the lower edge the
two negative roots collide. Below it a complex pair gives oscillatory growth. At the upper edge
one root crosses zero and real growth follows. The 2:1 point has D = 4T²/25.

| Neck radius b | Collision Q | Resonance Q | Zero Q | Width |
|---:|---:|---:|---:|---:|
| 0.082 | 0.54216279 | 0.54217758 | 0.54220431 | 0.00004153 |
| 0.100 | 0.54546380 | 0.54549074 | 0.54553966 | 0.00007586 |
| 0.160 | 0.55774554 | 0.55784177 | 0.55801920 | 0.00027366 |

Q = q²/b⁴ uses the first magnetic charge. Equatorial radius and lapse are one. Each Q labels
a different static solution with its own balanced parameters. Neither charge is varied during
a perturbation. The numbers are numerical locations, with extra digits for reproducibility.
The two grids place each boundary within 0.01% of the width of one another. The fresh radii
are 0.082 and 0.16. The b = 0.1 resonance is an exploratory extension of the review point.

The leading flat-neck approximation in [#430](second_flux.md) has a double zero when its
stiffness vanishes. Near that degeneracy one cannot neglect finite-radius corrections relative
to the leading root splitting. The three original registered backgrounds lie outside these
windows. A scan at their resolution would miss this interval.

## Signed kinetic energy from the action

In this round even sector use radial scale L, lapse N, shift β, circle radius W and sphere
radius R. The radial part of the metric is L²(dℓ + β dt)². On the background L = 1 and β = 0.
For a real mode coordinate x, write its changes as

- (δ ln L, δ ln W, δ ln R) = (d,w,r) x, with w = 1 at the equator,
- δχ = X x / f with f² the sigma coefficient including κ,
- δAθ = W a x, and β = u dx/dt.

The eigenvectors of closed_shapes have their time-odd components divided by i s in the
rotated orthonormal frame. Thus u is N times the stored time-radial component. The spatial
three-form stays fixed in this sector. Define

```text
p = d − u′,   j = w − u W′/W,   k = r − u R′/R
M = ∫ (W R³/N) [p² + j² + 3k² − (p+j+3k)² + (X−u f χ′)² + (a−u B)²] dℓ .
```

This follows by substituting the velocities into the extrinsic curvature combination
Kij K^ij − K², the sigma kinetic term and the electric field. The integral runs from one
tip to the equator. We use twice the action per unit angular volume in κ units, with a
positive sign for ordinary matter. At maximum velocity the quadratic energy is M (dx/dt)².
Its sign is the Krein sign convention here. An overall reversal of symplectic convention
would leave the relative sign unchanged.

| b | Q | Lower M | Upper M | Lower frequency | Upper frequency |
|---:|---:|---:|---:|---:|---:|
| 0.100 | 0.54550000 | −0.002658 | +0.002577 | 0.009845 | 0.023190 |
| 0.082 | 0.54217758 | −0.001400 | +0.001372 | 0.008000 | 0.015999 |
| 0.100 | 0.54549074 | −0.002288 | +0.002228 | 0.011260 | 0.022519 |
| 0.160 | 0.55784177 | −0.006757 | +0.006453 | 0.024125 | 0.048249 |

The two registered predictions passed. The normalized cross kinetic product stayed below
0.000003. The quadratic potential coefficient agreed with −Mω² within 0.02%. A separate change
of time slicing shifted M by less than one part in 10⁸ relative to the smaller absolute diagonal.
These checks are important because the unconstrained gravitational kinetic form already has
both signs. Its indefiniteness alone would tell us nothing about a physical mode.

Approaching the lower edge at b = 0.1, the signs persist while the norms approach zero.
At distances 1/4, 1/16, 1/64 and 1/256 of the window width from that edge, the lower M is
−0.001916, −0.000953, −0.000475 and −0.000237. The upper M is +0.001874, +0.000942,
+0.000473 and +0.000236. The frequency gap also approximately halves at each step. The
opposite signs, coalescence and observed complex pair across the edge are the numerical
evidence for a Krein collision. The upper edge is a separate zero-frequency instability.

**Angular check at the b = 0.1 resonance.** On both grids the scan found no allowed growth
above 0.001 for either antipodal rule, k = 0 through 8, m = 0 through 4, and
|Im s| < √(144 + m²/W_eq²). All expected growing gauge modes matched. Removing the parity
restriction in the control sectors restores growth at 0.33644 and 0.09352. This is linear
spectral stabilization in the tested band. Higher harmonics, slower growth and possible
secular motion in neutral directions remain open. Only the slow sector was tested on the two
fresh radii. An angular scan at a point does not certify the entire interval.

## An internal resonance without a radiative bath

*Exploratory.* In the ADM action use logarithmic metric variables and the coordinate potential
Aθ. Integrating the spatial curvature by parts gives the derivative terms
[6r′(w′+r′) + 2n′(w′+3r′)]/L² with (n,w,r) here the full logs of N,W,R. Retain the tip term
+2NR³ from W′/L = 1. The equator contributes zero by reflection. The three-form term in this
normalization is −H²/2 for the code's H = √8 q/R³, as can also be checked against the unused
radial Einstein equation. Without the factor 1/2 the background fails stationarity.

Use the real oscillations x₁ = A exp(iωt) + conjugate and x₂ = B exp(2iωt) + conjugate.
Project the cubic Lagrangian on A² B* and its conjugate. Only the linear modes are needed
for this on-shell resonant coefficient. Cross terms with second-order corrections in the
quadratic action reduce to the linear equations and endpoint terms after integration by parts
over one period. The regular axis and the fixed fluxes matter in that argument.

| b | Coefficient C of A² B* | Growth coefficient G |
|---:|---:|---:|
| 0.082 | −0.007632 | 172.12 |
| 0.100 | −0.013394 | 131.71 |
| 0.160 | −0.048285 | 75.77 |

The coefficient agrees to better than 0.001% across the two gauges, a change of slicing
and a doubled radius in the complex Taylor extraction. These digits measure consistency of
the projection. The resonance locations themselves have finite numerical uncertainty.
Reversing an eigenvector can change the sign convention for C.

Keeping the first slow derivatives in the quadratic action gives
2i Mⱼ ωⱼ (Aⱼ dAⱼ*/dt − Aⱼ* dAⱼ/dt). Adding the resonant cubic term yields

```text
dA/dt = −i g₁ A* B,    dB/dt = i g₂ A²
g₁ = C/(2 M₁ ω),       g₂ = −C/(8 M₂ ω),     G = √(g₁ g₂).
```

**Why the compact constraint matters.** With no boundary energy, fixed charges and couplings,
the Hamiltonian smeared by the static Killing lapse vanishes along an exact constrained family.
Its first variation vanishes at the stationary solution. A necessary second-order condition is
therefore zero total quadratic Killing energy. An isolated signed mode need not be tangent to
an exact family. The two-mode combination can satisfy this necessary condition,

```text
E₂ = 4ω² (M₁ |A|² + 4 M₂ |B|²) = 0.
```

Choose A initially real and positive and B = ±i (G/g₁) A. Both choices obey the condition and
have zero resonant cubic Hamiltonian. The growing branch has dA/dt = G A² and the reverse phase
has dA/dt = −G A². Integrating the two complex equations with A(0) = 10⁻⁷ to t = 1/(2 G A(0))
gives gains 2 and 2/3. At b = 0.1 this is about 37,963 equatorial time units. This example
assumes exact tuning. A frequency mismatch accumulates phase during that time. The apparent
pole of the truncated equations lies outside their small-amplitude regime.

**Next experiment.** Construct constraint-satisfying initial data at fixed charges for both
phases, including the second-order fields. Track both mode amplitudes and the Hamiltonian and
momentum constraints. Halve the amplitude and test whether the initial rate scales quadratically
and the doubling time inversely. Include a detuned background and the reversed phase before
adding a detector packet. The integrated condition above is necessary but does not solve the
local nonlinear constraints. Coupling to other propagating modes has not been calculated.

For mathematical context see [Kollár and Miller on Krein signatures](https://arxiv.org/abs/1209.3185)
and [Altas and Tekin on second-order integral constraints](https://arxiv.org/abs/1903.11982).
The calculations for this matter model are given here.

## Reproduce

The protocol was committed at 6e73245 before measuring the signs. The angular scan and
the cubic and collision diagnostics do not enter the registered verdict. The archive combines
the same boundary searches, mode evaluations and angular rows run in stages.

```bash
OPENBLAS_NUM_THREADS=1 python -m experiments.closure_ledger.two_flux_krein_probe --angular --out result.json
OPENBLAS_NUM_THREADS=1 python -m pytest -q tests/test_two_flux_krein.py
```
