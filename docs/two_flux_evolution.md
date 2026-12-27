# Opposite-energy oscillations grow together in the nonlinear radial equations

[Protocol](two_flux_evolution_protocol.md) · [Field solver](../geometrodynamics/bulk/two_flux_evolution.py) ·
[Probe](../experiments/closure_ledger/two_flux_evolution_probe.py) ·
[Initial fields and traces](../experiments/closure_ledger/runs/20261226_two_flux_evolution_probe) ·
[Tests](../tests/test_two_flux_evolution.py)

**Both amplitudes doubled in a free evolution of the radial fields.** Reversing the initial
velocities made both amplitudes decrease over the registered interval. At the registered launch
amplitude, moving slightly away from the 2:1 resonance essentially removed the effect. Exploratory
launches ten times larger [ran away there too](#larger-launches-away-from-resonance). Halving the launch amplitude moved the first
doubling of the slower oscillation from about 3,854 to 7,728 equatorial time units.

The [previous calculation](two_flux_krein.md) found opposite quadratic energies and predicted
this behavior from the cubic action. Here only the **initial data** and the **measurement** use
the two linear modes. The evolution advances the metric and matter at every radial grid point
without enforcing the predicted amplitude law or projecting the solution back onto the pair.

![Slow amplitudes compared with the predictions and the detuned control](two_flux_evolution.svg)

## Registered comparison

Use b = 0.1. Q = q²/b⁴ is 0.5454907412548661 at resonance and 0.54550 in the control.
The control is a separately balanced static background. The charges are fixed in every run.
A is the initial complex amplitude, so the nominal turning displacement in log circle radius
is 2A. The prediction at T = 1/(2GA), with G = 131.70656 fixed from the previous calculation,
is a gain of 2 for one phase and 2/3 for the other phase. Time is the static equatorial time
coordinate continued in conformal gauge.

| Background | A | T | Initial velocities | Slow gain | Fast gain |
|---|---:|---:|---|---:|---:|
| Resonant | 10⁻⁶ | 3,796 | Forward | 1.9045 | 1.9175 |
| Resonant | 10⁻⁶ | 3,796 | Reversed | 0.6621 | 0.6725 |
| Resonant | 5·10⁻⁷ | 7,593 | Forward | 1.9295 | 2.0052 |
| Resonant | 5·10⁻⁷ | 7,593 | Reversed | 0.6603 | 0.6654 |
| Detuned | 10⁻⁶ | 3,796 | Forward | 1.0216 | 1.0248 |
| Detuned | 10⁻⁶ | 3,796 | Reversed | 0.9747 | 0.9762 |

The table uses 52 radial points and steps of at most 2. All 18 registered runs passed the
prediction and numerical checks. The largest change of a resonant slow gain relative to this
grid was 0.059% across (44, 4), (52, 4) and (52, 2). The three grids were chosen after
registration. The protocol specified refinement and error thresholds.

**Exploratory doubling times.** Extending to 1.25 T and interpolating the first crossing of
gain two gives the following times. The final digits indicate numerical comparisons only.
The 321 recorded samples in each extension are about 15 or 30 time units apart. Oscillatory
structure makes the first crossing sensitive to the amplitude definition.

| A | Maximum step | Slow crossing | Fast crossing |
|---|---:|---:|---:|
| 10⁻⁶ | 2 | 3,854.3 | 3,897.2 |
| 10⁻⁶ | 1 | 3,854.2 | 3,897.1 |
| 5·10⁻⁷ | 2 | 7,728.7 | 7,586.9 |
| 5·10⁻⁷ | 1 | 7,728.3 | 7,586.3 |

A separate check fits the equatorial log circle radius to sines and cosines of the two
linear frequencies with cubic polynomial envelopes and a smooth trend. At full amplitude
the fitted resonant slow gains are 1.95 and 0.675. At half amplitude they are 1.98 and
0.670. The detuned envelope fit is less accurate, giving 0.949 and 1.067 with about 3%
relative waveform residual. It supports small net changes there but does not resolve their
direction. The registered comparison uses the instantaneous projection throughout.

## Larger launches away from resonance

*Exploratory, added after the review.* The detuned control is quiet because its launch is small.
The same solver on the same detuned background, with 52 points and steps of at most 2, gives the
following largest slow gains up to T = 7/(2GA), or up to a gain of 20.

| A | Forward | Reversed |
|---:|---:|---:|
| 4·10⁻⁶ | 1.21 | 1.20 |
| 7·10⁻⁶ | 1.73 | 1.37 |
| 10⁻⁵ | over 20 at about 1,530 | over 20 at about 1,620 |

Halving the step for the two larger amplitudes, and using 44 points for all three, gives the same
split. So a displacement 2A of about 2·10⁻⁵ in the log circle radius is already enough at this
point. Distance from the resonance protects only against smaller pushes, and the threshold
depends on the amplitude. To repeat the runs:

```python
from geometrodynamics.bulk.two_flux_evolution import DETUNED, G, Radial, Step, tf

m = Radial(tf.static_space(0.1, DETUNED), 52)
for A in (4e-6, 7e-6, 1e-5):
    for sign in (1, -1):
        y, v = m.initial(A, sign)
        start, largest, step = abs(m.amplitudes(y, v))[0], 1, Step(m, 2)
        for j in range(int(7/(2*G*A)/2)):
            y, v = step.advance(y, v)
            largest = max(largest, abs(m.amplitudes(y, v))[0]/start)
            if largest > 20:
                break
        print(A, sign, "largest slow gain %.2f, stopped at t = %d" % (largest, 2*(j+1)))
```

## Field equations and constraints

Use the reflection-even sector with a round three-sphere and circle and the same magnetic,
sigma and cosmological sources as #430. Let dx = dℓ/N₀ where ℓ and N₀ refer to the static
solution. Write the metric and Maxwell potential as

```text
ds² = exp(2S)(−dt²+dx²) + exp(2U)dθ² + exp(2V)dΩ₃²
S = log N₀ + s,   U = log W₀ + w,   V = log R₀ + r
χ = χ₀ + c,       Aθ = Aθ₀ + W₀² z.
```

Define P = U + 3V, Lf = f_tt − f_xx + P_t f_t − P_x f_x,
H = 4 q² exp(−6V), F = κf² for the sigma coupling, and
B± = exp(−2U)[(Aθ,x)² ± (Aθ,t)²]. Subscripts denote derivatives.
The sphere, circle, base trace, scalar and Maxwell equations give

```text
LU = exp(2S)(Λ−H)/2 + 3 B−/4
LV = exp(2S)[(Λ+H)/2 + (F sin²χ − 2) exp(−2V)] − B−/4
2(S_tt−S_xx) = exp(2S)(Λ−H) + B−/2 + F(χ_x²−χ_t²)
               − P_tt + P_xx − U_t² + U_x² − 3V_t² + 3V_x²
Lχ = −3 exp(2S−2V) sinχ cosχ
Aθ,tt = Aθ,xx + (3V_x−U_x) Aθ,x − (3V_t−U_t) Aθ,t .
```

The local Hamiltonian and momentum constraints in this gauge are

```text
C = −P_xx − U_x² − 6V_x² − 3U_x V_x + S_x P_x + S_t P_t + 3V_t(V_t+U_t)
    + exp(2S)[3 exp(−2V) − Λ − H/2 − (3F/2) sin²χ exp(−2V)]
    − [B+ + F(χ_t²+χ_x²)]/2
M = −P_xt + S_x P_t + S_t P_x − U_x U_t − 3V_x V_t
    − F χ_x χ_t − exp(−2U) Aθ,x Aθ,t .
```

The magnetic three-form charge is constant by construction. Maxwell Gauss holds because the
electric component is azimuthal and independent of θ. The perturbation of Aθ vanishes at
the regular axis and equator, fixing the Maxwell flux. Smooth even radial expansions apply
at the axis, with s = w and matching time derivatives there. At the equator s,w,r have zero
normal derivative and c,z vanish. These conditions extend the half-slice to the closed cover.

## Constructing and evolving the data

1. Linearize the five nonlinear equations by complex-step differentiation. Extract the two
   slow right eigenvectors in this gauge, normalized to unit equatorial w. The two frequencies
   are 0.011260 and 0.022520. A left eigenvector projection gives mode coordinates X and
   amplitudes |X − i X_t/ω|/2. Left and right vectors are biorthogonalized on the pair.
2. Set the displacement along the slow eigenvector and the velocity along the fast one.
   Enforce the regular axis. Correct the common spatial conformal factor and the common trace
   velocity iteratively using the linearized local constraint operators. Fix both corrections
   at the equator. The Hamiltonian solve leaves a constant residual for the integrated
   constraint. The momentum solve omits the last interior equation next to the equator and
   checks it afterwards, including on a denser grid.
3. Adjust the velocity magnitude at each iteration. At fixed fields the integrated constraint
   is exactly quadratic in velocities. If its kinetic and potential terms are K and V₀, use
   the factor √(−V₀/K). The sign selects the phase. The two launches are related by time
   reversal. No new source or external pump is present.
4. Evaluate the integrated Hamiltonian with the **static** lapse. In the conventions of #431
   it is −2∫ W₀ R₀³ exp(w+3r−s) C dx. Integrate spatial curvature by parts, retain the axis
   term and analytically remove the zero background and first variation at fixed charges.
   This matters when the leading energies are about 10⁻¹⁸. An off-shell test compares with
   direct quadrature on larger fields. No adjustment is made after the initial solve.
5. Use Chebyshev polynomials in asinh²(ℓ/b) and advance all five fields and velocities by
   two-stage, third-order Radau IIA. Nonlinear stage accelerations are solved iteratively.
   The method damps rapid oscillations. Some unresolved high-frequency collocation roots
   show spurious growth before time discretization. At 52 points the first such pair with
   growth above 0.001 has frequency about 53. The implicit steps suppress these roots.
   The calculation tests slow motion and cannot establish a high-frequency radiation rate.

## Numerical limits and reproducibility

The local equations are evaluated as differences from the static solution, which is an exact
discrete fixed point. The independent static equation error in neck units is at most 4.18·10⁻¹⁰.
At 81 samples per registered run the fields were interpolated to 14 additional points and
differentiated there. Maxima of b² times the background-subtracted |C| and |M| were
3.90·10⁻¹⁶ and 8.52·10⁻¹⁵. These are residuals relative to the equilibrium discretization.
Axis mismatch and its time derivative were below 6·10⁻¹⁵. The quadrature change in Maxwell
flux per radian on one half was below 5.2·10⁻¹⁹.

The initial integrated defect on that denser grid was at most 0.00191% of initial kinetic
energy. During the registered evolutions the worst sampled defect was 0.641%, falling below
0.082% on the finest runs. The quadratic energy of just the projected pair can differ from
zero by 38% of that same small scale. The nonlinear energy includes higher orders and all
radial fields. No separate energy transfer to radiation is inferred.

Tightening the static solve to relative tolerance 3·10⁻¹³, absolute tolerance 3·10⁻¹⁶
and start radius 2·10⁻⁶ b gave gains 1.90452 and 0.66206 for the full-amplitude resonant
slow mode. The background equation error fell to 5.5·10⁻¹². In a separate time-step check on the
original background, reducing the maximum step from 2 to 0.25 changed the growing gains
from 1.90450 and 1.91748 to 1.90458 and 1.91766. The maximum sampled integrated defect fell
from 0.0396% to 0.00174%. These extra checks were exploratory. To repeat the time-step
check use the following from the repository root.

```python
from geometrodynamics.bulk.two_flux_evolution import RESONANCE, Radial, evolve, tf
m = Radial(tf.static_space(0.1, RESONANCE), 52)
result = evolve(m, 1e-6, 1, 0.25)
print(result["gain"], result["maxima"])
```

The finite runs show phase-dependent amplification inside a linearly oscillatory window.
They leave the long-time endpoint, excitation of angular modes, and the effect of a detector
open. The larger launches above give one point of a map of detuning versus initial amplitude. A useful
next test is to register that map and measure whether the
width of the amplification interval scales with amplitude.

Run from the repository root. The archive contains the 18 comparisons followed by four
exploratory extensions. Each run index in probe.json corresponds to its zero-based CSV.
Initial fields are saved for the two forward resonant launches at 52 points. Reverse the five
time derivatives for the other phase. The plotting command uses the committed traces.

```bash
OPENBLAS_NUM_THREADS=1 python -m experiments.closure_ledger.two_flux_evolution_probe --extended --out /tmp/two-flux-run
OPENBLAS_NUM_THREADS=1 python -m pytest -q tests/test_two_flux_evolution.py
python -m experiments.closure_ledger.plot_two_flux_evolution
```
