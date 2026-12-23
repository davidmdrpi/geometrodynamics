# A neutral field and an electric flux that cannot radiate

23 December 2026. [Protocol](flux_detector_prereg.md) ·
[module](../geometrodynamics/waves/flux_detector.py) ·
[probe](../experiments/closure_ledger/flux_detector_probe.py) ·
[tests](../tests/test_flux_detector.py)

**Result.** The handle's gauge holonomy can read a *neutral* field through an electric flux that
switches without radiating. The reading works for weak contacts. The detector does not yet take over a
finite share of the field's action.

- **The background problem is solved for spherical fields.** [The last test](holonomy_detector.md) failed
  because its charged background radiated. Here the local Gauss law is solved exactly, and the flux just follows
  its charges. A weak contact reads the right vector: overlap above 0.99, action error 9 to 12%.
- **A finite transfer fails.** Splitting it into N weaker sets of contacts helps up to N = 8. The error there
  is still 0.66. After that the returning waves get out of step.
- **For the short waves this contact reads, the handle's spectrum is the limit.** With perfectly timed returns
  the same contacts would reach an error below 0.01 at N = 512. Longer contacts read longer waves, which keep better time.
  They bring the error down to 0.28, or 0.16 with a shifted detector frequency (exploratory).
- **The moving charges take or supply most of the energy.** They are prescribed, so this is a driven device.
- **All seven predictions passed, but the registered verdict is "unresolved"**, because one gate failed. The
  gate's reference was too coarse; the frequencies it was meant to check are right.

*Scope.* Rigid handle, spherical waves (k = 0), a charge that keeps its sign round the handle. The system is linear.

## The model

The action is −¼Z(φ)F² plus a neutral conformal scalar φ. For spherical fields the only electric variable is the
flux Φ = ρ³ZE_s. Gauss's and Ampère's laws are

$$\partial_s\Phi=\text{charge},\qquad \partial_t\Phi=-\text{current}.$$

The flux at a point changes only when charge passes it, and it has no waves. One number is left over, the
constant flux Π round the loop. It is conjugate to the holonomy θ, and the energy is exactly

$$H=\frac12\oint\frac{(\Pi+\Phi)^2}{\rho^3Z(\phi)}\,ds+H_\phi .$$

With Z = 1 + gφ + … the linear coupling is −gΠ∮Φφ/ρ³ ds. The square is ½ζg²∮Φ²φ²/ρ³ ds with
ζ = 1 − Z″/(2g²): 1 for linear Z, ½ for an exponential, 0 for linear 1/Z.

- **A static electric field alone does not couple.** It is a gradient, the holonomy mode is harmonic, and
  the two are orthogonal. The dependence of Z on φ breaks that orthogonality.
- **The neutral geometric coupling gθ̇∫f η·∇φ is the same coupling** with f in the place of the electrostatic
  potential. Only the square differs: ½⟨h, φ⟩² instead of the local one.

The contacts are charge shells. A charge −2 sits at the neck centre, and two shells of +1 move out to 2b and back.
Their distance is a Gaussian in time of width τ = 2b, so their top speed is 0.61 of the speed of light. One
triple is three contacts, at 0, π and 2π.

## Registered test

Protocol, module and probe were committed together in `cf8c5c9`, before any contact was simulated on the handle.
The error is the worst action error divided by sin²Θ, the largest target response.

| Prediction | a = 0.08 | a = 0.10 | a = 0.12 | Outcome |
|---|---:|---:|---:|---|
| P1. Weak odd shells: below 0.15 | 0.120 | 0.106 | 0.093 | passed |
| P2. Weak geometric control: below 0.15 | 0.057 | 0.050 | 0.044 | passed |
| P3. Weak even shells: worse than odd | 0.641 | 0.632 | 0.621 | passed |
| P4. Full strength, ζ = 1: above 0.6 | 1.000 | 1.000 | 0.998 | passed |
| P4. Full strength, ζ = 0: above 0.6 | 2.88 | 2.61 | 2.34 | passed |
| P4. Full strength, geometric: above 0.6 | 0.999 | 0.997 | 0.994 | passed |
| P5. Split into N triples: above 0.3 for every N | | | 0.660 at best | passed |
| P6. Coherence formula, to 2% | | | off by at most 0.003% | passed |
| P7. N = 512 is dephasing alone, to 0.05 | | | 0.9996 and 0.9996 | passed |

| Gate | Value | Outcome |
|---|---|---|
| G1. Mode frequencies, to 10⁻⁷ | 4 × 10⁻⁶ | **failed** |
| G2. Mesh, cutoff, time step, to 5% | at most 0.2% | passed |
| G3. Symplectic, relative, to 10⁻⁸ | 6 × 10⁻¹¹ | passed |

**G1 was my mistake.** It compared the frequencies with `handle_spectrum` on its base mesh, and that mesh is itself
off by 4 × 10⁻⁶ at its highest mode. With the reference mesh bisected the two agree to 3 × 10⁻¹², and
direct shooting confirms them. The protocol says a failed gate means unresolved, so the verdict stays.

**P7 was a weak test.** At N = 512 both errors are close to 1, so they could hardly disagree. The table in the next
section shows the comparison where it means something.

**An independent check.** Evolving φ on a grid together with Π and θ, with no modes, reproduces the detector's
amplitude for all 24 contacts of the N = 8 schedule to 0.7%. At full strength the detector's small remaining
amplitude agrees only once the mode cutoff is raised to 8/b. The error stays 0.998.

The other registered diagnostics of the weak contacts, at a = 0.08, 0.10 and 0.12. Mismatch and mixing are
relative to sin²Θ.

| | Odd shells | Geometric | Even shells |
|---|---|---|---|
| Overlap with the target vector | 0.995, 0.996, 0.996 | 0.999, 0.999, 0.999 | 0.91, 0.91, 0.92 |
| Conjugate over direct response | 0.012, 0.009, 0.007 | 0.003, 0.002, 0.001 | 0.30, 0.29, 0.28 |
| Worst mismatch of detector gain and field loss | 5.8, 3.5, 2.3 | 4.6, 2.8, 1.9 | 14.5, 9.0, 6.1 |
| [Frequency mixing](phase_width.md) Σ\|β\|² | 3.0, 1.8, 1.0 × 10⁻⁴ | 1.9, 0.9, 0.4 × 10⁻⁵ | 0.16, 0.15, 0.13 |
| Work by the charges over detector energy gain | 101, 25, 3.7 | −96, −44, −24 | 241, 87, 34 |

**A weak reading is not yet a clean one.** The mismatch comes from the square, which is of the same order as the
transferred action. With ζ = 0 it drops to 0.11 and 0.08 at a = 0.08 and 0.12. Splitting also removes it: at N = 8
it is 0.018.

## What limits a finite transfer

N triples, each at angle Θ/N, a = 0.12, Θ = π/4. The first two columns were registered, the last two are
exploratory.

| N | simulated | dephasing alone | same contacts, perfect returns | no square (ζ = 0) |
|---:|---:|---:|---:|---:|
| 1 | 0.998 | 0.086 | 0.998 | 2.34 |
| 2 | 0.944 | 0.218 | 0.943 | 0.400 |
| 4 | 0.802 | 0.394 | 0.788 | 0.414 |
| 8 | **0.660** | 0.517 | 0.530 | 0.518 |
| 16 | 0.667 | 0.732 | 0.294 | 0.732 |
| 32 | 0.855 | 0.863 | 0.146 | 0.864 |
| 64 | 0.942 | 0.942 | 0.071 | 0.943 |
| 512 | 1.000 | 1.000 | 0.009 | 1.000 |

*Dephasing alone* multiplies ideal exchanges and the free phases of the waves in order. It uses the spectrum and one
contact's shape, with nothing fitted. *Perfect returns* means mode frequencies moved by hand to 5/2, 9/2, ….

- **The contacts are not the obstacle in principle.** With perfect returns their error falls as 1/N.
- **The returning waves are.** From N = 32 on, the simulated error is the dephasing error to 0.01. The rms phase
  defect is 0.30 per triple, and it adds up from one triple to the next.
- **This is the reading fixed in the protocol:** P5 holds and P7 passes, so spectral dephasing limits the
  registered schedule. The failed gate makes it provisional; the exploratory columns support it.
- **There is an optimum in between,** as suggested in discussion before the run. For these contacts it is too
  high to be useful, with or without the square.

## Longer contacts

*Exploratory. The values below were found after seeing the results above.*

The registered contact reads waves with a mean ωb of 0.64, a wavelength of about ten neck radii. Longer contacts
read longer waves. The shells and the largest separation 2b stay the same; a = 0.12, ζ = 1.

| τ | mean ω | modes read | best N | error | with shifted w_d and spacing |
|---:|---:|---:|---:|---:|---:|
| 2b | 44.8 | 31 | 8 | 0.66 | 0.50 (N = 16, w_d = 2.515) |
| 4b | 23.3 | 16 | 32 | 0.44 | 0.38 (N = 32, w_d = 2.505) |
| 8b | 12.1 | 8 | 32 | 0.29 | 0.21 (N = 32, w_d = 2.504) |
| 16b | 6.7 | 4 | 64 | 0.28 | 0.16 (N = 32, w_d = 2.507) |

- **Spectrum or schedule?** For the registered contact it is the spectrum: the best common timing found only
  reaches 0.50. Reading longer waves is a change of schedule, and it helps more.
- **It costs localisation.** At 16b only about four modes are left in what the detector reads.
- **The shifts come from a local search** over two numbers, w_d and the spacing. A better pair may exist, and
  nothing was tested at another mouth angle. The spacing changes by at most 0.04%.

## Where the energy goes

Energy received, for a state of unit action along v (a = 0.12, averaged over its phase):

| Contacts | field | detector | moving charges |
|---|---:|---:|---:|
| τ = 2b, N = 2 | +75.2 | +0.08 | −75.3 |
| τ = 2b, N = 8 | +15.0 | +0.55 | −15.6 |
| τ = 2b, N = 64 | −1.24 | +0.10 | +1.14 |
| τ = 16b, shifted, N = 32 | −3.04 | +1.15 | +1.90 |

With few strong contacts the charges heat the field, through the square. With many weak ones they carry energy
away. That part is not special to this model. Moving a unit of action from a wave at ω to an oscillator at 5/2 leaves
ω − 5/2 over, and whatever switches the contact must take it. A single weak triple with ζ = 0 shows it alone: the
charges take 38 and 17 times the detector's gain at a = 0.08 and 0.12, close to (mean ω − 5/2)/(5/2). The
[first detector](antipodal_detector.md) already showed it: of 1.106 lost by the field, 0.356 went into the
switching. A detector that stands on its own must include that agent.

## Can a static geometry supply the coupling?

Not this one. θ̇f η·∇φ is linear in F_{0i} and has no other time index, so it is odd under t → −t, a symmetry of
every static metric. The volume form does not help. On a spherical neck a reflection removes every
term with one, and a non-orientable handle has none.

The nearest term that static geometry allows is F^{μν}∇_μf ∇_νφ, with f a curvature scalar. It couples θ̇ to φ̇.
Up to a sign and a total derivative it equals φ J^μ∇_μf, with J the electric current. A field redefinition
therefore moves it into whatever supplies the force on θ. It adds nothing by itself.

## The Alice bundle: a restoring force, but no neutral coupling

*Derived, not part of the registered test.* The mechanism was proposed in discussion of this work: a 5-plet Higgs
S₀ ∝ diag(1, 1, −2) breaks SO(3) to O(2), and the flat direction that survives the Alice twist gets a mass.

**The mass is right.** The Alice monodromy h = diag(1, −1, −1) preserves S₀, fixes T₁ and flips T₂ and T₃. The
Higgs gives T₁ and T₂ the same mass m and leaves T₃, the charge, massless. The harmonic one-form in the T₁
direction has no curl and no divergence, so with a uniform Higgs its frequency is exactly m. That is a restoring
force from an action, which the U(1) model lacks.

**The value is still an input.** The half-period rule needs m = 1/2, 5/2, 9/2, … in units of the inverse
bulk radius for an odd coupling. Nothing here fixes the Higgs scale to that size.

**The massive flux has waves.** For a massive field the spherical equations give, with Φ = ρ³E_s,

$$\partial_t^2\Phi=\rho^3\partial_s(\rho^{-3}\partial_s\Phi)-m^2\Phi ,$$

so ω² = m² + μ². The constant flux has μ = 0 and is the holonomy mode. The others are waves, with μ = 2.0, 3.2, 4.2, … at
a = 0.1. A background flux along T₁ radiates when it is switched, in the band of the measured field.

**The unbroken charge forbids the neutral coupling.** T₁ has charge ±1 under T₃. A neutral field in a neutral
background, such as the massless T₃ flux, cannot mix with it at linear order. In the 5-plet the charge ±1 components
are the ones the gauge field absorbs; the physical ones have charge 0 and ±2. A linear coupling needs a background
of charge ±1, which brings back the charged background of the last test.

| | Massless U(1) flux | Massive T₁ mode |
|---|---|---|
| Switches without radiating | yes, if spherical | no |
| Restoring force | no | yes, at m |
| Exists with the Alice twist | no | yes |
| Couples linearly to a neutral field | yes, through Z(φ)F² | only in a charged background |

## What this means

| Ingredient | Status |
|---|---|
| Background that switches without radiating | Solved for spherical flux |
| Local Gauss law | Solved exactly for spherical fields |
| Linear coupling to a neutral field | From Z(φ)F². The function Z is supplied |
| Weak reading of the right vector | Yes, to 9–12% |
| Transfer of a finite share of the action | **Not reached:** 0.66 as registered, 0.16 at best in exploration |
| Energy balance without an outside agent | **No.** The charges are prescribed and dominate it |
| Source that balances Φ² in the scalar equation | Supplied. Its absence matters at second order in gΦ, so not for weak contacts |
| Detector frequency 5/2 | Supplied |
| Rigid handle, untwisted bundle | Supplied |
| Nonspherical waves | Not tested |
| Discrete events, probabilities, ħ | **Not addressed** |

## Next test

- **Longer contacts at held-out mouth angles.** The frequency shift should be calculated from the softening of Π by the
  field, not searched for. The registered question would be whether the error falls below 0.2.
- **Charges with their own equation of motion.** Then the energy they take or supply is part of the model.

## Reproduce

```bash
python -m experiments.closure_ledger.flux_detector_probe
```

```bash
python -m pytest -q tests/test_flux_detector.py
```

The first archived run, `20261223T072025Z`, contains only the registered part. The second, `20261223T073204Z`, repeats
it with the same numbers and adds the exploratory section.
