# A neutral field and an electric flux that cannot radiate

23 December 2026. [Protocol](flux_detector_prereg.md) ·
[module](../geometrodynamics/waves/flux_detector.py) ·
[probe](../experiments/closure_ledger/flux_detector_probe.py) ·
[tests](../tests/test_flux_detector.py)

**Result.** The handle's gauge holonomy reads a *neutral* field through an electric flux that switches without
radiating, and it takes a finite share of that field's action. The registered schedule moves about 22% of the target
packet's action into the detector at N = 8. It was asked for 50%, and it misses that with a relative worst-case
error of 0.66.

- **The background problem is solved for spherical fields.** [The last test](holonomy_detector.md) failed
  because its charged background radiated. Here the local Gauss law is solved exactly, and the flux just follows
  its charges. A weak contact reads the right vector: overlap above 0.99, action error 9 to 12%.
- **The transfer is balanced in action.** The field loses what the detector gains: 22.06% and 22.07% at N = 8, and
  23.51% for both at N = 16. A longer contact found afterwards moves 45.68% (exploratory).
- **It survives without the balancing source.** The registered model adds a source by hand that keeps the even scalar
  waves at rest. Without it the three shares are 17%, 20% and 29% (exploratory).
- **The returning waves limit the accuracy.** The short waves this contact reads come back out of step. With perfectly
  timed returns the same contacts would move 49.99% at N = 512, with an error below 0.01. Near the best N the
  contacts themselves add errors too.
- **The energy is not balanced without an outside agent. This is the main physical obstacle left.** Whatever moves
  the charges puts in 28 times the detector's energy gain at N = 8. It takes out 16 times that gain at N = 16, and
  1.7 times for the longer contact. *Added later:* [charges that move by themselves](charge_clock.md) take up
  this difference.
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
triple is three contacts, at 0, π and 2π. (The registered code had every charge reversed. That changes no score,
and the code now matches this description and the protocol.)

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

**What P5 measures.** Its error is the worst case over all field states, against a requested response of sin²Θ, half
of the packet's action. It does not say whether action moves. The protocol concludes from P5 that the detector
"cannot take a finite share of the action". That does not follow, and it is wrong: 22% moves. The review of this work
pointed it out.

**G1 was my mistake.** It compared the frequencies with `handle_spectrum` on its base mesh, and that mesh is itself
off by 4 × 10⁻⁶ at its highest mode. With the reference mesh bisected the two agree to 3 × 10⁻¹², and
direct shooting confirms them. The protocol says a failed gate means unresolved, so the verdict stays.

**P7 was a weak test.** At N = 512 both errors are close to 1, so they could hardly disagree. The direct comparison
in the next section does not have that problem.

**An independent check.** Here φ is evolved on a uniform grid together with Π and θ, without modes, through all 24
contacts of the N = 8 schedule. The table gives |z_grid − z_modal| / |z_modal| for the detector's complex amplitude z
at the end, for the packet v at phases 0 and π/2.

| Grid cells per b | Against the registered mode cutoff, 4/b | Against cutoff 8/b | Share moved |
|---:|---:|---:|---:|
| 16 | 2.0%, 2.1% | 1.5%, 1.6% | 21.44% |
| 32 | 0.82%, 0.83% | 0.28%, 0.29% | 21.90% |
| 64 | 0.63%, 0.64% | 0.07%, 0.07% | 21.98% |

The grid converges at second order to the finer mode run, which gives 22.00%. What is left against the registered
run is its mode cutoff. At N = 1 that cutoff matters more. The detector's amplitude there is less than a tenth of the
packet's and is off by 9 to 21%, so the share is 0.43% and not 0.35%. P4 is not affected.

The other registered diagnostics of the weak contacts, at a = 0.08, 0.10 and 0.12. Mismatch and mixing are
relative to sin²Θ.

| | Odd shells | Geometric | Even shells |
|---|---|---|---|
| Overlap with the target vector | 0.995, 0.996, 0.996 | 0.999, 0.999, 0.999 | 0.91, 0.91, 0.92 |
| Conjugate over direct response | 0.012, 0.009, 0.007 | 0.003, 0.002, 0.001 | 0.30, 0.29, 0.28 |
| Worst mismatch of detector gain and field loss | 5.8, 3.5, 2.3 | 4.6, 2.8, 1.9 | 14.5, 9.0, 6.1 |
| [Frequency mixing](phase_width.md) Σ\|β\|² | 3.0, 1.8, 1.0 × 10⁻⁴ | 1.9, 0.9, 0.4 × 10⁻⁵ | 0.16, 0.15, 0.13 |
| External work over detector energy gain | 101, 25, 3.7 | −96, −44, −24 | 241, 87, 34 |

External work is inferred from the energy changes of field and detector. For shells it is done by whatever moves the
charges. The geometric control has no charges; there it is done by whatever switches the coupling.

**A weak reading is not yet a clean one.** The mismatch comes from the square, which is of the same order as the
transferred action. With ζ = 0 it drops to 0.11 and 0.08 at a = 0.08 and 0.12. Splitting also removes it: at N = 8
it is 0.018.

## How much moves, and what limits it

N triples, each at angle Θ/N, a = 0.12, Θ = π/4. The requested share of the packet along v is 50%. The two middle
error columns were registered; the rest is exploratory.

| N | share moved | error, simulated | error, dephasing alone | direct difference | error with perfect returns |
|---:|---:|---:|---:|---:|---:|
| 1 | 0.35% | 0.998 | 0.086 | 0.995 | 0.998 |
| 2 | 3.22% | 0.944 | 0.218 | 0.924 | 0.943 |
| 4 | 11.74% | 0.802 | 0.394 | 0.759 | 0.788 |
| 8 | 22.07% | **0.660** | 0.517 | 0.512 | 0.530 |
| 16 | **23.51%** | 0.667 | 0.732 | 0.115 | 0.294 |
| 32 | 10.38% | 0.855 | 0.863 | 0.025 | 0.146 |
| 64 | 3.97% | 0.942 | 0.942 | 0.004 | 0.071 |
| 512 | 0.02% | 1.000 | 1.000 | 0.00007 | 0.009 |

- *Share moved* is the detector's gain, averaged over the packet's phase. The phase changes it by 0.3 points at N = 8
  and 0.02 at N = 16. The field's average loss agrees to 0.01 points from N = 8 on. For the worst input the two
  differ by 0.9% of its action at N = 8.
- *Dephasing alone* multiplies ideal exchanges and the free phases of the waves in order. It uses the spectrum and one
  contact's shape, with nothing fitted.
- *Direct difference* is the largest difference between the simulated and the dephasing-only detector action, over
  sin²Θ. It was proposed in review and, unlike the errors, does not saturate.
- *Perfect returns* means mode frequencies moved by hand to 5/2, 9/2, ….

What it shows:

- **With perfect returns the contacts would work.** Their error falls as 1/N.
- **From N = 32 on, dephasing explains the result.** The direct difference is 0.025 there and keeps falling. The rms
  phase defect is 0.30 per triple, and it adds up from one triple to the next.
- **Near the optimum the contacts matter as well.** At N = 8 the direct difference is 0.51.
- **The optimum is at N = 8 to 16,** as suggested in discussion before the run. The share is largest at 16 and the error
  smallest at 8. Without the square (ζ = 0) the smallest error is 0.40, at N = 2.
- **The schedule reads a slightly different packet better than v.** For the best one the share is 32% at N = 8 and
  37% at N = 16.
- **The reading fixed in the protocol** is that P5 holds and P7 passes, so spectral dephasing limits the registered
  schedule. The failed gate makes it provisional; the exploratory columns support it.

## Longer contacts

*Exploratory. The values below were found after seeing the results above.*

The registered contact reads waves with a mean ωb of 0.64, a wavelength of about ten neck radii. Longer contacts
read longer waves. The shells and the largest separation 2b stay the same; a = 0.12, ζ = 1.

| τ | mean ω | modes read | best N | error | share | with shifted w_d and spacing | error | share |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 2b | 44.8 | 31 | 8 | 0.66 | 22.1% | N = 16, w_d = 2.515 | 0.50 | 32.2% |
| 4b | 23.3 | 16 | 32 | 0.44 | 35.8% | N = 32, w_d = 2.505 | 0.38 | 39.5% |
| 8b | 12.1 | 8 | 32 | 0.29 | 39.6% | N = 32, w_d = 2.504 | 0.21 | 45.5% |
| 16b | 6.7 | 4 | 64 | 0.28 | 40.3% | N = 32, w_d = 2.507 | 0.16 | 45.7% |

- **Spectrum or schedule?** For the registered contact it is the spectrum: the best common timing found only
  reaches 0.50. Reading longer waves is a change of schedule, and it helps more.
- **The rows read different packets.** v changes with the contact, so the shares do not compare one packet.
- **It costs localisation.** At 16b only about four modes are left in what the detector reads.
- **The shifts come from a local search** over two numbers, w_d and the spacing. A better pair may exist, and
  nothing was tested at another mouth angle. The spacing changes by at most 0.04%.

## Without the balancing source

*Exploratory.*

The registered model adds a source that cancels the Φ² term in the scalar equation. At finite strength that term is
not small, so here the source is dropped. The even scalar waves then evolve with everything else, on the grid, with
Z = 1 + gφ. The charges drive them and not the packet, so their size depends only on the schedule.

| | N = 8 | N = 16 | longer contact | the same, w_d = 2.514 |
|---|---:|---:|---:|---:|
| Share moved with the source | 22.1% | 23.5% | 45.7% | |
| Share moved without it | 17.0% | 19.7% | 29.2% | 41.2% |
| gφ in the even waves | −0.37 to 0.52 | −0.17 to 0.17 | 0.00 to 0.09 | 0.00 to 0.09 |
| Energy left in them, over the detector's gain, for the largest packet | 140 | 72 | 0.03 | 0.02 |

- **The transfer does not need the source.** It gets smaller, and gain and loss still agree to 0.02 points.
- **Part of the drop is timing.** The even field changes the loop integral and with it the detector's frequency.
  Shifting w_d once more recovers most of the drop for the longer contact.
- **The flux does not radiate, but it can shake the neutral field.** Short contacts leave even waves behind, and
  their energy does not come back to the charges. After long contacts little is left, because the even field just
  follows the charges. The last row is a lower limit. It uses the largest packet that keeps the detector in tune, as
  for the loan below, and was corrected with it.

For a slow contact the even field agrees with a direct static solution to 0.3%.

## Where the energy goes

Energy received, for a packet of unit action along v (a = 0.12, averaged over its phase):

| Contacts | packet's own energy | field | detector | outside agent |
|---|---:|---:|---:|---:|
| τ = 2b, N = 2 | 44.8 | +75.2 | +0.08 | −75.3 |
| τ = 2b, N = 8 | 44.8 | +15.0 | +0.55 | −15.6 |
| τ = 2b, N = 16 | 44.8 | −10.3 | +0.59 | +9.7 |
| τ = 16b, shifted, N = 32 | 6.7 | −3.04 | +1.15 | +1.90 |

Two ratios say what a detector without an outside agent would have to handle (proposed in discussion). The first is the
net external work W. The second is the peak loan U: pulling the shells apart costs electrostatic energy, which comes
back when they recombine.

| Over the detector's energy gain | N = 8 | N = 16 | longer contact |
|---|---:|---:|---:|
| Net external work W | +28.2 | −16.4 | −1.66 |
| Frequency gap, −(mean ω − w_d)/w_d | −16.9 | −16.9 | −1.67 |
| Peak loan U, times g²J | 8.9 × 10⁻⁴ | 2.1 × 10⁻⁴ | 8.3 × 10⁻⁵ |
| Largest g²J that keeps the detector in tune | 5.5 × 10⁻⁶ | 2.7 × 10⁻⁶ | 1.4 × 10⁻⁶ |
| g\|φ\| there | 0.30 | 0.21 | 0.013 |
| Peak loan U there, the lower limit | 160 | 76 | 61 |

- **Better contacts cannot remove the net work.** Moving a unit of action from a wave at ω to an oscillator at w_d
  frees ω − w_d, and whatever switches the contact must take it. At N = 16 and for the longer contact that is nearly
  all of W. Reading longer waves makes it smaller. At N = 8 the square also heats the field, by 45 times the
  detector's gain.
- **The loan depends on the coupling.** The schedule fixes only g times the charge, so U is known up to g²J, where J
  is the packet's action. The detector's own flux limits J: it sources a static even field, which lowers the
  detector's frequency by w_d²g²J/16b². When that shift exceeds the angle per unit time, the detector falls out of
  step. A smaller packet needs a larger loan, as 1/J.
- **What this means for free charges.** Suppose U is all the energy their motion has, and the same charges make every
  contact. Then they keep roughly the prescribed motion only if W is small compared with U. For the largest packet
  above, W is 17% of U at N = 8, 22% at N = 16 and 3% for the longer contact. Smaller packets do better.
  [Charges that move by themselves](charge_clock.md) test this.

*Corrected with [charge_clock.md](charge_clock.md).* The first version limited the packet only by g|φ| < 1. It gave
14, 3.4 and 0.0096 as lower limits of the loan, and said that the longer contact would need g|φ| below 0.024. It had
missed the shift by the detector's own flux, which is stricter.

The gap is not special to this model. A single weak triple with ζ = 0 shows it alone: the agent takes 38 and 17 times
the detector's gain at a = 0.08 and 0.12, close to (mean ω − 5/2)/(5/2). In the [first detector](antipodal_detector.md)
the field lost 1.106 and 0.356 of it went into the switching. None of this work is irreversible: the map is
symplectic and could be run backwards. The nearest thing to a loss is the energy left in the even waves above.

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
| Transfer of a finite share of the action | **Yes:** 22 to 24% of the packet as registered, 46% at best in exploration |
| The requested 50% response | **Missed:** worst-case error 0.66 as registered, 0.16 at best in exploration |
| Action balance | Gain and loss agree to 0.01 points on average from N = 8 on |
| Energy balance without an outside agent | **No. The main obstacle left.** The charges are prescribed |
| Source that balances Φ² in the scalar equation | Supplied in the registered test, but not needed: 17 to 29% moves without it (exploratory) |
| Detector frequency 5/2 | Supplied |
| Rigid handle, untwisted bundle | Supplied |
| Nonspherical waves | Not tested |
| Discrete events, probabilities, ħ | **Not addressed** |

## Next test

- **Charges with their own equation of motion.** They would have to lend and take back U, and absorb the frequency
  gap. Then the energy budget is closed inside the model. *Added later:* [done](charge_clock.md).
- **Longer contacts at held-out mouth angles.** The frequency shift should be calculated from the softening of Π by the
  field, not searched for. The registered question would be whether the error falls below 0.2.

## Reproduce

```bash
python -m experiments.closure_ledger.flux_detector_probe
```

```bash
python -m pytest -q tests/test_flux_detector.py
```

The first archived run, `20261223T072025Z`, contains only the registered part. The second, `20261223T073204Z`, adds the
exploratory curves. The third, `20261223T084636Z`, adds the action shares, the direct difference, the grid check, the
two energy ratios and the runs without the balancing source, all made after review. The registered numbers agree to
rounding error in all three. The first two call the external work `work_by_charges`.
