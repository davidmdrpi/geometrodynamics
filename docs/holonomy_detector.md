# A gauge holonomy as the throat detector: held and radiating backgrounds

23 December 2026. [Protocol](holonomy_detector_prereg.md) ·
[module](../geometrodynamics/waves/holonomy_detector.py) ·
[probe](../experiments/closure_ledger/holonomy_detector_probe.py) ·
[tests](../tests/test_holonomy_detector.py)

**Result.** Freezing the handle and using its gauge holonomy as the detector variable removes the
sign problem of the breathing neck: the inertia is positive. It does not yet give a detector.

- **The registered verdict is "unresolved",** because one numerical gate failed. Of the four predictions H1
  and H3 failed. H2 and H4 met their thresholds, H2 for a different reason than the one given.
- **The returning wave is not the problem.** For nonspherical waves that graze the mouths it comes back
  with the right phase, to about 0.01 to 0.03.
- **The charged background is, in this model.** The holonomy feels the field only through a charged
  background. If that background obeys its own wave equation, even a weak contact reads a vector nearly
  orthogonal to the target. The part that reads complex-conjugate amplitudes is 0.3 times the size of the
  part that reads the amplitudes themselves.

*Scope.* The model is driven and projected: one gauge mode, prescribed sources and no local Gauss
constraint. The negative conclusion is for this model only.

*Corrected after review* (davidmdrpi/geometrodynamics#423): the accuracy of the held contact, the readout
time and the gauge scope.

## Setup

The mode is A = θ(t) c ds/ρ³, with 1/c = ∮ds/ρ³. It is static, sits in the neck and is odd across it. It
exists only if charge does not flip around the handle; with the charge-conjugating (Alice) lift there
is no such mode. A background φ₀ of harmonic k, held by sources at the mouths, couples θ to a charged
fluctuation χ of the same k:

$$\langle h,\chi\rangle=-c\oint(\phi_0\chi'-\chi\phi_0')\,ds,\qquad D=c^2\oint\frac{\phi_0^2}{\rho^3}\,ds .$$

D is the counterterm. In [the launch test](neck_launch.md) it was supplied by hand; here gauge invariance
fixes it. There are three contacts, at 0, π and 2π, with a pulse width τ = x sin a/(k+1). Modes with
ω sin a > k + 1 can enter the neck, and x sets how strongly the pulse suppresses them.

## Registered test

Protocol, module and probe were committed together in `c752bdc`, before any contact was simulated on the
handle. E is the worst response error; the largest *target* response is 0.5.

| Prediction | a = 0.2 | a = 0.3 | Outcome |
|---|---:|---:|---|
| H1. Held, k = 20, x = 2: E < 0.2 and B < 0.2 | E 0.484, B 0.421 | E 0.431, B 0.415 | **failed** |
| H2. Held, k = 0, same τ: E > 0.3 | 2900 | 460 | met |
| H3. Held, k = 20, x = 0.5: E > 0.3 | 0.236 | 0.332 | **failed** |
| H4. Radiating, k = 20, x = 2: E > 0.3 | 2.4 × 10⁷ | 4.8 × 10⁶ | met |

| Gate | Value | Outcome |
|---|---|---|
| G1. Static stiffness against a transfer matrix | 1 × 10⁻⁸ | passed |
| G2. Mesh, cutoff, time step | at most 4.0% | passed |
| G3. Symplectic to 10⁻⁸, absolute | 5 × 10⁻⁸ in the radiating case | **failed** |

The G3 failure comes from H4 only. Its maps have entries of order 10³, and relative to their square the
defect is 10⁻¹⁴. I should have registered a relative gate. Its value depends on rounding (4 to 8 × 10⁻⁸ in
repeated runs). The verdict stays "unresolved".

H2 met its threshold because the k = 0 counterterm is 19 to 40 times the softening. That
leaves a large net stiffness, which throws the detector off. The reason I had given, waves crossing the
neck, is not enough: with that net stiffness removed by hand, E is 0.22 and 0.21, below the threshold
(exploratory).

## Why H1 failed

*Exploratory, from here on.*

A static background needs the counterterm D. A pulse of finite length needs M·D, with the
[calculated](neck_launch.md) M. In the launch test M could be adjusted. Gauge invariance fixes it at 1.

| a | x | mean phase defect | bare/passed | M | E at gauge value | E at M | E at gauge value, ideal phases |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.2 | 0.5 | 0.256 | 1.5 | 0.79 | 0.236 | 0.239 | 0.017 |
| 0.2 | 1 | 0.082 | 3.0 | 1.21 | 0.098 | 0.100 | 0.046 |
| 0.2 | 1.5 | 0.032 | 7.5 | 1.17 | 0.135 | 0.058 | 0.126 |
| 0.2 | 2 | 0.012 | 21 | 1.09 | 0.484 | 0.062 | 0.475 |
| 0.3 | 0.5 | 0.462 | 1.5 | 0.79 | 0.332 | 0.339 | 0.020 |
| 0.3 | 1 | 0.189 | 3.0 | 1.21 | 0.204 | 0.199 | 0.058 |
| 0.3 | 1.5 | 0.076 | 7.5 | 1.17 | 0.175 | 0.112 | 0.147 |
| 0.3 | 2 | 0.029 | 21 | 1.10 | 0.431 | 0.080 | 0.415 |

"Ideal phases" means mode frequencies moved by hand to obey the half-period rule exactly.

- **At x = 0.5 the waves are at fault.** They enter the neck and return with the wrong phase. This is the
  mechanism H3 described; its threshold was too high for a = 0.2.
- **At x = 2 the contact is at fault.** The error is the same with ideal phases, and the calculated M
  removes most of it. The pulse passes only 1/21 of the coupling, so the unpassed part must be 21
  times stronger, and the mismatch in the counterterm grows with it. At x = 3 the ratio is about 165 and
  every version fails.
- **In between there is a compromise.** At x = 1 to 1.5 the held detector reaches E of 0.10 to 0.20 with
  the gauge value and nothing adjusted.

So fixing the counterterm by symmetry is a constraint, not only a gift. For pulsed contacts the symmetry
picks a value that is about 10 to 20% off.

At x = 2, E is not fully converged in the time step: at a = 0.3 it is 0.431 with 20 steps per pulse width,
as registered, and 0.452 with 80.

## Weak contacts

At full coupling the radiating case runs away, so its huge E says little about the mechanism. A weak contact
(Θ = 10⁻³, x = 2) isolates the leading order. The detector ends with Σ(A_j z_j + B_j z̄_j) in the field
amplitudes z. Reading one-particle amplitudes requires B = 0 and A along the target v.

| Background | read at | a | ‖A‖/Θ | ‖B‖/‖A‖ | overlap of A with v |
|---|---|---:|---:|---:|---:|
| held | any later time | 0.2 | 1.102 | 0.0008 | 1.000 |
| held | any later time | 0.3 | 1.155 | 0.0039 | 0.998 |
| radiating | 3π − 5τ | 0.2 | 34.2 | 0.300 | 0.148 |
| radiating | 3π − 5τ | 0.3 | 31.7 | 0.291 | 0.083 |
| radiating | 3π | 0.2 | 35.3 | 0.318 | 0.143 |
| radiating | 3π | 0.3 | 32.8 | 0.308 | 0.044 |

‖B‖/‖A‖ is a ratio of amplitudes. A ratio of 0.30 is about 8% of the squared norm.

**The held contact is not accurate to 0.4%.** That is only its ‖B‖/‖A‖. Its worst action error, relative to
the largest target response, is much larger:

| Held contact | a = 0.2 | a = 0.3 |
|---|---:|---:|
| Relative worst action error | 22.0% | 35.0% |
| After matching the target's gain to ‖A‖ | 2.8% | 6.2% |

Most of it is a gain error with a known cause. The detector turns during the pulse, so the pulse selects
exp(−(ω−w_d)²τ²/2) where v has exp(−ω²τ²/2). That multiplies v_j by exp(ω_j w_d τ² − w_d²τ²/2), which predicts
‖A‖/Θ = 1.103 and 1.156. What remains after matching the gain is mostly the phase error of the waves.

**The radiating result depends on when the detector is read.** The background keeps acting after the last
contact. The registered run read it at 3π − 5τ, which was tied to where the pulses are cut off. That time is
now a separate parameter. At a fixed readout of 3π, cutting the pulses at 5τ or 7τ gives the same numbers.
At five times from 2π + 5τ to 4π the overlap stays below 0.17 and the ratio between 0.25 and 0.43, at both
angles.

A first-order integral of the coupling, without time stepping, gives the same three numbers. The check was
suggested and first done in review.

**Why it happens.** The background and the measured field obey the same wave equation on the same handle, so
they share a frequency band. A pulse slow enough for φ₀ to follow it is too slow to excite χ. A pulse that
excites χ also launches φ₀ waves, and these keep driving the detector between the contacts and after the last.

## What the gauge treatment leaves out

- **Projection.** Only the harmonic mode of A is kept. Its electric field has zero divergence. The charge
  density at first order is φ₀χ̇ − χφ̇₀, and it is not zero locally. Odd parity makes the total charge vanish;
  it does not satisfy Gauss's law at each point. The longitudinal field this charge needs is left out, and so
  are the other photon modes.
- **Sources.** A prescribed source for a charged field exchanges charge with it. The calculation assumes that
  this charge stays at the mouths and is not fed through the handle. The two sources also have a fixed
  relative phase. Both are supplied.
- **Counterterm.** The spatial covariant derivative fixes the bare quadratic term D, nothing more.
- **Frequency.** The free holonomy has no restoring force. The oscillator at 5/2 is a separate, supplied
  ingredient.

By power counting, the longitudinal field and the other photon modes act back on χ and θ at second order in φ₀,
while the coupling read by a weak contact is first order. If so, they do not change the weak-contact table,
but they could change every full-strength number. That is an argument, not a check: the constrained dynamics
have not been solved.

## What this means

| Ingredient | Status |
|---|---|
| Positive inertia, location in the neck, oddness | From the geometry, with the metric frozen |
| Bare quadratic term | From the covariant derivative, at a value that pulsed contacts do not quite want |
| Phase of the returning grazing waves | From the handle, to 0.01–0.03 at x = 2 |
| A background that switches without radiating | **Missing in this model.** It must be held from outside |
| Detector frequency 5/2 | Supplied. The free holonomy has no restoring force |
| Local Gauss law, longitudinal field, source currents | **Not solved** |
| Rigid handle, matter that holds it, untwisted bundle | Supplied |
| Discrete events, probabilities, ħ | **Not addressed.** The system is linear |

**A caution about "throat detector".** At k = 20 the background is confined near the mouths, and D equals
the static softening to numerical accuracy: the static field cannot tell that the loop is
threaded. The variable sits in the throat, but it reads the field near the mouths.

## Next test

Two things are open. The first is the constrained gauge dynamics above. The second is the background: φ₀ is made
of the same waves as χ. A heavier or self-bound background would have a
frequency gap. If the gap is far above 1/τ, the background could follow the pulse without radiating. The
question is whether the repository contains such a background, for example a localised
charged state bound at the mouths, or whether it would be one more supplied ingredient.

*Added later.* For a neutral field and spherical waves both have since been
[addressed](flux_detector.md): the Gauss law is solved exactly and the electric flux does not radiate. That page also
shows that a longitudinal field has no cross term with the holonomy in the plain Maxwell energy, which supports the
power counting above.

## Reproduce

```bash
python -m experiments.closure_ledger.holonomy_detector_probe
```

```bash
python -m pytest -q tests/test_holonomy_detector.py
```

The first archived run (`20261223T054750Z`) contains only the registered part. Later runs repeat
it with the same E, B and decisions up to rounding and add the exploratory section: `20261223T055159Z` as first
published, and
`20261223T060816Z` with the readout times and action errors added after review.
