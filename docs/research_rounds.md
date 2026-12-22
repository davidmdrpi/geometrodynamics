# Research rounds

Round-by-round write-ups, moved unchanged from the README in December 2026 because the
README had passed the size GitHub displays. They record what each round found when
it was written; the README table and the [claims ledger](claims_ledger.md) carry later
corrections.

## Watch the geometry route a wave (PR #242)

Most of the recent arc reached the throat through algebra. `viz/throat_wavefront.py`
goes back the other way and asks what a classical wave does when the geometry
alone is allowed to act on it — and every stage of it is watchable.

**Three surfaces on one clock**, because the comparison needs all three terms:
the **bare S²** (the canonical picture: point → expanding ring → great circle →
contracting ring → antipodal focus), the same sphere with both caps cut out and
**sealed by a mirror** (what merely cutting holes does), and the same cut sphere
with the mouths **joined by a neck** (what opening a second route does).

The neck is a genuine **catenoid** — the minimal surface of revolution, `H = 0`,
`r = b cosh(z/b)`. Matching circumference *and* arclength slope at the mouth
fixes it from the mouth angle alone, `b = sin²a`, `L = sin 2a`, and its
curvature genuinely **varies**: exactly `−1` at each mouth (the sphere's `+1`
with its sign flipped) deepening to `−1/sin⁴a` at the waist. Each mouth is one
finite-volume face shared by a sphere cell and a neck cell, so the coupled solve
conserves its discrete energy to round-off (`~1e-15`).

With no fitted parameter anywhere, the wave reports the handle:

| finding | measured |
|---|---|
| the bare front sweeps each point once — a pulse cannot meet itself | max arrival count **exactly 1**, no second front anywhere |
| a sealed mouth sends a front back home; an open one does not | source-side second fronts: **12.7%** sealed vs **0%** open |
| the open/sealed echo delay **is** the neck length | `1.0024` vs `L = 0.9975` (0.49%) |
| of the energy that reaches the mouth, most crosses | transmission **91.4%** at `a = 0.75`, by integrated flux |
| a gluing twist aims where the bulk energy lands | antipodal precursor `0.477` ahead of the geodesic focus, `6.3×` the untwisted throat |
| torus vs Klein bottle is hidden at `τ ∈ {0, π}` | difference `0.0000` there, `~0.3` elsewhere |

Two things worth stating plainly. `∫K dA = −2π[r']` for any surface of
revolution, so **`χ = 0` tests the `C¹` join and not the profile** — it is not
evidence for the catenoid. And **mirror suppression is an amplitude ratio at one
point in time while transmission is an energy ratio at the mouth**; they are two
views of one fact and are not interchangeable.

The last row is the sharpened inner/outer statement: intrinsic spherical
symmetry and extrinsic orientation asymmetry coexist, and it takes a twist
that breaks the source's meridian mirror to make the orientation observable.

```bash
python -m experiments.closure_ledger.geometric_wave_refocusing_probe
# Verdict: GEOMETRY_ALONE_ROUTES_THE_WAVE  (8/8)
```

```python
from geometrodynamics.viz import (
    BareSphereSim, ThroatWaveSim, plot_wavefront_panel, run_throat_animation)

anim = run_throat_animation(ThroatWaveSim(mode="throat", mouth_angle=0.75,
                                          twist_steps=96))

sim = ThroatWaveSim(mode="throat", mouth_angle=0.75, twist_steps=96)
sim.advance_to(1.4)
plot_wavefront_panel(sim)   # both hemispheres, the neck interior, the map
```

Full write-up: `docs/geometric_wave_refocusing_research_plan.md`.

## What a wavefront has to be like to fold (PR #243)

The companion to the wave study above asks the *prior* question — not what a
wave does on a surface that already has a throat, but **what kind of wavefront
can fold at all**. It is answered with focal geometry; the closed forms are
exact, and the topology is measured *independently of them*, from the front's
own area element.

Two concentric spheres with a **flat** bulk between them. Along a straight ray
`b = r sin α` is conserved, so a ray launched inward reaches radius `b` and no
deeper.

- **A point source does not fold *here*.** Its front is the metric sphere, whose
  signed area element `t² sin θ` never changes sign — it crosses at `t = ΔR` and
  fills its own void. This is a fact about the *flat bulk*, not about point
  sources: on `S²`/`S³` the same source focuses on the antipode at `t = πR`,
  which the wave study measures directly.
- **A circle folds *coherently*.** Any curved extended source has a focal set,
  so a ring is not special for folding — it is special for folding all at once.
  Its tube's area element `t(ρ + t cos v)` first changes sign at `t = ρ`, where
  the *whole ring* arrives at the centre together (equidistant to `4.4e-16`);
  for `t > ρ` it stays singular at two axis points separating as `√(t² − ρ²)`.

Detected from the area element alone — no radius of curvature consulted — the
fold lands at `1.019806` against `ρ = 1.019804`, and reproduces `ρ` on four
unrelated rings to ~`1e-6`.

**The core result.** The ring whose caustic lands on the inner sphere
(`cos θ₀ = R_in/R_out`) launches at exactly the grazing angle
`sin α = R_in/R_out`, tangent to that sphere — both errors identically `0`. The
ring that focuses on the throat and the ray that grazes it are the same ring,
and it forms at `t = √(R_out² − R_in²)`.

**Acceptance is asymmetric; propagation is not.** Outer → inner accepts **19.1%**
of the hemisphere (Monte-Carlo 19.3%), inner → outer **100%** — a **5.2×**
difference in the *measure of launch directions that connect*. Every individual
ray is reversible, and the probe asserts it. No symmetry is broken; the ordering
of the two radii is the whole of it.

```bash
python -m experiments.closure_ledger.ring_caustic_defect_probe
# Verdict: WHOLE_RING_FOCUSES_AT_ONE_POINT  (8/8)

python scripts/geometrodynamics_v40_ring_defect.py --still ring_defect.png
```

Scope: a flat bulk (a curved one is accepted only where `r/√f(r)` is monotone,
and refused otherwise — a photon sphere breaks the argument). Nothing here is
dynamical; no throat is shown forming, which would need backreaction. A
wavefront caustic is not yet a topological defect of the geometry. Full
write-up: `docs/ring_caustic_defect_research_plan.md`.

## The geometry itself, restored (one continuous S²)

The archive rendered BAM as **one continuous surface** whose radius carried the
field, nested between two fixed shells like Russian dolls
(`archive/geometrodynamics_v39.py`). #242 and #243 replaced that with maps,
strips and meridional sections — correct, measurable, and no longer the thing
you could look at. `viz/warped_sphere.py` puts the object back, and this time
the warp is **solved**:

```
r(θ, φ, t) = R_mid + Δ · tanh( g · u(θ, φ, t) / u_ref )
R_inner = 0.74   R_mid = 1.00   R_outer = 1.26
```

The radii are deliberately the vacuole of `radial_caustic.py`, so the shell that
module's ring caustic lands on is the same inner doll drawn here.

- **One closed surface.** It carries its own poles and its `φ` seam matches to
  `2.4e-16` — nothing cut out of it. That is what makes *"a pulse sweeps every
  point once and fills its own void"* a statement about a closed manifold, and
  therefore why a **ring** is what a throat needs.
- **Nested, never touching.** Over a full return the radius stays in
  `[0.7594, 1.2226]`, clearing the inner doll by `0.0194` and the outer by
  `0.0374`. `tanh` cannot leave the gap.
- **The focus is measured.** The deepest deformation sits at geodesic distance
  `3.141593` from the source — the antipode, to `0.0e+00` — at `t = 2.9814`
  against `π`. The shortfall is the pulse's own width and shrinks monotonically
  as the pulse narrows. v39 grew its mound on the frame number instead.
- **And it rings.** The arrival drives the surface `85.6%` of the way to the
  outer shell, then inverts and pulls it `79.6%` of the way to the **inner**
  one — toward the shell the ring caustic lands on.

```bash
python -m experiments.closure_ledger.warped_sphere_geometry_probe
# Verdict: THE_SURFACE_ITSELF_CARRIES_THE_WAVE  (6/6)

python scripts/geometrodynamics_v41_warped_sphere.py --still sheet.png
```

Scope: a *display* of a solved field as a radial displacement of a **fixed**
surface — not backreaction, so no throat forms here. Sign and amplitude
ordering survive the display; ratios do not, and the probe says so. Full
write-up: `docs/warped_sphere_restoration.md`.

## Spin 0 against spin 2 on the same S²

The wave in the picture above is a **scalar**, displayed extrinsically as a
radial height. A metric perturbation is not that kind of object: `h_ab` is
symmetric and trace-free — spin 2 — and it does not push a surface outward at
all. It *shears* it. `viz/spin2_tidal.py` carries the tensor case and
`scripts/geometrodynamics_v43_tidal_sphere.py` runs both on one clock.

| | scalar `u` | tensor `h_ab` |
|---|---|---|
| displayed as | radial height | tidal ellipses |
| local effect | area changes — it breathes | area preserved to `O(h²)` |
| at the focus | peaks **on** the antipode | a **ring** around it |
| multipoles | all `ℓ ≥ 0` | **`ℓ ≥ 2` only** |
| smallest source | a point | a **ring** |

An axisymmetric spin-`s` field on the unit sphere obeys
`∂²_t h = ∂²_d h + cot d ∂_d h − (s²/sin²d) h`, eigenvalue `−ℓ(ℓ+1)` on
`ₛY_ℓ0` — the same dispersion as the scalar. Substituting `h = sin²d·q` removes
the centrifugal term exactly, and the result is integrated in conservative form
so the poles carry no flux. Three exact modes check it: `q = 1` is `ℓ = 2`,
`q = cos d` is `ℓ = 3`, `q = 7cos²d − 1` is `ℓ = 4`, at `ω = √6, √12, √20`.

- **A spin-2 field cannot sit on a pole.** `h = sin²d·q` vanishes there for
  every `q`, so at the focus it is a ring of radius `0.198` about the antipode
  with `2.2e-06` *on* it — exactly where the scalar peaks. The same fact at the
  other end: **there is no point source of tidal shear.**
- **Pure shear.** Trace `0.0e+00`, and the first-order area change vanishes
  identically — measured `1.17e-08` against the `ε²h²/2` prediction `1.17e-08`.
- **Spin weight 2, directly.** The strain pattern is identical after a 180°
  rotation of the frame (`1.1e-15`) and inverted after 90° (2.00×).
- **The caustic is a quarter turn, not a flip.** One passage does *not* swap
  the stretch and compression axes: the outbound front is the Hilbert transform
  of the inbound one (correlation `+0.82` against `−0.35` for an inversion) —
  the Gouy shift, Maslov index 1, which the scalar shares. The axes do swap on
  the **round trip**: at `t = 2π` the field is minus its start (`+0.9974`).

```bash
python -m experiments.closure_ledger.spin2_tidal_probe
# Verdict: A_TENSOR_WAVE_CANNOT_SIT_ON_ITS_OWN_FOCUS  (7/7)
```

Scope: a spin-2 field on a **fixed** `S²`, not linearised GR on a spacetime —
2+1 gravity has no propagating tensor modes at all. Full write-up:
`docs/spin2_tidal_field.md`.

## Drawing the tensor wave in the embedding (continuous, not sampled)

Tidal ellipses are faithful but flat — they never touch the embedding, so they
say nothing about how shear meets a bulk. `viz/embedded_wave.py` projects
`h_ab` into a **continuous** surface deformation instead, and the projection is
forced rather than chosen.

A height field alone cannot do it: for `X = r n̂` the induced metric is
`g_ab = r²ĝ_ab + ∂_a r ∂_b r`, whose gradient term is *second* order, so at
first order a radial deformation is purely conformal (measured trace-free part
`1.8e-04` against a trace of `3.16`). Shape carries the trace and nothing else.
Adding the tangential part and demanding tracelessness fixes the rest:

```
X = (R + ερ) n̂ + ε∇W       ρ = −½ΔW       h_ab = [2∇₍ₐ∇_b₎W]^TF
```

**One potential carries both** — the shear is its trace-free Hessian, the shape
is minus half its Laplacian.

- **The theorem.** The induced metric perturbation of the drawn surface *is*
  the solved `h_ab`: component by component to `4.7e-04` of the peak, trace
  `1.1e-03`, off-diagonal `6.7e-08`.
- **The quadrupole is the textbook shape.** `ℓ = 2` returns `ρ = P₂(cos d)` to
  `1.0e-07` — the prolate–oblate picture, derived rather than drawn.
- **The free constant is a rigid translation** (`1.1e-16`), and `ℓ = 0` cannot
  appear at all: a spin-2 wave can never breathe the sphere's area.
- **Area holds** to `4.8e-06` at gain `1e-03` — second order, which is what
  trace-free means.
- **It reaches the bulk**: `74.8%` of the way to `R_outer`, `44.3%` toward
  `R_inner`, touching neither.
- **Principal-axis bars** at sparse points show the eigenvectors of `h_ab` —
  red for the positive eigenvalue, blue for the negative, length `∝ |λ|`. For a
  trace-free 2×2 the eigenvalues are `±√(h₊² + h_ˣ²)`, so the two bars are
  always equal; the stretch axis sits at `β = ½ atan2(h_ˣ, h₊)` and *swaps*
  between `ê_d` and `ê_ψ` wherever `h₊` changes sign.

```bash
python -m experiments.closure_ledger.embedded_wave_probe
# Verdict: ONE_POTENTIAL_CARRIES_SHAPE_AND_SHEAR  (7/7)

python scripts/geometrodynamics_v44_embedded_wave.py --still sheet.png
```

Scope: a representation of `h_ab` in the embedding, not backreaction — the wave
gains an extrinsic amplitude, it still does not act on the sphere. Full
write-up: `docs/embedded_tidal_wave.md`.

## What the refocus does to a trace-free deformation

Every point of the sphere runs its own principal-strain history, and on a
compact `S²` they all reconverge at the antipode at `t = π`. Because
`h = sin²d · q` vanishes at both poles for **every** `q`, so does `ḣ` — so the
effective density `ρ_E ∝ ḣ_ab ḣ^ab` cannot pile onto the focal *point*.

**The strains refocus on a ring, never on the point.** The density measured on
the antipode itself is `2.9e-08` of the peak, and the ring around it has a
radius that tracks the pulse width at `0.952 ×` across a factor of four in
width. Same fact that forbids a spin-2 point *source*, seen at the far end of
the trip.

- **The amplification is *not* a spin-2 effect.** The peak grows by a finite
  `2.18–2.32×`, which is tempting to read as the spin protecting itself from a
  singularity. A **scalar** refocused the same way amplifies by `1.86–2.07×`,
  and neither runs away as the pulse narrows — launch and focus are the same
  situation on a sphere. What belongs to the spin is the node and the ring.
- **A material patch changes shape without changing size**: area held to
  `1.9e-07` at gain `1e-2`, while its long axis matches the local stretch
  eigenvector to `1.000`. Near the focus that alignment is a question of patch
  *size* — a patch straddling the focal ring averages a sign change, and
  shrinking it recovers the eigenvector (`0.959 → 1.000`).
- **The area law fails first, and hardest, at the focus.** At the display gain
  the same patch moves its area by `1.93%` at mid-latitude and `25.95%` on the
  focal ring, while distorting `8.5×` harder. The fitted residual exponent is
  `ε^2.00`: the second-order term carries the *local gradient* of the field,
  which is the wavelength away from the focus and the pulse width on it.

```bash
python -m experiments.closure_ledger.focal_refocus_probe
# Verdict: THE_STRAINS_REFOCUS_ON_A_RING  (7/7)

python scripts/geometrodynamics_v45_focal_patches.py --still sheet.png
```

The v45 renderer shows three things and nothing else: the continuous deformed
surface, sparse principal-strain vectors, and two advected constant-area
material patches. The camera follows the wave, so the refocus faces the viewer.

Scope: no singularity forms here and none can — a linear field on a fixed round
background, with no backreaction and no bulk crossing rule. This establishes
the geometry such a rule would act on, and the amplitude at which the linear
description stops being trustworthy. Full write-up: `docs/focal_refocus.md`.

## A circle slice, and a bulk the wave can wrap through

Cut the sphere with the great circle through the source and its antipode. Along
it the geodesic distance is just `d = |σ|`, so **one circle carries both halves
of the wave** — two lobes running opposite ways and meeting head-on at `σ = ±π`.
Nothing is re-solved: the field is the 2-D solve sampled at `d(σ)`, verified
against the full `(θ, φ)` route to `1.4e-14`, so the slice inherits the sphere's
real caustic rather than the `2×` superposition a 1-D wave on a circle gives.

The slice is drawn inside the vacuole, with the obvious crossing rule: **a
radius past `R_outer` re-enters at `R_inner`**. So the wave that reaches up into
the bulk comes back *inside* the circle. That glues the boundaries, makes the
radial direction periodic, and turns the curve's home into a torus `S¹_σ × S¹_ρ`.
The wrap threshold is exactly the half-gap over the run's peak (`0.220420`
predicted, same to `3.8e-16` by bisection).

**And then nothing accumulates.** Driving the gain up buys crossings and never
buys charge:

| gain / threshold | unsigned | signed | winding |
|---:|---:|---:|---:|
| 1.6 | 2 | `+0` | `+0` |
| 3.6 | 4 | `+0` | `+0` |
| 5.0 | 6 | `+0` | `+0` |

The drawn curve is a **graph** `r = f(σ)` with `f` single-valued, so `f(π) =
f(−π)` and its degree as a map `S¹ → S¹` is identically zero — every outward
crossing of the seam is paid for by an inward one. **A height field cannot
wind.** Checked two independent ways (a signed crossing ledger and a degree from
unwrapped increments), agreeing at every gain and time.

Different pulses driven at one common gain cross the seam the *same* number of
times but put `0.155 → 0.033` of the circle on the far sheet — a `4.7×` spread
that is `2.61 ×` the pulse width for all of them. The far-sheet arc *is* the
pulse. None of them winds.

```bash
python -m experiments.closure_ledger.circle_slice_probe
# Verdict: THE_SEAM_IS_CROSSED_IN_PAIRS  (7/7)

python scripts/geometrodynamics_v46_circle_slice.py --still sheet.png
python scripts/geometrodynamics_v46_circle_slice.py --waves waves.png
```

Scope: the crossing rule is a representation choice, not a derived boundary
condition — nothing here makes the wave dynamically aware of the seam. What it
rules out is general: any representation drawing the bulk excursion as a height
over the slice inherits the same zero, so a stable topological object has to
come from a curve free to stop being a graph. Full write-up:
`docs/circle_slice_bulk.md`.

## The scaling at the seam is a choice

That fold — `r → r − gap` — carries a radial *offset* across unchanged, and the
two boundary circles do not have the same circumference. So a feature emerging
at `R_inner` keeps its full height on an arc shorter by `R_outer/R_inner`:
**the emerging wave was not the same wave**, and the scaling that made it so was
never chosen deliberately. The alternative is to translate in `ln r` instead:

| rule | map | aspect distortion | inward sheets |
|---|---|---:|---|
| `translate` | `r → r − gap` | **1.7027** | `0.22 → −0.30 → −0.82` |
| `conformal` | `r → r·(R_inner/R_outer)` | **1.0000** | `0.435 → 0.255 → 0.150` |

The conformal rule scales the offset with the boundary it crosses, so height and
arc shrink together and the feature returns a **faithful scaled copy**. Its
sheets are geometric, accumulating at the origin without reaching it — while
arithmetic sheets march straight through `r = 0` into negative radius. It pairs
with a multiplicative radial law `r = R_mid·exp(εu)`, positive by construction.

**And the choice decides what winding would look like.** A curve that genuinely
winds is a logarithmic spiral on the conformal seam: it returns to the same point
of the quotient magnified by `1.7027`, by the same factor from every starting
radius (spread `2.2e-16`). On the translate seam it returns *displaced*, with a
ratio that drifts by `0.217` with where it started — not a scale at all.

**What the choice does not change is the winding number.** Rebuilt conformally
it is still identically zero, at gains driving `274` unsigned crossings —
`ρ(σ)` comes from a single-valued function on the circle whichever coordinate
the seam translates in. The earlier negative result was not an artefact of an
arbitrary scaling; what the conformal rule adds is that the winding you cannot
have would have been *visible*, as `1.703` per turn.

```bash
python -m experiments.closure_ledger.seam_scale_probe
# Verdict: THE_GLUING_SETS_THE_SCALE_BUT_NOT_THE_TOPOLOGY  (6/6)

python scripts/geometrodynamics_v47_seam_scale.py --still sheet.png
```

Scope: the conformal rule is preferred on grounds of consistency, not because
any dynamics picks it out; `translate` stays the default so v46 is reproducible.
Full write-up: `docs/seam_scale.md`.

## The ring reaches across, but only a fold crosses

The wave is not only its focal pulse. A ring leaves the source, thins to `0.156`
at the equator, then **grows** to `0.933` at the focus — a factor of `5.97`,
following `1/√(sin d)` to `1.034 ± 0.071`. So: can *that* reach across the
vacuole, and can shrinking the gap or raising the energy make it intersect? Two
questions, two different knobs.

**Reaching across — yes, and the ring gets there first.** The threshold is
exactly `δ/max|u|`, and shrinking the gap buys *lead* on the focal pulse:

| δ | ε | dwell | spans from `d` | lead |
|---:|---:|---:|---:|---:|
| 0.26 | 0.40 | 0.062 | 3.142 | 0.209 |
| 0.16 | 0.80 | 0.371 | 2.437 | 0.811 |
| 0.09 | 0.80 | 1.000 | 1.832 | 1.413 |

At the bottom the ring spans from just past the equator for the whole converging
leg — a sustained state, not an instant at the focus.

**Intersecting — no, at any gap and any energy.** Swept with a real segment
test (validated against a limaçon, a lemniscate and a folded loop first):
`0` self-intersections at up to `346` seam crossings. A graph `r = f(σ)` is
*embedded* by construction — the winding obstruction seen from the side.

**What crosses is a fold.** Give the material tangential freedom,
`σ = σ₀ + λε ∂_σu`, and the map folds where `1 + λε ∂²_σu < 0`. Threshold
`λε = 0.012692` predicted, matched by bisection to `1.8e-12`, converged under
joint grid refinement — and it folds first **on the converging ring**, `0.0157`
from the antipode. Folding is necessary but not sufficient: crossing-without-fold
is `0` at every drive, fold-without-crossing happens.

**And the two knobs are orthogonal.** The fold threshold is gap-independent
(spread `0.0` across a fivefold range of `δ`) while the span threshold scales
with `δ` directly. What the fold threshold scales with is the pulse:
`λε ≈ 0.385 w²`, spread `3.7%`. **Reducing the shell separation changes when the
wave arrives; it changes nothing about whether it can cross itself.**

```bash
python -m experiments.closure_ledger.ring_and_fold_probe
# Verdict: THE_RING_REACHES_BUT_ONLY_A_FOLD_CROSSES  (8/8)

python scripts/geometrodynamics_v48_ring_and_fold.py --still sheet.png
```

Scope: `λ` is a modelling choice, not derived from the scalar equation, and
`λ = 0` is exactly the earlier height field. Full write-up:
`docs/ring_and_fold.md`.

## What a drawn wave has to obey

An audit of the height-field representation against the physics it stands in
for. Three objections, three different fates.

**"The antipode moves before the front arrives" — not in the solve.** The
amplitude there runs `5e-133 → 6e-40 → 7e-17 → 0.93`, climbing 130 orders of
magnitude in step with `t → π`; signal ahead of the front sits at the scheme's
`1e-07` noise floor.

**But a constant never leaves — and that is a real defect.** A Gaussian carries
a monopole `w²/4` (`0.008056` measured against `0.008100`), and `ℓ = 0` has
`ω = 0`, so a closed surface can never shed it. Not an early response — ahead of
the front the higher modes cancel it exactly — a **permanent** one: every point
carries a time-averaged displacement of `w²/4`, and the quietest instant of a
whole run still leaves `max|u| = 0.094`. *Nothing moves early, and nothing ever
stops moving.* EM forbids monopole radiation and gravity forbids `ℓ = 0, 1`, so
this mode is outside the analogy, not a blemish on it — the spin-2 field's DC is
`2e-06` against the scalar's `8.3e-03`.

**The fix has to stay inside the pulse.**

| source | monopole | far side before arrival |
|---|---:|---:|
| gaussian | `+8.1e-03` | `1.5e-20` |
| gaussian, monopole-free | `-4.3e-07` | `1.4e-05` |
| compact, monopole-free | `-3.1e-07` | `3.8e-22` |

Subtracting the mean leaves `−w²/4` at the antipode — exactly what it removed.
A wider Gaussian corrector costs four orders of far-side quiet. Compactly
supported bumps give both at once, with a far side that is *exactly* zero.

**"Height should grow as the ring compresses" — right physics, hidden.**
`A²·(circumference)` is conserved to `8.4%`, but `1/√(sin d)` is flat across the
middle (`72%` of the trip shows nothing) and, because the launch is itself a
focus on a compact surface, the focal height comes in at `0.935×` the *launch*
height. Unbounded growth belongs to an open geometry.

**"A deforming surface is the wrong representation" — right, and measurably
so.** The energy density is `u̇² + |∇u|²`, so the constant offset displaces every
point and carries exactly `0.000` energy against the pulse's `0.497`. The most
global feature of the drawn shape is invisible to the physics.

```bash
python -m experiments.closure_ledger.wave_constraints_probe
# Verdict: NOTHING_MOVES_EARLY_AND_NOTHING_EVER_SETTLES  (8/8)
```

Full write-up: `docs/wave_constraints.md`.

## Draw the wave as vectors, and they intersect

Four rounds established that a height field cannot wind and cannot cross itself.
All four were about the same object — **the graph of the displacement's tips**,
`r = f(σ)`, which is embedded by construction. Draw the **vectors themselves**
and the obstruction is gone, for a classical reason: *neighbouring normals to a
curve meet at its centre of curvature*. A normal of length `L` crosses its
neighbours as soon as `L` exceeds the local radius of curvature `ρ = 1/κ`.
Nothing is added by hand.

The same wave, the same instant, two objects: the graph gives **0**
self-intersections, the normal field gives **520**.

**And the threshold is the ring concentration, finally visible.**

| t | `ρ_min` | first drawn crossing |
|---:|---:|---:|
| 1.2 | 0.1408 | 0.492 |
| 2.6 | 0.1087 | 0.340 |
| 3.0 | **0.0540** | **0.189** |

The converging ring sharpens its own surface by `2.61×`. The focusing shows up
not as height — which barely moves, and never beats the launch — but as
*curvature*, which is what decides whether the normals meet.

**The reset is a second, separable mechanism.** A normal leaving through
`R_outer` re-enters at `R_inner` at the angle where it left, shooting outward
from deep inside the annulus: at the focus, `306 → 398` crossings at `L = 0.35`.

**And the gap matters again** — what `ring_and_fold.md` had severed. The vector
length *is* what spans the gap, so they are one knob. At `L = δ`:

| δ | normals alone | with reset |
|---:|---:|---:|
| 0.40 | 382 | 382 |
| 0.16 | 0 | **180** |
| 0.09 | 0 | **472** |

At the tightest gap the normals are too short to reach each other, but almost all
of them wrap and the stubs cross everything. **Reducing the shell separation now
produces intersections rather than being unable to.**

```bash
python -m experiments.closure_ledger.normal_field_probe
# Verdict: THE_NORMALS_INTERSECT  (6/6)
```

Scope: the vector length is a display choice; the directions and curvature are
the surface's own. Full write-up: `docs/normal_field.md`.

## Focus the congruence to the pinch, and let the equations decide

A singularity is a failure of evolution, not a bright spot — so drawing one as a
glowing dot assumes the answer. The object that does not is a **congruence with
a deforming cross-section**: integrate `F̈ = ½ḧF` from `F(0) = I` and watch
`J = det F`, the cross-sectional area of the bundle. `J → 0` is a caustic **of
the map**, and says nothing about the metric.

Every line the renderer draws is a principal axis of `F`, so the spin-2 tensor
builds its own bulk structure — no normals and no invented vector length.

**Three cases that were being conflated, now separated:** an ordinary focus
where `J` dips and recovers; a caustic where `J` reaches zero and the geometry
stays regular; and a curvature singularity, which **cannot occur in this
program** — the background is a fixed round `S²` with curvature `1` at every
time, with no Einstein equation and no backreaction.

**Of passage, singular termination, and finite-radius reconnection, the
equations give passage.** At the source ring `J` crosses zero with slope
`−17.877`, converged to `−17.836` under a halved timestep — a tangency would
have driven it to zero — plunges to `−471`, and the evolution continues with the
solver's invariant unmoved at `2.5e-14`. The other two were never available, and
for different reasons: termination needs the geometry to fail, and reconnection
needs the congruence to act back on something, but each point's `F` is driven
only by the external `h`, never by its neighbours. Not "we did not find them" —
"this program could not have produced them".

**Two rings, a factor of ten apart** (window `1.2π`):

| ring | threshold peak strain |
|---|---:|
| source | **0.026** |
| converging (`d > π/2`) | **0.247** |

Even at `0.247` the antipodal crossing only *grazes* zero and the depth of that
excursion does not converge. So "does focusing drive the neck radius to zero?"
— barely, and only at a strain nothing physical would reach.

**The neck is a ring, and spin weight is why.** `h = sin²d·q` vanishes at both
poles, so the tidal field is identically zero *at* the antipode and the
congruence there is never driven. The neck sits at radius `0.44 w`, the same
ratio across a `3.3×` range of pulse width to within one grid cell. A spin-2
focus has no centre.

The transverse Raychaudhuri equation turns out to be *the same statement* as the
deviation equation here — the residual is an algebraic identity, so its
`6.7e-15` is round-off rather than a convergence result. The content is that the
**Ricci term vanishes identically** for trace-free `h`, so none of the focusing
is matter and all of it is shear-squared: second order in the amplitude, which
is why a weak wave barely focuses and a strong one does so abruptly.

**Two errors this round had to catch first.** Forming `ḧ` from a time difference
seeded with `h(−dt) = h(0)` injects a spurious `½ḣ(0)` impulse whose `1/dt²`
cancels against the update's `dt` — so **refinement reproduces it instead of
exposing it**, and the two forms converge to `0.628` (no caustic at all) against
`−12.84`. And a Gaussian launch deforms the far side at `t = 2.00` against a
causal bound of `2.77`, *grid-converged*: an analytic tail, fixed only by the
compact bump `(1−x²)⁴`.

```bash
python -m experiments.closure_ledger.congruence_probe
# Verdict: THE_CAUSTIC_IS_A_PASSAGE  (10/10)
```

Scope: `gain` is a strength dial, reported as a peak strain throughout; the
deviation equation is exact in `ξ` and linear in `h`. Full write-up:
`docs/congruence.md`.

## Can a detached shell do the throat's exotic work for it?

**Scope: Einstein gravity, Darmois–Israel thin shells, spherical symmetry,
vacuum bulk, `G = 1`.** The dimension is a parameter — `D = 4` is the regression
case, `D = 5` (Tangherlini) the one this program cares about.

A throat needs negative surface energy. Could a *detached* closed shell, glued
with the opposite orientation, supply the exotic-looking restoring stress while
itself being ordinary matter? That is three questions wearing one coat, and
**they do not agree**, so they are reported separately.

**The orientation is derived from the gluing, not set by hand.** Each side
retains either the INNER (`r ≤ R`) or OUTER (`r ≥ R`) branch, and `ε` follows.
With `σ = −(D−2)(ε₊β₊ − ε₋β₋)/(8πG R)` that gives **four** gluings:

| `−` | `+` | `η` | what it is | `σ` |
|---|---|---:|---|---|
| INNER | OUTER | `+1` | ordinary bubble | either sign |
| OUTER | OUTER | `−1` | **minimal surface** | `< 0` always |
| INNER | INNER | `−1` | **maximal surface** | `> 0` always |
| OUTER | INNER | `+1` | anti-bubble | either sign |

So `η = −1` alone decides nothing — it covers two gluings whose forced signs are
*opposite*. What is forced is sharper: a minimal surface has
`σ = −(D−2)(β₊+β₋)/8πGR < 0` and a maximal one the same with the other sign,
both identities, neither violated once in 40,000 random Tangherlini / de Sitter
/ charged pairs across `D = 4, 5, 6`.

**The dichotomy that follows is the answer.** A detached surface that
*connects* to the throat's region does so through a minimal surface and is
necessarily exotic. One that is non-exotic by its gluing is a **maximal**
surface — it caps off on both sides, shares no bulk with the throat, and is
non-exotic precisely *because* it is disconnected, so it cannot support
anything. Within Einstein–Israel spherical thin shells the exotic matter is
relocated, never removed.

**The three observables still disagree on one system.** An ordinary bubble has
`σ = +6.2e-05`, its screening does push the throat outward, and `σ_throat =
−0.027` regardless. Screening raises the critical `β²` monotonically
(`−1.083 → −0.652`), enlarging the stability window but never reaching
`β² ≥ 0`.

Two things are carried in the output rather than buried: the shell's effect is a
potential **gradient**, not an equilibrium-consistent force (fixed throat rest
mass, no equation-of-state response); and Birkhoff's vanishing `∂²V/∂a∂b` is
**structural**, imported the moment the intervening region is written with a
constant mass parameter. What *is* measured is that a family of shells differing
**701×** in surface density leaves the throat bit-for-bit unchanged — which
establishes no separation-dependent coupling *in this model*, not that every
spherical trapped resonator is impossible. `ℓ ≥ 2` is where such a coupling
would have to live.

```bash
python -m experiments.closure_ledger.shell_junction_probe
# Verdict: CONNECTED_MEANS_EXOTIC  (10/10)
```

Imported rather than derived: Birkhoff, the Darmois–Israel formalism, and `β²`
as a free parameter at the equilibrium. Stiffnesses are stiffnesses, not
normal-mode frequencies — no kinetic metric is derived. Full write-up:
`docs/shell_junction.md`.

## Where the two-shell coupling starts

**Scope: the static Newtonian (Laplace) two-shell model** — the weak-field
analogue of the junction problem. It establishes the shell-theorem/multipole
structure. **Birkhoff is a GR result and remains what PR #249 relies on**; the
`ℓ = 0` statement here is its Newtonian analogue, not a replacement.

In this model the **monopole mutual stiffness vanishes** while higher angular
multipoles couple, with the coupling **suppressed geometrically by separation**:

```
∂²U/∂α∂γ  =  G m_b m_a · ℓ(ℓ + D − 3) · b^ℓ / a^{ℓ+D−3} · κ_ℓ(D)
```

The prefactor `ℓ(ℓ + D − 3)` is **the eigenvalue of the Laplacian on `S^{D−2}`**,
so the `ℓ = 0` decoupling is that zero eigenvalue — in every dimension, not as a
four-dimensional accident. **`D` is derived, not assumed**: each case is checked
by brute force *in its own dimension*.

| | `D = 4` | `D = 5` — the BAM case |
|---|---|---|
| sphere / kernel | `S²`, `1/r` | `S³`, `1/r²` |
| `κ_ℓ(D)` | `1/(2ℓ+1)²` | `1/(ℓ+1)` |
| closed form | `ℓ(ℓ+1)(b/a)^ℓ/(a(2ℓ+1)²)` | `ℓ(ℓ+2)/(ℓ+1) · b^ℓ/a^{ℓ+2}` |
| brute force agrees to | `9e-06` | `3.3e-04` |

with `ℓ = 0` vanishing to `1.7e-12` in the `D = 5` control, whose undeformed
value reproduces the four-dimensional shell theorem `−G m_b m_a / a²`.

**Coupling starts at `ℓ = 2`, not `ℓ = 1`.** A first draft claimed "everything
`ℓ ≥ 1` couples", having checked translation invariance of the **area** — the
wrong quantity. Run on the mutual **energy**, a rigidly displaced inner sphere
leaves it at exactly `−G m_b m_a / a` (Newton's shell theorem, held to `1e-15`),
so the cross-derivative for rigid translations is `8.3e-13`: **the translation
mode does not couple.** The pure `P₁` *shape* mode is a different object and
does, at `1.78e-02`. So `ℓ = 0` decouples by the vanishing eigenvalue, the
`ℓ = 1` translation mode by the shell theorem, and genuine coupling begins at
`ℓ = 2` — which is what #249 guessed.

**And it is screened.** `(b/a)^ℓ` gives a factor of **544** from `ℓ = 1` to
`ℓ = 8` at `b/a = 0.4`. The multipoles carrying a spin-2 signal are the ones
separation suppresses hardest.

**The shear response is an input.** A perfect-fluid shell resists area change
and nothing else; resisting *shape* change at fixed area needs an elastic
modulus no equation of state supplies. Carried explicitly, never fitted.

```bash
python -m experiments.closure_ledger.multipole_coupling_probe
# Verdict: COUPLING_STARTS_AT_ELL_TWO  (10/10)
```

Not Regge–Wheeler, no quasinormal frequencies, no claim that a trapped `ℓ ≥ 2`
resonance exists. Full write-up: `docs/multipole_coupling.md`.

## One conserved wave, seen in pieces

**Scope: kinematics and bookkeeping on a fixed round `S³`.** The wormhole is an
*identification map* — a pair of mouths and a time offset — not a solution; `κ`
and the delay `Δ` are parameters. PR #249 priced such a throat (a minimal
surface has `σ < 0` identically), and this round **inherits that bill without
paying it**. No Einstein equation, no backreaction, no cross-section.

An emitter fires a shell; while it expands, a *collapsing* shell sweeps past it
and lands on a receiver, which recoils. Locally, two unrelated events. Globally,
one object:

```
E ──expand──▶ M_future ──throat, Δt < 0──▶ M_past ──collapse──▶ R
```

**The staging is geometry, and the same fact places both ends.** A geodesic
sphere at distance `χ` has area `4π sin²χ`, so a shell refocuses exactly at
`χ = π` — checked against uniform sampling of `S³` through the enclosed volume
and scored against the estimator's own binomial standard error (worst
`z = 2.02`). That puts the future mouth at the emitter's antipode *and* the
receiver at the past mouth's, which is the only place the arriving shell is
genuinely **collapsing**: `dA/dχ = 4π sin 2χ < 0` all the way in. Against a
receiver displaced to `χ = 1.2` the same wave is still *expanding* when it
lands — so "collapse" is a measured sign, not a caption.

**The content is the self-consistency.** A closed timelike loop carrying a
**linear** wave has exactly one amplitude, `A = A_src/(1 − κ)`, matching brute
iteration of 4000 round trips to `7.1e-13` even at `κ = 0.99` (amplification
`×100`). It is unique for **every** `κ ≠ 1`, and exists even where `|κ| > 1` and
the *iteration* diverges — divergence of a summation method is not absence of a
solution. Nothing is tuned and no paradox is available.

**That is a fact about linear equations, not about time travel**, and it is
demonstrated rather than asserted: the same loop with a quadratic return
`A = S + κA²` has two solutions below a source threshold of `1/4κ` and none
above it.

**The picture measures rather than illustrates.** Every drawn point sits at
geodesic distance `χ` from its centre to `6.7e-15`, and the shadow's screen
extent is proportional to `sin χ` with **one constant to `3.6e-16`** — that is
`√(A/4π)`, so the apparent size in the figure *is* the area law.

Getting there meant replacing the projection, which is this round's real
correction. A stereographic chart is unbounded at its own pole, and a shell
launched from a point sweeps **all** of `S³`, so whatever pole is chosen the
shell crosses it once: the radius grows as `2/ε` across four decades and never
converges. The first renderer projected from `q₃ = +1` — the emitter's own
position — so the emitter was a division by zero and never got drawn. The
orthographic **shadow** replaces it: bounded by the unit ball everywhere, with
the discarded coordinate kept as brightness. It is **2-to-1**, so a crossing on
screen is not a crossing on `S³`, and nothing here rests on one.

**And what closing the ledger is not evidence for.** Flux conservation through
the throat is *put in* when the mouths are identified, so the `1.1e-16` residual
checks the arithmetic. What it does establish is the identification: neither
local event conserves anything alone — the emitter loses flux, the receiver
gains it — and the pair closes exactly. The delay decides the entire story and
changes no conserved quantity: amplitude spread across `Δ` from `−2` to `−10⁴`
is `0.0`.

```bash
python -m experiments.closure_ledger.wormhole_ledger_probe
# Verdict: ONE_WAVE_AND_LINEARITY_IS_WHY  (10/10)

python scripts/geometrodynamics_v51_wormhole_ledger.py --still v51.png
```

Full write-up: `docs/wormhole_ledger.md`.

## Pair creation is a collision, not a focus

**Scope: kinematics on a fixed round sphere.** The Breit–Wheeler threshold and
cross-section are **imported QED**; rays-as-photons is a correspondence; **no
rate is computed** (a rate needs a photon number density a classical amplitude
does not supply); and calling the crossing chord a throat is this program's
reading, with PR #249's exotic-matter bill inherited, not paid.

Every earlier wave round drew **one** wavefront converging on its antipode and
treated the caustic as the interesting event. That was the wrong *quantity*. A
caustic is where the amplitude gets large; pair creation is a threshold on an
invariant:

```
γ γ → e⁺ e⁻      s = 2 E₁E₂ (1 − cos θ) ≥ (2m)²
```

`E` is what focusing raises; `θ` is what a collision supplies. So focusing is
**neither sufficient** — collinear momenta have `s = 0` identically, still
exactly zero after amplifying by `10¹²` — **nor necessary**, since two beams
crossed head-on with no focusing anywhere clear threshold as soon as `E ≥ m`.
The honest complication is recorded rather than buried: a spherically converging
front *does* contain diametrically opposed rays, so the real distinction is
**independence of the sources**, not brightness.

**The invariant is an identity of geodesic triangles.** Two sources a geodesic
distance `δ` apart, both firing:

```
1 − cos θ = (1 − cos δ)/sin²t     ⟹     s(t) = 4 E₁E₂ sin²(δ/2)/sin²t
```

verified to `2.0e-14` against a control that never uses the law of cosines — the
crossing point solved as a linear system, the momenta built as great-circle
tangents in the embedding — and checked on `S²` **and** `S³`, because a geodesic
triangle lies in a great 2-sphere whatever it is embedded in.

**Which makes the collision head-on twice.** `s(t)` is **U-shaped**: maximal at
*both* ends of the crossing window and minimal at the equator, where the opening
angle is exactly `δ`. The moment the wavefronts are largest is the moment the
invariant is smallest. So the threshold cuts **two disjoint windows, never one**:

| `E/m` | windows | where |
| ---: | ---: | --- |
| 0.6 | **0** | even head-on, `s_max = 4E² < 4m²` |
| 1.0 | **0** | zero width — touched only at the two head-on instants |
| 1.4 | **2** | `[0.210, 0.296]` and `[2.845, 2.932]` |
| 6.0 | **1** | merged, above `E = m/sin(δ/2) = 4.797 m` |

**And only the far window is a collision of independent waves.** The near one
sits on top of the sources — the fronts have travelled `0.296` against a
separation of `0.42`, so nothing there has propagated independently. The far one
is reached only after each front has crossed a half-circumference: a factor of
**9.6** in path length. *That* is why the second interaction has to be
antipodal, and it is measured rather than staged.

**One further trap, caught.** The momenta are exact — perpendicular to their own
front to `1e-15`, matching the closed form to `2e-13` — but a figure shows their
**projection**, and projection does not preserve angles. Measured off the
picture the opening angle is wrong by up to **67.4°**, and differs by up to
**56.4°** between the two crossing points, whose true opening angle is
*identical*. The renderer therefore draws the angle in the plane the two momenta
span, and labels the arrows on the sphere as projections.

```bash
python -m experiments.closure_ledger.pair_creation_probe
# Verdict: THE_SECOND_INTERACTION_MUST_BE_ANTIPODAL  (9/9)

python scripts/geometrodynamics_v52_pair_creation.py --still v52.png
```

Full write-up: `docs/pair_creation.md`.

## Two closed histories, sewn at one interaction

**Scope: a counting result on a kinematic skeleton.** Throats are identification
maps with **given** mouths and delays; PR #249 priced a connected throat as
necessarily exotic and this round puts **two** on the books, paying for neither.
**No action principle, no field equations, no topology change, no dynamics, no
rate, and no worldline** — whether a particle trajectory is the locus where
expanding and collapsing components stay consistent is untouched. Conjugacy
`Q_A + Q_B = 0` is a label, carried and checked, never derived.

PR #251 built one closed history; PR #252 showed pair creation needs two
independently propagated waves. Sewing two closed histories at one shared
interaction asks the question that comes *before* attempting topology change:
**is that event constrained by the closure conditions, or still put in by hand?**

Every leg is null, so a history closes in coordinate time — **on the principal
branch** exactly on a geodesic ellipsoid, the locus whose summed distance to its
two mouths is `|Δ|`, feasible on `[d, 2π − d]` and checked against 40,000
uniform samples of `S³`. That branch scope is load-bearing: `d` is the
*principal* geodesic distance, and off the principal branch a mixed leg
assignment fixes the **difference** of distances — a hyperboloid, not an
ellipsoid. Inside the band the principal branch is the only feasible one, so the
rest is principal-branch **by construction of its prior**. Discreteness survives
per branch. The global system is then

```
|c|² = 1                                normalisation
d(S_A, c) = t_C − τ_A                   C lies on front A
d(S_B, c) = t_C − τ_B                   C lies on front B
d(c, M_A⁺) + d(M_A⁻, c) + Δ_A = 0       history A closes
d(c, M_B⁺) + d(M_B⁻, c) + Δ_B = 0       history B closes
```

**Five equations, five unknowns.** Solved blind from random starts, every root
found sits at **full Jacobian rank 5** (12 of 12). Precisely: that shows each
root *found* is locally isolated — not that all roots were found, nor that the
event is unique. Existence is restrictive too: only about half of configurations
*drawn from this module's prior* admit a closed pair-history.

**Removing a wave is a dimensionality control, not physics.** Deleting one
scalar equation from a square nondegenerate system drops the rank by one, for
*any* equation — deleting a **closure** instead gives the identical result:

| | equations | rank | solutions |
| --- | ---: | ---: | --- |
| both waves | 5 | **5** | isolated events |
| wave B removed | 4 | **4** | a **one-parameter family** (~159 sampled) |

So this establishes nondegeneracy, and is **not** evidence that pair creation
needs two photons — that content lives in the invariant `s`, which needs two
independent momenta. What survives as interesting is only the direction: the
solutions do not vanish, they stop being isolated, and dropping the constraint
can even **create** solutions where two waves admitted none.

**And in this model the conjugate pair needs two distinct throats.** One shared
throat fails both ways: traversed oppositely, history B's closure demands a
*negative* sum of leg lengths — infeasible on **every** branch, the one
conclusion here independent of branch scope; traversed the same way on the same
branch, the two closure equations coincide and the rank drops to 4. That second
half is scoped to the minimal single-pass model and **scanned** over branches
rather than argued: no counterexample at winding ≤ 1.

**The non-circularity check is the one that matters.** With the delays free the
nullity is **measured on the actual 5×7 Jacobian** (rank 5, nullity 2), and
**100% of 345 sampled** events on both fronts close by choosing `Δ` afterwards.
The whole result rests on the throat being data — a version that solved for the
delays would constrain nothing while looking identical from outside.

**Closure constrains where; the invariant decides whether** — with two warnings.
That no event clears `s ≥ 4m²` at `E = m` is **forced, not measured**
(`s ≤ 4E²`, equality only at exactly head-on, measure zero); and every fraction
reported is conditioned on an arbitrary prior, so they are **regression
diagnostics, not predictions**.

**And it is now branch-complete.** A leg length is `ℓ ≥ 2πk` and the legs must
sum to `|Δ|`, so `k₁ + k₂ ≤ ⌊|Δ|/2π⌋`: the feasible branch set is **finite and
bounded by the delay**, with no cutoff to choose (brute-enumerated to winding 11,
zero violations). Taking the union over *every* feasible branch pair, all 18
roots found are still at full rank 5; the shared-throat obstruction survives **51
distinct branch pairs** with none restoring full rank, so that check is now
exhaustive rather than scanned; and the delay dependence is untouched.

**The surviving claim:** *with given throat data, intersecting two null fronts
with two independent closure hypersurfaces produces locally isolated candidate
events, branch-completely; removing one front constraint restores a continuous
degree of freedom.*

**And that is where rank counting ends.** It cannot supply a quantity that
*vanishes* when a source is removed rather than merely becoming underdetermined
— that needs a field.

```bash
python -m experiments.closure_ledger.pair_history_probe
# Verdict: BRANCH_COMPLETE_AND_STILL_DISCRETE  (14/14)

python scripts/geometrodynamics_v53_pair_history.py --still v53.png
```

Full write-up: `docs/pair_history.md`.

## A solved field reproduces the branch ledger — and signs it

**Scope: a linear scalar field on a fixed background.** The throat is still an
**identification map**, not a solution, with PR #249's exotic-matter bill
inherited and unpaid. **No backreaction, no topology change, no rate, and no
two-source invariant yet.** Repeated throat traversals are PR #251's fixed point
and are not redone here.

PR #253 ended by conceding that rank counting had reached its limit. Before
building the quantity that replaces it, the ray ledger has to survive contact
with a solved field. It does — and the branches turn out to be **exact support**
rather than stationary-phase contributions.

On the Einstein static universe the scalar Laplacian has eigenvalues `−n(n+2)`
and `R = 6`, so the **conformally** coupled massless field has

```
ω² = n(n+2) + 1 = (n+1)²        ⟹        ω_n = n + 1
```

**Integer frequencies**, so the retarded Green function is exactly periodic and
is a sum of images:

```
G(χ,t) = 1/(4π sin χ) [ Σ_k δ(t − χ − 2πk) − Σ_k δ(t + χ − 2πk) ]
```

A truncated **mode** sum (which never sees an image) against the closed-form
**image** sum (which never sees a mode): **`8.3e-13`**.

**The field's support is the ray ledger.** Peaks read off the solved field land
on PR #253's branch times to `3.0e-04` — half a grid cell, so grid-limited —
with every branch matched and no peak spurious.

**The amplitude is PR #251's shell law, derived rather than imposed.** That round
set `A ∝ 1/sin χ` by conserving energy across a shell of area `4π sin²χ`; here
`peak × sin χ` is the same constant at every `χ` to **`7.0e-16`**.

**And the field supplies phases the ray ledger could not.** Every arrival carries
a sign, and it is `(−1)^m` with `m` the number of focal crossings — the antipode
at `t = π`, the source point again at `t = 2π`, and so on. That is the **Maslov
index**, and **12 of 12** signs agree:

| `t` | branch | crossings | field sign | Maslov |
| ---: | --- | ---: | :---: | :---: |
| `0.700` | short, `k=0` | 0 | `+` | `+` |
| `5.583` | long, `k=0` | 1 | `−` | `−` |
| `6.983` | short, `k=1` | 2 | `+` | `+` |
| `11.866` | long, `k=1` | 3 | `−` | `−` |

A path-length ledger gives arrival times and has no way to produce a sign. This
is the first quantity in the arc the ray picture could not in principle have
carried.

**And the ledger belongs to the *conformal* field specifically.** The minimally
coupled field has `ω = √(n(n+2))`, irrational, so no images and no sharp
branches — **63%** of the peak amplitude sits *between* the arrivals, against
`4.0e-08` for the conformal field. PR #253 never said which field its ledger
described, because rays cannot tell the two apart.

**The throat reproduces the closure condition.** A through-throat contribution
lands at `ℓ₁ + Δ + ℓ₂`; setting `Δ` to minus a branch-pair sum — exactly PR
#253's closure condition — puts an arrival back on the emission event, **9 of
9**, with the field adding the sign as `η` times the two Maslov factors.

```bash
python -m experiments.closure_ledger.field_solve_probe
# Verdict: THE_FIELD_REPRODUCES_THE_LEDGER_AND_ADDS_ITS_PHASES  (7/7)

python scripts/geometrodynamics_v54_field_solve.py --still v54.png
```

Full write-up: `docs/field_solve.md`.

## The mouth transfer solved for, not applied

PR #254 solved the field but kept the mouth relation on the **outside**:
`φ(M⁺,t) = η φ(M⁻,t+Δ)` was applied *to the free branches after they were
computed*. One traversal, by construction — a post-processing step cannot notice
that what it re-emits will come back. Here the relation enters the equation that
is solved:

```
a(ω) = ηκ e^{−iωΔ}[ S(ω) + T_d(ω) a(ω) ]   ⟹   a = ηκ e^{−iωΔ} S / (1 − L)
```

**Scope first**, because the resolvent being exact for a model says nothing about
which model: this is a **self-consistent rank-one mouth-transfer model**, *not* a
throat boundary operator and *not* a quotient of the manifold. It relates field
values through the free Green function — no normal-derivative (flux) matching, no
reflected channel (the mouth scattering object is `1×1` where a flux-conserving
two-mouth junction needs at least `2×2` unitary), and power out over power in is
`κ²` exactly, so for `κ < 1` it is lossy and not an identification of anything.

What *is* claimed is narrow and holds.

**The resolvent is the sum over every traversal** — against an explicit walk over
400 of them, `3.5e-18` — and PR #254's answer is its `n = 0` term, whose relative
error is *exactly* the round-trip gain `|L|`, as an identity rather than a fit.

**The branch series sums in closed form, and its poles are the spectrum.** The
short-way images all carry Maslov factor `+1` and the long-way images all carry
`−1`, so the winding sum is two geometric series:

```
Σ_b s_b e^{−u ℓ_b} = (e^{−uχ} − e^{−u(2π−χ)}) / (1 − e^{−2πu}),   u = γ + iω
```

verified term-by-term to `2.7e-15`. As the regulator goes, its poles sit at
`ω = 1, 2, 3, …` — the conformal ESU eigenfrequencies — with residues equal to
the mode functions over `2ω`. **The image representation and the mode
representation are one function**, which is the strongest statement in the arc
that the branch labels are a representation rather than an approximation.

**The solve adds events, not amplitudes.** The solved waveform equals the sum
over history words `(a, c₁…c_n, b)` to `5.4e-06`; at echo times
`ℓ_a + Δ + n(ℓ_c + Δ) + ℓ_b` that no one-traversal word reaches, the solved field
stands `3.3e+12` above the control, on a `κⁿ` ladder, each echo signed by every
Maslov factor in its word. Those are arrivals at times PR #254's ledger does not
contain.

**The primitive is indexed by a pair of branches.**

```
K_ab(ω) = ηκ · s_a A₁ e^{−u ℓ_a} · e^{−iωΔ} · s_b A₂ e^{−u ℓ_b}
```

`K_ab` carries the phase `e^{−iω(ℓ_a + Δ + ℓ_b)}`, so PR #253's closure condition
is *exactly* the statement that it does not depend on `ω`: closed pairs have band
coherence `1.000`, every other pair below `0.091`. And the reason the **pair** is
the primitive is that the amplitude factorizes over that index while the
condition does not: at `Δ = −(χ₁+χ₂+4π)` **three** pairs close inside the **nine**
any single-index rule would have to admit. An anti-diagonal, not a rectangle.

**Rank counts transfer channels, not histories.** One throat already carries
`144` distinct `(a,b)` histories and `K` is still rank one — an outer product
counts independent *separable channels*, and one value-feedback throat supplies
one. A second throat adds a second, in a shared topological branch-label basis
(checked, since the two throats have different `χ` on every leg), and the
interference between the channels is a full fringe, bilinear, identically zero
without either.

| configuration | singular values of `K` (normalised) |
| --- | --- |
| one throat | `1`, `1.3e-16`, `4.6e-17` |
| two throats | `1`, `0.542`, `1.0e-16` |

**And existence, convergence and stability are three different conditions.**
`1/(1−L)` exists for any `L ≠ 1`, `|L| > 1` included; `|L| < 1` is only the radius
of `Σ Lⁿ`, and that radius does not depend on the delay at all. Stability is
`Im ω > 0` for every root of `D(ω) = 1 − L(ω)` in complex `ω`, and the coupling
*displaces* the bare poles `ω = m + iγ` by
`δ_m = −ηκ e^{−imΔ} sin(md)/(4π² sin d)` — matched to `2.2e-04` — whose imaginary
part goes like `sin(md) sin(mΔ)` and **changes sign with the mode**. Stability is
phase-sensitive; no bound on `|L|` can see it:

| `Δ` | `κ_series` | `κ_stability` | ratio |
| ---: | ---: | ---: | ---: |
| `1.0` | `0.7619` | `0.7710` | `1.012` |
| `π` | `0.7619` | **`3.0336`** | **`3.98`** |

At `κ = 1.520` in that gap the traversal series diverges to `1.3e+119` while the
solve is finite and the least-damped pole is still at `Im ω = +0.0145`. Solving
and summing are not the same operation.

Still put in: a linear field on a fixed background and `κ` by hand. When
`Δ + ℓ_c < 0` the loop is closed in time and `1/(1−L)` is a self-consistency
condition rather than a history sum. The two-throat fringe is a *throat–throat*
interference, **not** roadmap step 3's two-source invariant, and the
flux-conserving boundary operator is the next step, not this one.

```bash
python -m experiments.closure_ledger.branch_coupling_probe
# Verdict: THE_TRANSFER_IS_SOLVED_FOR_AND_THE_PRIMITIVE_IS_A_PAIR  (10/10)

python scripts/geometrodynamics_v55_branch_coupling.py --still v55.png
```

Full write-up: `docs/branch_coupling.md`.

## Conservation is not stability

PR #255 owed a boundary operator. A point-supported throat is a **self-adjoint
extension** of the Laplacian on `S³ ∖ {M⁺, M⁻}`, parametrized by `U(2)`; writing
the boundary condition as the *pair* `B φ^reg = C q` — general enough to hold
#255's relation, which is not of the form `φ^reg = A q` — the mouth-active
spectrum is `det(C − BΓ) = 0`.

**It is definable at all.** `G(χ,ω) = sin(ω(π−χ))/(4π sin χ sin(πω))` in closed
form: real on the axis, poles exactly at `ω = n+1`, and *finite* at the antipode
where the numerator's zero cancels `sin χ`. It matches #255's branch series to
`6.3e-12`, and its short-distance split `1/(4πχ) + g(ω) + O(χ)` has remainder
first order in `χ`, so the subtraction a point interaction needs is forced.

**Hermiticity is exactly flux conservation.** The current through a small sphere
at mouth `j` is `Im(q_j* φ_j^reg)`, so the total absorbed is `Im(q† A q)` — zero
for *every* `q` when `A = A†`, at `1.8e-16` over 200 draws, against a median
`0.54` for a non-Hermitian control.

**And that is all it buys.** `Γ` is real symmetric for real `λ = ω²` of *either*
sign, so `λ` is real — but nothing forces it positive, and `λ < 0` means
`ω = ±i√|λ|` with one member of the pair growing. A first version of this round
claimed "real spectrum for every coupling, so a conserving throat cannot ring
up"; that is **false**, and two of its own three examples are the counterexample:

| `(α₁, α₂, β)` | `σ` | `λ` | growing? |
| --- | ---: | ---: | :---: |
| `(0.05, 0.05, 0.03)` | — | — | no |
| `(0.2, −0.13, 0.15+0.07i)` | **`2.470532`** | `−6.104` | **yes** |
| `(−0.4, 0.07, −0.09+0.31i)` | **`7.090982`** | `−50.28` | **yes** |

They were missed because the earlier root search seeded only `Re ω ∈ [1.1, 6.9]`
and discarded roots leaving that window — a search that by construction could not
find a root on the imaginary axis.

**What replaces it is a stability region with a closed form.** Both channel
functions fall monotonically along the imaginary axis from their `λ = 0` values,
so

```
stable  ⟺  α + β ≥ g₀ + G₀ = +0.02308202   and   α − β ≥ g₀ − G₀ = −0.07374262
g₀ = −1/(4π²),   G₀ = (π−d)/(4π² sin d)
```

verified against a negative-`λ` scan at all **221** grid points with **0**
mismatches — and only **56** of them stable, so positivity is a real restriction.

**Scope: `det(C − BΓ) = 0` is the rank-two mouth-active sector**, not the
spectrum. Level `n` has degeneracy `(n+1)²` and only two combinations can move,
so **23 of 25** modes at level 4 never leave the free eigenvalue. Inside the
sector there is also a mode *below* the free ground state (`λ = 0.311`) that an
`ω`-scan starting above 1 cannot see, then two per interlacing gap. And the
convenient claim that both channels run `−∞ → +∞` across every gap is false: the
`n = 0` constant mode is equal at both mouths, so the antisymmetric channel's
pole at `ω = 1` cancels and a first-gap root is conditional on `α − β`.

**#255's relation embeds exactly** as `B = [[0,0],[gain,0]]`, `C = I`, giving
`det(C − BΓ) = 1 − gain·G_d` — its own `1 − L`, matched to `3.5e-18`. Maximal,
but `BC† = B` is not Hermitian, and no finite Hermitian `A` reproduces it. This
is a *classification* of that boundary condition, **not** a diagnosis of its
off-axis poles: a self-adjoint throat can be unstable too.

Still put in: the boundary data — four real numbers chosen, not derived. The
throat is **point-supported**, so no interior, no proper length and **no delay**:
the `Δ` that carried #251–#255 does not survive into a point extension.

```bash
python -m experiments.closure_ledger.throat_operator_probe
# Verdict: SELF_ADJOINTNESS_IS_CONSERVATION_NOT_STABILITY  (8/8)

python scripts/geometrodynamics_v56_throat_operator.py --still v56.png
```

Full write-up: `docs/throat_operator.md`.

## The positive sector is a light cone

PR #256 showed that flux conservation does not imply stability, and mapped the
stable region on a two-parameter slice by scanning. The full four-parameter
answer is one inequality:

```
non-negative   ⟺   A ⪰ Γ(0)          (Löwner order)

Γ(0) = [[g₀, G₀], [G₀, g₀]] ,  g₀ = −1/(4π²) ,  G₀ = (π−d)/(4π² sin d)
```

— for **distinct non-antipodal mouths in the finite-`A` self-adjoint chart**.

**Why**, in one line: `dΓ/dλ ≻ 0` below threshold, so every eigenvalue of
`A − Γ(λ)` is strictly decreasing in `λ` while both run to `+∞` as `λ → −∞`; one
crosses zero below threshold **iff** it is already negative at it. Checked
against an actual negative-`λ` root scan on 200 random Hermitian `A` — all with
complex `β` and unequal mouths — **0 mismatches**, 19 stable and 181 not.

**And the monotonicity is a theorem, not a sample.** `dΓ_ij/dλ =
⟨δ_i, (H₀−λ)⁻² δ_j⟩` is a **Gram matrix** — PSD for free, positive definite
whenever the two mouths are distinct. Rebuilt mode by mode from the `S³`
addition theorem and agreeing with the closed form to **`8.1e-12`**, antipode
included.

**And the same argument counts.** For any `λ*` below the free ground state,
`#{eigenvalues < λ*} = #{negative eigenvalues of A − Γ(λ*)}` — a Krein-type
inertia theorem, **0 mismatches in 160 tests** at `λ* = −2, 0, 0.5, 0.9`.

**The geometry is a forward light cone.** Hermitian `2×2` matrices are `ℝ⁴` under
`A − Γ(0) = x₀I + x·σ`, and PSD is `x₀ ≥ |x|`:

| | |
| --- | --- |
| apex `A = Γ(0)` | a *doubly* degenerate zero mode |
| null boundary `x₀ = \|x\| > 0` | exactly one zero mode, `λ = 0` in the spectrum |
| interior | strictly positive |

with `x₀ = (α₁+α₂)/2 − g₀`, `x₁ = Re β − G₀`, `x₂ = −Im β`, `x₃ = (α₁−α₂)/2`.
Tested as a cone: convex, and closed under positive scaling *from the apex*.

**The boundary is detectable.** On it the secular function vanishes to `1.8e-17`
and the marginal mode is found by independent root-finding at `1.4e-14`. Outside,
the instability turns on continuously — `λ` linear in the distance `ε`, so
`σ = √|λ|` rises with exponent **`0.50001`**, coefficient predicted from the
eigenvalue slope (`−7.37443`) rather than fitted (`−7.37448`).

**#256's wedge is the `x₂ = x₃ = 0` slice** — exact on all 143 sampled slice
points, and **wrong on 65 of 400** general draws when reused by averaging the
mouths and dropping `Im β`. Those are precisely the two dimensions it cannot see.

**Where the apex sits.** `tr Γ(0) = 2g₀ = −1/(2π²)` at *every* mouth separation;
its eigenvalues are exactly #256's two channel thresholds; and `det Γ(0) < 0`
for `0 < d < π`, so `Γ(0)` is indefinite there — **`A = 0` is unstable wherever
the mouths are actually apart**, which no placement short of the antipode fixes.

**The exact antipode is a different statement.** `G_d` has a *removable*
singularity at `d = π` — not a pole — with `G_π(0) = +1/(4π²) = −g₀`. So
`Γ(0) = g₀[[1,−1],[−1,1]]` has eigenvalues `(2g₀, 0)`: **negative
semidefinite**, and `A = 0` is **marginally non-negative** there, sitting on the
cone's boundary with a zero mode in the symmetric channel. For a through-throat
geodesic on `S³` that is the natural configuration, so it gets its own test.

**And `A ⪰ Γ(0)` is the criterion in a chart.** `φ^reg = A q` needs `B`
invertible; the strata it misses are Dirichlet directions, reached only as
`‖A‖ → ∞`. The general criterion is `A_eff ⪰ P†Γ(0)P` on the allowed-charge
subspace — agreeing with the cone on 60 chart draws and with a root scan on 60
`k = 1` stratum draws, **0 mismatches** either way.

Within the stated box `|α_j|, |Re β|, |Im β| ≤ 0.2`, the stable fraction is
**`0.083`** — a genuine restriction, not a formality.

Still put in: the boundary data itself. `A` is four real numbers chosen, not
derived; which point *inside* the cone a physical throat corresponds to is
exactly as open as before.

```bash
python -m experiments.closure_ledger.throat_positivity_probe
# Verdict: THE_POSITIVE_SECTOR_IS_A_LIGHT_CONE_AT_GAMMA_ZERO  (10/10)

python scripts/geometrodynamics_v57_throat_positivity.py --still v57.png
```

Full write-up: `docs/throat_positivity.md`.

## Static two-source throat tomography

**Not the roadmap's two-wave invariant** — that step stays open. The object here
is a *static* source-interaction kernel at a fixed spectral parameter: it carries
no local null momenta, so it cannot distinguish equal-energy collinear from
counterpropagating waves, which was the whole control behind
`𝒞 = I_A I_B (k_A·k_B)²`. The index `(i,j)` labels **mouth channels**, not the
geodesic/winding branches of #253–#255. What it *is* is an exact static inverse
result.

PR #253 ended rank counting by naming what it could not supply: a quantity that
**vanishes** when a source is removed rather than merely becoming
underdetermined. Superposition makes every linear functional additive, so the
object has to be quadratic, and its cross term is

```
𝒞(y_A, y_B) = G(y_A,y_B) + Re Σ_ij G(y_A,c_i) R_ij G(c_j,y_B) ,  R = (A − Γ(λ))⁻¹
```

Computed from a functional that carries its own self-energy terms:
`Q[a,b] − Q[a,0] − Q[0,b]` matches `ab·𝒞` to `2.8e-17`, and removing a source
means evaluating the same functional at `b = 0` — not multiplying by zero.

**The throat channel is rank two at any source count** — `Vᵀ S V` with `V` of
shape `2 × N`, rank **2** against a direct table of rank **12** for 12 sources.
Off the chart `rank R = rank B`, but static sources see only `Re R`, whose rank
is two even for a *complex* rank-one boundary condition and one for a real one.

**Three things that look like the signature and are not.** The cross term being
nonzero is interference. **Anisotropy** — the interaction depending on more than
the geodesic separation, which no free field here can do (`8e-17`) — is real at
`66%` of the mean, and two **disconnected** scatterers give `69%`. And the
**off-diagonal response block** is nonzero for `β = 0` too, because `Γ` couples
the mouths through the ambient field: it is a *cross-mouth* channel, not
"through the throat".

**What discriminates is a parameter count.** The static invariant determines
three numbers, the entries of `S = Re R`; two independent scatterers have two
knobs, so their image is a surface with the exact equation `S₁₂ = G₀ det S`
(`1.4e-16` on 200 draws). The **disconnection defect** `𝒲 = S₁₂/det S − G₀` is
zero on it, and on real `β` equals **`−β`** to `5.0e-16` — independent of the
self-energies, the separation, and the **Löwner margin**: driven from margin
`0.4` to `0.004` the invariant grows `3.8×` and `𝒲` drifts `2e-17`, which
answers #255's caution that a resummed field measures the pole rather than the
source. Stated exactly, `𝒲` detects **off-diagonal mouth-boundary mixing
relative to the diagonal two-scatterer null model** — not topology, not an
interior.

**And it is a protocol.** An observer who measures interaction energies and knows
the background and the mouth positions, but is not told the boundary data,
recovers `S` by least squares and gets `𝒲` to `1.1e-16` from 24 placements.

**Which field is being solved decides the blind spot.** `𝒲 = 0` off `β = 0`
needs complex `β` — and a **real** scalar (what #254 solves) requires the
self-adjoint domain to be conjugation-invariant, `A = A*`, hence `β` real.
Measured: with complex `β` a real unit static source produces a field with
`Im = −2.4e-3`. So for the arc's field content **there is no blind family**;
it belongs to a deliberately time-reversal-breaking complex extension. Inside
that extension #257's gate removes the `Re β > G_d` branch, the surviving
couplings are *smaller* than their own self-energies (`0.215–0.254` against
`0.25–0.40`), and even there the limit is the **protocol**: phase-sensitive
complex sources give the full complex `R` and hence `A = Γ + R⁻¹` at **one**
spectral parameter (`3.9e-15`). The real-static-source reconstruction needs two
spectral parameters — both positive and below `λ = 1`, since `λ = ω²` makes a
negative `λ` an imaginary frequency — and returns `A` to `1.1e-16`.

**The antipodal endpoint, on its own.** At `d = π`, `Γ(0)` is negative
semidefinite, so the static response is singular as `A → 0` and the invariant
**diverges** like `1/ε` — while `𝒲` stays exactly zero through four decades.
**Size is not evidence.**

Everything is evaluated at `A = (0.30, 0.35, β = 0.06)` with `d = 1.3` —
strictly inside #257's cone, Löwner margin `0.323`.

```bash
python -m experiments.closure_ledger.two_source_probe
# Verdict: STATIC_THROAT_TOMOGRAPHY_MEASURES_THE_MOUTH_MIXING  (12/12)

python scripts/geometrodynamics_v58_two_source.py --still v58.png
```

Full write-up: `docs/static_throat_tomography.md`.

## The two-wave invariant is branch-resolved

**Roadmap step 3, properly.** #258 built a static kernel and said plainly it was
not this: no local null momenta, so it could not tell equal-energy collinear from
counterpropagating waves. This round solves the time-dependent field on the
throated ESU, builds the improved conformal stress tensors, and applies exactly
that control.

The known WKB result is the **control, not the result**. The research content is
the difference between the exact multipath throat-coupled field and that limit.

**What is solved.** The retarded field of a pulsed point source, exactly, by
Krein's resolvent formula in the frequency domain, inverted along the retarded
contour `Im ω = ε` — which is exact, since `φ(t) = e^{εt}(1/2π)∫du e^{−iut}
φ̂(u+iε)`. Derivatives are analytic, not differenced: the four-gradient and
Hessian close in form from `∇χ = −(y−(x·y)x)/sin χ` and
`∇∇χ = cot χ (δ_ab − n̂_an̂_b)`.

| | |
| --- | ---: |
| free field vs #254's closed-form image sum | **`3.3e-16`** |
| conformal wave equation, with and without the throat | `4e-16` relative |
| trace of the improved stress tensor | **`1.9e-15`** relative |

The trace is a real test: `□φ` comes from the solve rather than its on-shell
value, so `T^μ_μ = φ(□φ − φ)` instead of vanishing algebraically.

**The known limit, as a limit.** With the arriving directions exactly parallel
or antiparallel by construction (`1e-12`), the pointwise
`𝒩 = (T_A:T_B)/(T_A⁰⁰T_B⁰⁰)` converges to WKB's `(1 − n̂_A·n̂_B)²`: head-on
`3.99995`, collinear `1.8e-10` at `ω₀ = 48`. The collinear null is *stronger*
than leading order — the two wavefronts share their normal exactly, so amplitude
gradients cannot tilt either `k`. Convergence is measured too: with `ε` at the
frequency spacing the answer is four orders wrong and looks plausible.

**The result — multipath destroys the collinear null.** Sources fixed,
observation point fixed, only the branch changes:

| branch pair | `𝒩` exact | geometry |
| --- | ---: | ---: |
| `A` direct + `B` direct | **`1.905e-07`** | `0` |
| `A` **long-way winding image** + `B` direct | **`3.99806`** | `4` |
| `A` direct + `B` **via a mouth** | **`0.56501`** | `0.56367` |

The winding image runs the other way round the sphere, so its arrival direction
reverses and a collinear pair reads head-on. The free control at the same instant
has *no* second arrival (energy product `4e-29` vs `1.2e-02`), so the mouths
**create** the branch rather than bending one. **The collinear null is not
spoiled by curvature corrections — those are `1e-7` here — but by multipath, at
`O(1)`.**

**The `(i,j)` audit, and the control that scopes it.** Writing `j` for the mouth
the source drives and `i` for the mouth the signal leaves from, all four two-leg
paths are enumerated rather than minimised over. The prediction depends on `i`
alone, so the four carry **two** values (`0.563669`, `0.651935`) and the field
has to pick, not merely match a number — it does, to `8.1e-04`.

Then the control PR #258's review taught this arc to run first: the same
channels with **`β = 0`**, the mouths *disconnected*. Swept over `β ∈ [0, 0.26]`,
all inside #257's cone, `𝒩` moves by `6.2e-07` — `7e-06` of the `0.0883` that
separates the two exit mouths — while the channel's weight moves `0.6%`. It has
to: `𝒩` is amplitude-normalized, and a single channel is a single arrival
direction. **This observable sees structure at the mouths, not the connection
between them.** The multipath result stands; the throat's *non-locality* is not
what supplies it. What sees the connection is `𝒲 = −β`, below.

**`ΔT_{μν}` disagrees with `T_A:T_B` completely.** The bilinear cross term
`ΔT = T[φ_A+φ_B] − T[φ_A] − T[φ_B]`, built from three evaluations of the same
functional, is traceless to `1.8e-15` and vanishes **exactly** when either
source is switched off:

| configuration | `T_A:T_B/(T_A⁰⁰T_B⁰⁰)` | `ΔT⁰⁰/√(T_A⁰⁰T_B⁰⁰)` |
| --- | ---: | ---: |
| collinear | `1.9e-07` | **`2.000`** |
| head-on | `3.998` | `1.044` |

The interference energy hits its **maximum possible value, 2** — two parallel
waves adding coherently — exactly where the invariant is null. **A backreaction
estimate driven by `𝒞 = T_A:T_B` would look at the collinear case, see nothing,
and be wrong about its own source by the size of the whole effect.**

**The other corrections, quantified.** Free arrivals land on #253's ledger to
`1.3e-03` with Maslov signs `+ − +`; the throat adds two-leg arrivals, checked at
the causal onset because `R(ω)` has poles and a throat arrival rings up. **Tail:**
`S³ × R` is conformally flat, so Huygens is exact — between arrivals the free
field is `1.4e-08` of its peak against `8.1e-02` with the throat, a factor of
`5.7e+06`. Every tail here is the throat's. **Caustic:** WKB's `1/(4π sin χ)`
diverges at the antipode where the exact kernel is finite and *linear in* `ω`;
the exact/WKB ratio is `|sin(ωe)|`, a function of `ωe` alone, collapsing across
three carriers to `6.6e-15`, so the caustic is cut off at `e* ∼ 1/ω`.

**And it closes back on #258.** `∫dt φ = φ̂(0)`, so the DC content of the solved
time series *is* the static kernel that round did its tomography on. Running the
protocol on numbers from the dynamic solver returns `𝒲 = −0.060010` against
`−β = −0.06`, with the `O(ε²)` contour bias Richardson-extrapolated and both
numbers reported.

**No backreaction:** the stress tensor is computed from the field and never fed
back. That is the next step, and it now has a concrete object to feed.

```bash
python -m experiments.closure_ledger.two_wave_probe
# Verdict: THE_TWO_WAVE_INVARIANT_IS_BRANCH_RESOLVED  (12/12)

python scripts/geometrodynamics_v59_two_wave.py --still v59.png
```

Full write-up: `docs/two_wave_invariant.md`.

## The throat has an interior, and the interior is the delay

**The flux-conserving throat operator, finally.** Every round from #253 to #259
carried the same disclaimer — *point-supported, no interior, no proper length,
no delay* — and what stood in for one was a rank-one **mouth-transfer** model:
field values only, no normal-derivative matching, no reflected channel, `1×1`
where a conserving junction needs `2×2`, and lossy for `κ < 1`.

**Two lines are put in.** A tube of length `L`, cross-section `𝒜` and interior
mass `m` joins the mouths; its Dirichlet-to-Neumann map is exact,

```
N(λ) = 𝒜k [[cot kL, −csc kL], [−csc kL, cot kL]],    k² = λ − m²
```

and the matching is value and flux continuity, `q = −NΦ`. Everything follows.
Since `det N = −(𝒜k)²`, the chart is closed-form: `A(λ) = −N(λ)⁻¹`, so the
transmission amplitude is `β(λ) = csc(kL)/(𝒜k)` and the self-energy is
`α(λ) = cot(kL)/(𝒜k)`. **The boundary condition is now frequency-dependent, and
that dependence *is* the interior.**

**Where the self-adjointness lives.** The conservative object is the **enlarged
system**, ambient `⊕` tube, with the `λ`-*independent* matching above — one
self-adjoint operator on `L²(S³) ⊕ L²([0,L])`. Eliminating the tube leaves a
`λ`-*dependent* boundary condition: `A(λ)` is the **Weyl (`M`-) function** of
that elimination, not itself a self-adjoint operator on the ambient space, which
an energy-dependent boundary condition never is. What it is, is a matrix
**Nevanlinna** function — monotone in `λ` between its poles — and that
monotonicity is the enlarged system's self-adjointness showing through. What is
checked pointwise is that the elimination is *faithful*:

| | |
| --- | ---: |
| `‖BC† − CB†‖`, seven `λ` on both sides of zero | **`0.0`** |
| DtN vs its own interior, **sesquilinear** Green's identity | `1.5e-07` |
| **control** — #255's rank-one transfer model | **`0.30`** |

**The result — the throat transmits at the traversal time.** The measured object
is the **two-mouth block's** impulse response: the source and observer legs are
gone, but `Γ` — the ambient's own mouth-to-mouth propagator — stays in, so this
is the coupled ambient+tube response and not the throat alone. `r₁₁` (same mouth
in and out) starts at **`t = 0`** — a wave that reaches a mouth is partly
reflected instantaneously — and `r₁₂` (opposite mouths) starts at
**`min(L, d)`**, with `d(onset)/dL = **1.0071**` against a predicted `1` below
the ambient path and a spread of `0.0` above it. The ambient *also* connects the
two mouths, along a geodesic of length `d`, whether or not they are joined:
#258's cross-mouth channel and #259's `β = 0` control, now **separated in time**
instead of by rank counting — and the reason the onset saturates. A frozen `A`
transmits at `0.0`, which is what a point throat is.

The ledger is a derivation, not a fit: on the contour `cot x = −i − 2iΣe^{2ikx}`
and `csc x = −2iΣe^{i(2k+1)x}` to `4.5e-16` and `1.7e-15`, so the same-mouth
entry carries `0, 2L, 4L…` and the cross-mouth entry `L, 3L, 5L…`. **The
parities are the physics**, and the reflected channel is the one the rank-one
model does not have at all.

**There *is* a point limit — and it is not a finite `A`.** Freezing `A` at
`A(λ₀)` is exact at `λ₀` and `4.3%`, `17%`, `73%`, `121%` wrong at
`1.05, 1.2, 2, 3 λ₀`. Everything in `A` varies through `kL`, so the range over
which freezing it is defensible is an `O(1/L)` **frequency** scale.
As `L → 0` the antisymmetric channel converges to `−L/(2𝒜)` while the symmetric
one **diverges** like `2/(𝒜λL)`. A first draft concluded from that that the
limit does not exist. It does: a boundary pair is defined up to
`(B, C) → (MB, MC)`, so a diverging *chart matrix* means the limit has **left
the chart**. Row-scaled, the pair converges linearly in `L` (rate `𝒜λ/2 = 2π`,
measured) to

```
(B, C)  ⟶  (P_anti, −P_sym)  ,   i.e.   Φ_anti = 0   and   q_sym = 0
```

a **mixed Dirichlet–Neumann** stratum: maximal (`rank[B|C] = 2` throughout),
self-adjoint, and reached by **no finite Hermitian `A`** since both blocks are
singular — exactly the stratum #257's review said the chart does not cover. So
the correct statement is *"no finite-`A` point limit"*. It is also what a very
short pipe should do: short the two mouths together and store nothing.

**And that zero mode breaks #258's tomography.** At `λ = 0` the static response
collapses onto `[[1,−1],[−1,1]]` to `4e-05`, `det S → 0` **linearly** in `λ`
(coefficient `149.08`, constant to `1e-3` over four decades), so
`𝒲 = S₁₂/det S − G₀` diverges like `1/λ`. **What that falsifies is the generic
finite-`A` family** — every member of which has `rank S = 2` — and *not*
point-ness: the tube's own short-tube stratum gives `R → diag(0, −1/Γ_anti)`,
rank one as well, and the tube converges to it. (The first draft claimed the
stronger and wrong version.) An interior mass restores the rank
(`det S ∝ −148.7 m²`), and off the collapse **`𝒲 = −β(λ)` exactly**, to
`3.1e-13`: #258's theorem survives the generalization and returns the interior's
own amplitude.

**And the candidate fails the stability gate.** `A(λ)` decreases and `Γ(λ)`
increases (#257's Gram identity), so `A − Γ` is strictly monotone between poles
and each channel has **at most one root** — a count, not a scan. The symmetric
channel always has exactly one, and it is at `λ < 0`: **an exponentially growing
mode, for every choice of parameters.** In the `σL, σd ≫ 1` limit its rate
matches **`σ* = 2√(π/𝒜)`** to `1.5e-03` with **no `L` in it**, two mouth
separations agree to `3.9e-09`, and the channel splitting is `1.04·e^{−σ*d}` —
so there the mode **localizes to a single mouth**. It is generated at the
**point-mouth/tube interface**.

The working throat is *not* in that limit, and the qualification matters: at
`𝒜 = 4π` the asymptotic form gives `σ* = 1` while `L = 0.9` gives `1.417`, and
`σ*` runs `1.769 → 1.152` across `L = 0.4 → 3`, a spread of `54%`. An earlier
draft said the mode "belongs to the mouth and not the interior"; the interface
statement plus asymptotic localization is what the data support, and it is what
makes a finite-radius mouth the right discriminator.

**That is the round's closure result, and it gates the roadmap.** An action or a
backreaction computed on a background with a growing mode inherits the mode, so
the next construction is not #261 but a **finite-radius mouth or neck** — the
ambient solved outside two small balls rather than a point interaction with a
radius parameter — with one question to answer: *does the negative mode survive?*

**And the contour rule has two parts, not one.** `ε > σ*` is the analytic
Bromwich condition; at `0.03` *below* `σ*` the inversion returns a field with
support before its own light cone, a pedestal at 99% of the peak. But at a
clearance of `+0.02` the contour is *above* the mode and the pedestal is still
`2.6e-03` — that clearance is `0.95` of the frequency spacing `2π/span`, so the
pole is cleared but **unresolved by the grid**, #259's lesson a second time. Both
`ε > σ*` and `ε − σ* ≫ 2π/span` are needed; at `14–72` spacings the pedestal is
`1.0e-16` and the recovered onset converges to `0.0092`, four time steps. Neither
condition stabilizes anything: above `σ*` the inversion returns the correct
retarded solution *of an unstable system*. Whether a finite-radius mouth or neck
geometry removes the mode is open, and should be settled **before**
stationary-action or backreaction work.

**Which frequencies.** The delay and the bounce ledger are statements about the
model's **analytic structure at all frequencies** — a causal onset is a UV
object, and the probe pulse carries content to `ω ∼ 30`, far above `σ* ∼ 1.4` —
so they are exact results *about this model*, not predictions about a resolved
physical mouth. The static and low-frequency results sit inside the band. And
`𝒜` is a **one-dimensional coupling**, not an area with a radius attached.

```bash
python -m experiments.closure_ledger.finite_throat_probe
# Verdict: THE_INTERIOR_GIVES_A_DELAY_AND_THE_POINT_MOUTH_IS_UNSTABLE  (10/10)
#   (the mode is interface-generated; mouth-localized only for σL, σd ≫ 1)

python scripts/geometrodynamics_v60_finite_throat.py --still v60.png
```

Full write-up: `docs/finite_conservative_throat.md`.

## The negative mode does not survive a finite mouth

**PR #261 — the gate #260 set, answered.** That round found its conservative
throat carried an exponentially growing mode for *every* choice of parameters and
stopped the roadmap on one question: **does it survive a finite-radius mouth?**

**No — and the statement is structural, not parametric.**

**What a resolved mouth changes.** A point interaction must subtract the
`1/(4πχ)` divergence and keeps the **renormalized** self-energy `g(λ)`, which is
*negative* — a leftover of an infinite subtraction, and what the mode fed on. A
sphere needs no subtraction. Smearing the coupling over `∂B_a` — the same
operator on both sides, so the composite stays manifestly self-adjoint — gives

```
𝒢_self(λ) = f(a,λ)·G(a,λ)        𝒢_cross(λ) = f(a,λ)²·G(d,λ)
```

with `G` the **unsubtracted** Green function and `f(χ,λ) = sin(ωχ)/(ω sin χ)` the
regular radial solution. Both are **mean-value identities**, checked against
direct quadrature on `S³`: the cross one to **`1.0e-10`**, the self one to
`4.1e-04` (grid-limited by the singularity at coincidence, and reported as such).

**The signs decide it.** At `λ = −σ²` the tube gives `−coth(κL/2)/(𝒜κ)` and
`−tanh(κL/2)/(𝒜κ)` — strictly **negative**, a passive interior has no restoring
force — while the ambient gives `f·G(a) ± f²·G(d)`, strictly **positive**, every
bracket in `(0,1]` once `a < d/2`, which disjoint mouths require anyway. A
difference of a negative and a positive number has no zero. **3078 samples** over
`(a, d, L, 𝒜, m, σ)`: **0 roots**, worst approach `−5.1e-04`.

**And #260's mode was the linearization.** That round froze the mouth at the
*constant* `1/(4πa)` — the leading term of `G(a,λ) = 1/(4πa) + g(λ) + O(a)`. The
exact `G(a,−κ²)` is **screened**, `≈ e^{−κa}/(4πa)`; the constant is not, so it
eventually beats the tube's `−1/(𝒜κ)` and crosses:

| `a` | linearized root `κ*` | `κ*·a` | exact |
| ---: | ---: | ---: | :---: |
| `0.02` | `50.02` | **`1.0004`** | none |
| `0.05` | `20.05` | **`1.0025`** | none |
| `0.15` | `6.814` | **`1.0221`** | none |
| `0.35` | `3.220` | **`1.1269`** | none |

**The root sits at `κa ≈ 1` — the edge of its own approximation.** The two models
agree to `0.8%` for `κa ≤ 0.1` and differ by `1000%` at `κa = 3`, disagreeing not
in magnitude but in **sign**. #260 suspected exactly this and could only record
the suspicion; this is the demonstration.

**Where the mode went: soft, and positive.** One state below the free gap
`λ = 1`, in the symmetric channel, with

```
λ₀  ⟶  8πa/(𝒜L)
```

two mouth capacitances `4πa` restoring a tube of volume `𝒜L` — ratio `0.998` at
`a = 0.005`. **The point limit drives the mode to zero from *above*.** #260 did
not get a rate slightly wrong; it took a mode approaching `0⁺` like `a` and put
it on the other side of zero, at `λ ≈ −1/a²`.

**The good results survive.** The traversal delay keeps slope **`1.0010`** in `L`
and saturates at the ambient path to `0.0`, the mouth adding only a sub-leading
`O(a)` shift (a first draft predicted `−2a` from an ambient block missing the
shell form factor; the measured slope is quoted and the prediction recorded as
wrong). The static response is still rank one and #258's `𝒲 = −β(λ)` still holds
to `3.6e-12` — all of which came from the *tube's* zero mode, which the mouth
does not touch. The contour is easier too: `ε = 0.4` where #260 needed `ε > 2`.

**What is still put in.** One channel per mouth, so only `ℓ = 0` couples; the
dropped multipoles obey #250's screening law, dipole/monopole `= 0.934·(a/d)`
across a decade in `a`, dropped power `6.9e-05` at the working radius. The mouths
are **spheres in a fixed ambient, not a solved neck**. No backreaction.

**This ungates the roadmap.** #260 blocked stationary action and backreaction
because an integral over a field on a growing background measures the mode. That
reason is gone.

*(#262 removes the balls and finds the same answer as a theorem. It also
corrects one claim here: "one state below the gap" holds for `L < π`, not
structurally — above that the tube's own harmonics enter the gap and each brings
another.)*

```bash
python -m experiments.closure_ledger.finite_mouth_probe
# Verdict: THE_NEGATIVE_MODE_DOES_NOT_SURVIVE_A_FINITE_MOUTH  (9/9)

python scripts/geometrodynamics_v61_finite_mouth.py --still v61.png
```

Full write-up: `docs/finite_radius_mouth.md`.

## The balls removed, and the answer made a theorem

**PR #262 — the one limitation #261 named about itself, closed.** That round
answered the gate, and said plainly where it was weakest: its mouths were
**spheres in a fixed ambient**. The balls were never removed — it smeared the
coupling over `∂B_a` while still using the *whole sphere's* Green function — and
only `ℓ = 0` coupled. Two things could have hidden there: a self-energy wrong
because the ball is still in, and a multipole that goes soft where the monopole
does not.

This round removes them: `Ω = S³ ∖ (B_a(c₁) ∪ B_a(c₂))`, tube glued along the
boundary spheres. **The answer is still no — and it is now a theorem.**

**The theorem.** With the balls removed there is **no subtraction anywhere**, so

```
E[φ,u] = ∫_Ω (|∇φ|² + φ²) dV  +  𝒜 ∫₀^L (|u'|² + m²|u|²) ds
```

is a sum of non-negative terms. `E = 0` forces `φ ≡ 0` on `Ω`; matching then
gives `u(0) = u(L) = 0`, and Poincaré gives `𝒜∫|u'|² ≥ (π/L)²𝒜∫|u|²`. Hence
**`λ > 0` for every configuration — all multipoles, no truncation, no sweep.**
That is a change of footing rather than a refinement: #261 established a *sign*
on a reduced `2×2`; this is positivity of the form itself, and the renormalized
`g(λ) < 0` that #260's mode fed on has nowhere to enter.

**The object it is about, checked.** The exterior DtN `N_ℓ(λ) = −4π sin²a·ψ'/ψ`
comes from shooting `v'' + [λ − ℓ(ℓ+2)/sin²χ]v = 0` from the far pole, and
matches an independent `ℓ=0` closed form to **`1.7e-14`**. It is positive in
every channel and **increasing in `ℓ`** — the monopole is the softest, so the
higher channels cannot be the first to go soft — and `N₀ → 4πa`, the capacitance
of a sphere. Explicit trial configurations give Rayleigh quotients from `0.359`
up, all above the computed lowest mode `0.1075`, and the degenerate purely
interior case lands on the Poincaré floor `π²/L²` to `2e-07`. A **1197-sample**
sweep agrees: `0` roots, worst approach `−1.6e-03`, reaching #261's conclusion
from a different construction (`1/N₀` on the diagonal, not `f(a)G(a)`).

**And the monopole truncation was never a stability limitation.** A one-channel
tube presents a single number at each mouth, so it drives `ℓ = 0` and nothing
else; the `ℓ ≥ 1` sectors are the exterior's own modes, `1.45×` stiffer or more.
#250's `(a/d)^ℓ` screening bounds missed **amplitude**, not the answer.

**What the fixed ambient cost, priced.** `f(a)G(a)` against `1/N₀`: `1.3e-04` at
`a = 0.02, λ = 0`, `3.8e-03` at the working radius, `11%` at `a = 0.35, λ = −4`
— the fraction of the sphere wrongly left in. A limitation with a measured size
is a different object from one with a caveat. The same measurement prices the
approximation this round has *not* removed: the reduced `2×2`'s cross term is
**single-scattering**, its neglected series expands in `cross/self = 0.8·(a/d)`
= `9.5e-04` at the working point and at worst `0.16` anywhere sampled — too
small to flip a sign, and irrelevant to the theorem, which does not go through
the reduced model.

**The soft mode is forced, not found.** The same style of argument that kills the
growing mode produces this one, from the two ends of the gap: `F_sym → +∞` as
`λ → 0⁺` (the tube's `2/(𝒜λL)`), and `→ −∞` as `λ → 1⁻`, because the exterior
stiffness **vanishes** at the free ESU threshold —

```
N₀(λ)  ⟶  2π (π − a + sin a cos a) · (1 − λ)
```

reproduced to `3.1e-05`, first order exactly (error `×0.1` per decade). A
continuous function running `+∞ → −∞` has a zero.

**One correction to #261.** Its "exactly one state below the gap" is a statement
about `L < π`, not a structural one. The channel functions have **poles** at
`λ = (2πj/L)²` and `(π(2j−1)/L)²`; above `L = π` these enter the gap and each
brings a genuine extra state just above it — three at `L = 8`. A pole is a *sign
change with no zero*, so crossing-counting alone reports states that are not
there; the residual separates roots from poles by fifteen orders of magnitude
(`1e-15` against `1e+15`), so the discrimination is not a tuned threshold. None
of it touches the stability answer — every one of those states is positive, as
the form requires.

**What is still put in.** The tube has **one transverse channel**, so `𝒜` is a
coupling and the neck is a quantum-graph edge, not a solved cross-section. The
ambient metric is **fixed**. **No backreaction.** Those are the next round's
subject, not gates on it.

```bash
python -m experiments.closure_ledger.neck_probe
# Verdict: THE_NEGATIVE_MODE_DOES_NOT_SURVIVE_THE_NECK  (9/9)

python scripts/geometrodynamics_v62_neck.py --still v62.png
```

Full write-up: `docs/finite_radius_neck.md`.

## A + B does what rescaling A or B cannot

**PR #263 — the gate #260 set is closed, so this is the roadmap's first GR
question.** And deliberately *not* "does spacetime pinch off?":

> does `A + B` produce a metric response that rescaling `A` or `B` alone cannot?

**Yes.** At the working point **`0.921`** of the interference response lies
outside everything rescaling can reach, and the interference term is
**comparable in size** to the single-wave responses (`‖β_ΔT‖/‖β_A‖ = 1.02`)
rather than a correction to them.

**Why it is a linear-algebra question.** The field equation is linear so the
fields add; `T` is quadratic so `T[A+B] = T[A] + T[B] + ΔT` with `ΔT` bilinear;
linearized Einstein is linear so the responses add. Rescaling `A → cA` sends
`β_A → c²β_A`, so **everything reachable is the two-parameter family
`{c²β_A + d²β_B}`** and the question is a projection residual. Measured off the
full linear *span*, which strictly contains that cone — so the figure is
conservative.

**The channel is forced, not chosen.** The ESU is held static by a fluid this
arc never specifies. A perfect fluid carries no anisotropic stress — in an
orthonormal frame `T_ab = diag(ρ,p,p,p)` whatever the anisotropy — so neither it
nor `Λ` touches the traceless spatial part. The **transverse-traceless** sector
is the only channel whose answer does not depend on what was never put in.

**The response, derived.** Cartan about the ESU in the homogeneous anisotropy:

```
δG^TT_ij = β̈_ij + (8/a²) β_ij        ⟹    ω₃ = 2√2,   ω₃² > 0
```

so the tensor sector is **stable** — #260's gate, applied to this round's own
background. The connection comes from *solving* the torsion-free condition after
a first draft's remembered formula produced a `G₀₀` containing `ä`. Three
validations pass (round `S³`; ESU, independently reproducing `two_wave`'s
`_EINSTEIN`; closed FRW), the first-order piece is automatically traceless, and
`δG_{0i} = 0` identically.

**It is not a universal constant.** `0.88–1.00` across time windows, `0.56–0.99`
across carriers, `0.929` with the throat and `0.986` without. Large everywhere,
constant nowhere — so the range is the headline.

**The control is the round's real content.** A first attempt reported `0.982`
unreachable and it was **pure quadrature noise**: independent rules for the same
quantity correlated at `−0.04`, and nothing about the run looked wrong. Two
uncorrelated noise vectors give a residual of `≈1`, so the failure mode and the
desired result are *the same number*. The cause was the singular set missing the
two **mouths** — and `two_source` puts the first at `(1,0,0,0)`, exactly the
natural quadrature axis, so the rule's own pole sat on a `1/χ⁴` divergence and
refining made it worse. With all eight singular points under a smooth partition
of unity, two refinement levels now agree to correlation `0.970`–`0.999` and
magnitude drift `0.027`, residual moving `0.0029` — under a **deterministic** Householder basis, after an `svd`-derived one made the whole rule platform-dependent.

**And the resonance test, done properly, reverses itself.** A first version
argued the channel was off resonance *by construction*: the conformal scalar on
the ESU has integer spectrum `ω_n = n+1`, so a source built from the free field
rings on integers, and `ω₃ = 2√2` is irrational — `0.172` from the nearest. All
true, **of the uncoupled ambient**. The throat rings where `det(A − Γ(ω))`
vanishes, and those zeros are *not* integers: `0.875, 1.854, 1.872, 2.706,
2.878, …`, the nearest sitting **`0.050`** from `ω₃`, with a local spacing of
only `0.17`. Across sixteen throat configurations the nearest is always within
`0.086`, and at `d = 0.9` it is **`0.001`**. So the corrected statement is a
working-point one pointing the other way — off resonance with the free ambient,
**generically near-resonant with the coupled system** — and that is the
mechanism the first version lacked for the carrier sensitivity.

**And what this channel cannot say.** A traceless shear preserves volume
*exactly* (`det e^β = 1`) and mouth area *to first order* — the measured areal
change is `0.403 ε²`, and **positive**, so what second-order effect exists opens
rather than pinches. **The `n = 3` channel therefore cannot answer whether the
interaction metric moves toward a neck or away from one**; it distorts the mouth
into an equal-area ellipse. That question needs the areal sector on a resolved
neck.

**What is still put in.** The `n = 3` harmonic only; a **fixed** ESU; **point**
sources and #257's **point** throat rather than #261/#262's resolved mouths; and
a **linear** response, not a solved coupled system.

```bash
python -m experiments.closure_ledger.backreaction_probe

python scripts/geometrodynamics_v63_backreaction.py --still v63.png
```

Full write-up: `docs/metric_backreaction.md`.

## The interference metric deforms toward a neck

**PR #264 — the geometric verdict #263 could not give.** #263 answered *does
`A + B` do something rescaling cannot* with a large yes, and then proved its own
channel could not answer the question actually asked: `δA/A = −½⟨h_nn⟩` vanishes
**identically** for any transverse-traceless field. So the question —

> does the interaction metric deform **toward** a neck, **away** from one, or
> merely **oscillate**?

— moves to the scalar sector, posed as an **initial-data constraint solve** and
not an evolution. On a maximal slice the `K` terms in the Hamiltonian constraint
are quadratic, so `δR⁽³⁾ = 16πG δρ` with no time derivatives in it: a constraint
has no sound speed and no Eddington mode, which is exactly what made #263 avoid
the scalar sector.

**Toward a neck — at the wide working throat, off resonance. Both mouths
close.**

```
ΔA/A = ( −2.06e−03 ,  −1.88e−03 )      in units of 2πG
```

Negative in all eight controls — two quadrature levels, two mouth radii, two
gluings.

**And the qualifier is load-bearing.** The working tube carries `𝒜 = 4π` against
a mouth sphere of area `4π sin²a` — wider than its own mouths by `400×` at
`a = 0.05`. Set them equal, so the tube is as narrow as the mouths it joins, and
`k = 1/sin a` puts the *same* length `0.9` at `kL/π = 5.73` and `2.87` — past
five poles and past two. **The sign does not survive:**

| `a` | `kL/π` | `𝒜 = 4π` | matched `𝒜 = 4π sin²a` |
|-----|--------|----------|------------------------|
| 0.05 | 5.732 | closes / closes | **opens / opens** |
| 0.10 | 2.870 | closes / closes | **closes / opens** |

So this is a statement about a throat, not about the interference source. **And the mechanism is not the obvious one:** the interference energy
*alone* would **open** the mouths (`U(c_j) > 0` at both). The throat's own
monopole layers overshoot that and invert it.

**The problem, and why it is hard.** With `g = ψ⁴ĝ`, `ψ = 1+u`, the constraint
is `∇²u + 3u = −2πG δρ` and `ΔA/A = 4u`. That operator is **exactly degenerate**
on `S³` — `4 = (n+1)²` at `n = 1`, the ESU's dipole level — so it has no
solution on the closed sphere. Removing the two mouth balls is what makes it
solvable, and the field is then a source term plus monopole and dipole layers on
the two mouth spheres plus a free kernel element: **twelve unknowns, twelve
equations.** The solvability condition `Σ_j A_j c_j + Σ_j D_j = S_σ` is an
*identity*, not a modelling choice, because `(2/π²) cos χ` is exactly the
projector onto the kernel.

**Two results that came out the other way from expectation.** The dipole layers
are **required** — two monopoles sweep only the plane of the two mouths, and the
monopole-only condition fails by **62.5%** of the obstruction, so without them
there is no solution at all. And then they **do not move the answer**: the
off-plane response is `6e−17`. `ΔA/A` is, to `0.09%`, a linear functional of the
obstruction alone — which is lucky, because the `ℓ = 1` source moments drift
`41%` between quadrature levels where the obstruction drifts `1.5%`.

**Why.** The tube's `ℓ = 0` constraint channel is `∂_s² + 4π/𝒜` — a **cavity**.
At `kL = nπ` the response has a pole and the sign flips; the scan finds flips at
`3.133` and `6.260` against `π` and `2π`. The working throat sits at `kL = 0.9`,
inside the first cell; the matched throat does not.

**One bug that check found.** The `ℓ = 1` rows were a `cosh`/`sinh` transfer
matrix, which costs a condition number of `e^{2κL}` — invisible at `𝒜 = 4π`
(`e^{1.8} = 6`), fatal at the matched area (`e^{36} = 4.4e+15`). The first
matched-tube run reported `cond = 2.9e+15` **and an answer anyway**. Carrying
the tube's end amplitudes as unknowns never forms `e^{+κL}`: `18×18`, every
coefficient bounded by one, `5.5e+07` at the matched area and `1.5e+04` (from
`2.1e+05`) at the wide one. The reference solves reproduce to the *same*
`4e−10`, so it is a change of form and not of content.

**What is still put in.** The ESU's fluid is held **rigid**; the source is #263's,
on a **fixed** background with **point** sources; the response is **linear** in
`G` and quadratic in the wave amplitude.

```bash
python -m experiments.closure_ledger.areal_probe

python scripts/geometrodynamics_v64_areal.py --still v64.png
```

Full write-up: `docs/signed_areal_response.md`.

## Which throat is physical — and the sign reverses

**PR #265 — the geometry stops being decoration.** #264 found that matching the
tube's area to its own mouths *flips* the sign of `ΔA/A`. So the question could
not be deferred: `𝒜` and `L` were free parameters, and which values are physical?

**They were never free.** On a maximal slice the background constraint is
`R̂ = 16πGρ̄`, so a profile does not choose its matter — the matter is whatever
the profile implies. A product tube of area `𝒜` has `R̂ = 8π/𝒜`:

| throat | `ρ_tube/ρ̄` |
|--------|-------------|
| #261–#264, `𝒜 = 4π` | **`1/3`** |
| matched, `𝒜 = 4π sin²a` | **`133`** |

Neither is the ambient's own fluid.

**The throat that is forced.** Ask for one needing *no* matter (`R̂ = 0`) and
gluing on with *no* surface layer. `R̂ = 0` integrates to `f'² = 1 − f₀/f`, and
smooth gluing at mouth radius `a` forces

```
f₀ = sin³a          L = 2[sin³a·arccosh(1/sin a) + sin a cos a] ≈ 2a
                    I = ∫ds/f² = 4 cos a / sin³a
```

**No free parameter is left.** The closed forms check against quadrature to
`1e-12`, and the conductance is exactly `N₀(a,4)/4` at every radius.

**And it is an Einstein–Rosen bridge, which derives its mass.** `R̂ = 0`, `K = 0`
and a spherical neck don't merely *permit* one — they are one. The
time-symmetric Schwarzschild slice `ds² = dr²/(1−2M/r) + r²dΩ²` in proper radial
distance is exactly `f'² = 1 − 2M/f`, so **`f₀ = 2M`** and

```
M = sin³a / 2          the throat's mass, from the size of the excised mouth
```

Three quasi-local masses agree exactly — the Schwarzschild parameter, the
irreducible mass `√(A/16π)` (the neck area is `16πM²`), and the Hawking mass,
which is *constant* along the vacuum piece. And the gluing condition **is** a
mass statement: `(f/2)(1−f'²)` is `f₀/2` on the throat and `sin³χ/2` on the
ambient, so *the seam is smooth exactly when the Hawking mass doesn't jump.*

What it does not say, each asserted in the tests: no asymptotic region so **no
ADM mass** (the derived mass is quasi-local, unambiguous only because the
Hawking mass is constant); it is **dimensionless**, `M/R`, which is all PR #52's
scale-modulus theorem allows; and both ends sew into the *same* `S³`, so it is a
handle of Misner's kind.

**And the neck — narrowly.** What is proved is an identity:

```
H = 0 at the neck ,  K_ij = 0 on the slice   ⟹   θ₊ = θ₋ = 0
```

so the neck is a minimal surface and a **marginal sphere (MOTS) of this slice**.
That is a statement about one surface in one slice, and it is all of it. It is
**not** shown to be an *apparent horizon* — that is the **outermost** MOTS, a
global condition on the slice nothing here evaluates — and it is **not** shown
to be *non-traversable*, which is a property of the Lorentzian development,
while this is spatial initial data with no lapse chosen. Non-traversability
*does* follow if the development is additionally taken to be the standard vacuum
Schwarzschild/Einstein–Rosen one, and it is under **that** added assumption that
this becomes the vacuum face of the arc's earlier "connected implies exotic".

**There is no cavity.** `∇² + R̂/2` with `R̂ = 0` is the plain Laplacian:
`(f²u')' = 0`, solutions monotone. #264's resonances at `kL = nπ` and its sign
flips were properties of **matter in the tube**, not of a throat.

**And the sign reverses.**

```
ΔA/A = ( +6.64 , +8.58 )      in units of 2πG      — both mouths OPEN
```

**The mechanism is one number.** Split any symmetric two-port as
`Y = G·[[−1,1],[1,−1]] + shunt·I`. The shunt is the flux a *uniform* potential
drives into the throat, and `(f²u')' = 0` makes it vanish **identically** for a
vacuum tube. Scanned over eight orders, the conductance never changes the sign;
the shunt passes through a pole near `2e−03` and flips it. #264's tube sat at
`6.07`.

**What it costs.** The response is `3000×` larger and grows as `a⁻³`, because a
throat with zero shunt barely lifts the constraint's exact degeneracy. The sign
is robust; **the amplitude at which linearising is legitimate is now the binding
question**, and this round does not answer it.

### Release hardening — the two-port in closed form

*A correctness repair to what #265 shipped, not a new result. The geometry and
the answer above are unchanged.*

`f'² = 1 − f₀/f` is `f = f₀cosh²x` with `ds = 2f dx`, which turns
`(f²u')' = ℓ(ℓ+1)u` into `y'' = (2ℓ+1)²y` under `R = y/cosh x` — constant
coefficients. The half-length has `e^{−X} = tan(a/2)` **exactly**, so with
`k = 2ℓ+1` and `q = tan^{2k}(a/2)` the whole two-port is rational in `q`:

```
D_ℓ = −2π sin a [ k(1+q²)/(1−q²) − cos a ]      C_ℓ = +4π sin a · kq/(1−q²)
```

That is now the production `admittance`. The Riccati solve is **kept as a
validator** (`admittance_riccati`), not deleted — because the closed form needs
something independent to be checked against.

**What was wrong with it.** It formed the cross term as `½(s − t)` from two
eigenchannel values that agree to more digits than the solver carries. At
`a = 0.05` it is right to `1e-13` at `ℓ = 0` and to four figures at `ℓ = 1`, but
at `ℓ = 2` it returns **`−1.17e-14` for a true `+3.00e-16`** — wrong sign, and
larger than the answer. The diagonal was never affected (`1e-14` in every
channel); the floor is `~1e-12` in `|Y₁₂|`. The tests pin **the boundary, not
the `39×` factor** — that factor is one solver's step sequence in one build.

**#265's answer is unchanged**: `solve_matching` uses only `ℓ = 0` and `ℓ = 1`,
both above the floor, and `ΔA/A` moves in the *thirteenth* digit.

**And the closed form gives the hierarchy for free.**

```
C_ℓ → 4π(2ℓ+1) sin a · tan^{4ℓ+2}(a/2)  ~  a^{4ℓ+3}
```

— fitted exponents `3.000000 / 7.000004 / 11.000009 / 15.000013`. Each unit of
angular momentum costs **four powers of the mouth radius**, and `C₀/C₁ = 8.5e5`
at `a = 0.05`. The four `n = 1` ESU harmonics split locally as `1 ⊕ 3`
(`X⁰ = cos χ` is `ℓ = 0` at the mouth, the three `Xⁱ = sin χ n̂ⁱ` are `ℓ = 1`),
so the kernel's two pieces cross four powers of `a` apart.

> The statement this supports, and the only one: **the static scalar Laplacian
> on this scalar-flat spatial throat suppresses the local `ℓ = 1`
> mouth-to-mouth channel by `~10⁻⁹` at `a = 0.05`, while preserving a much
> stronger monopole channel.**

It is **not** a claim that orientation information cannot cross the throat —
one operator, one slice, **no lapse chosen**, and the `ℓ = 1` channel is small
rather than zero. Two scope corrections go with it: `f_min > 0` is forced
within #265's class (spherical, scalar-flat, `K_ij = 0`, `C¹`-matched), not by
Einstein's equations generally; and `physical_throat` supplies **spatial initial
data only**.

```bash
python -m experiments.closure_ledger.physical_throat_probe

python scripts/geometrodynamics_v65_throat.py --still v65.png
```

Full write-up: `docs/which_throat_is_physical.md`.

## Two waves, and where they connect inner to outer

**PR #266 — revisiting v46 before the nonlinear arc.** v46 put one scalar wave
on the great circle through a source and its antipode and found a negative
result: the curve is a **graph** `r = f(σ)`, so its radial winding is identically
zero — **a height field cannot wind**, and one wave never meets itself.

Everything since has needed *two* waves. So: one pulsing **outward**, one
pulsing **inward**, both refocusing at the antipode — do they connect?

**Yes. At the antipode, on the seam, at the refocus.** One curve reaches exactly
`R_inner` and the other exactly `R_outer`, and glued those are one point.

**And the threshold is not a new number.** A single wave crosses the seam when
`εu = gap/2`; the pair spans `2ε|u|` of the radial circle and touches through it
when that reaches `gap` — the same inequality:

| | |
|--|--|
| single-wave wrap gain | `0.220059` |
| pair-contact gain | `0.220059` |
| difference | `0.0` |

v46's *"the wave comes back inside the circle"* and this round's *"the two
pulses connect inner to outer"* are one event described twice.

**What two waves can do that one cannot.** Above threshold the tangency opens
into an arc, bounded by two crossings, on which the band between the two curves
covers the *whole* radial circle — no radius is left outside the pair. A single
wave past its own wrap threshold still leaves every radius outside itself,
because it is a graph. **Two graphs bound a band, and a band can be radially
surjective.**

Two details worth having: the antipodal refocus is a **rarefaction**, so it is
the *inward*-driven wave that reaches `R_outer`; and meeting mid-flight — the
two travelling pulses crossing at the quarter points — is the *worst* place, not
the best, costing `7–9×` more because they partially cancel.

**What is still put in.** The crossing rule is a **representation** choice, the
field is **linear** on a **fixed** background so the two waves do **not
interact**, and the gain is a **display** amplitude. This is not a claim that two
physical waves reconnect a throat — it is that v46's obstruction does not apply
to two of them.


### Off the degenerate axis: the offset, and the signs

The co-located pair is the **most degenerate** configuration the construction
has: both wave histories hang off one antipodal axis, so bringing them together
at one pole invites either exact overlap or exact cancellation and tests
neither. Two knobs move off it — the source separation `α`, and the radial sense
each wave is driven in:

    δ = r_A − r_B = ε (s_A u_A − s_B u_B)

**Opposed** signs give the *sum* of the two fields; **like** signs give the
*difference*. That one line is the whole asymmetry.

**A correction to the framing first.** Inner–inner and outer–outer are not two
cases, they are **one** — `|δ|` agrees exactly, as a difference of fields, to the
bit. Flipping both signs is a reflection about `R_mid`, an isometry of the glued
radial circle. So the picture cannot distinguish them, and the reason is worth
being blunt about: *the radial direction here carries the field's amplitude, not
its direction of propagation.* That is a limitation of the representation, stated
rather than worked around.

**The bisector.** `σ = α/2` is equidistant from both sources, so `u_A = u_B` on
it identically. A **like-signed** pair therefore has `δ ≡ 0` there — the two
curves are the *same curve*, never separated by a hair, so no gain however large
carries them through the seam. An **opposed** pair has `δ = 2εu(α/2)`, as large
as it can be. There are two such axes, `α/2` and `α/2 − π`, and the far one is
the cheaper because it sits nearer the antipodal caustic.

**So yes — and the offset is what produces it.** Above threshold the opposed
pair's contact opens into an arc **centred on the bisector to machine zero**,
off both the sources and their antipodes, on which the like-signed pair's contact
set is **empty at every offset tested**. At `α = 0` the bisector collapses onto
the source axis and there is nothing off-axis to find: the degeneracy, recovered
as a coordinate fact.

| | |
|--|--|
| threshold at `α = 0` → `α = π` | `0.2201` → `1.6639` (`7.56×`) |
| timing, against the pulse crossing `t = α/2` | `0.0031π` |
| price of exclusivity | `1.68–3.74×` |
| cheapest point pins to one of the four axes from | `α = 0.125π` |

**Exclusive is not cheap.** The globally cheapest connection stays on a source
axis or an antipode and is available to *both* pairs. Both numbers are reported.

```bash
python -m experiments.closure_ledger.two_wave_slice_probe

python scripts/geometrodynamics_v66_two_wave_slice.py --still v66.png
```

Full write-up: `docs/two_wave_slice.md`.

## One field on one surface — and the antipode is parity-dependent

**The objection lands.** v66 drew **two** curves and asked whether their images
meet through the glued seam. Two curves in one frame are two surfaces, and
reading their overlap as a connection is a statement about a picture, not about
a field. If the two contributions are two pieces of one scalar deformation of
one surface there is only ever **one** curve, `r = R_mid + ε(s_A u_A + s_B u_B)`,
and the question is whether *it* reaches `R_outer` at one `θ` and `R_inner` at
another.

**The repair costs nothing, which is the surprise.** `δ = r_A − r_B` — the
quantity v66 plotted as a separation between two curves — **is** the one-surface
deformation with the second sign flipped, the same array to `2` ulp of `R_mid`.
Every v66 number survives, with the two configurations **swapping names**:

    v66 "like-signed"  ==  one surface OPPOSED
    v66 "opposed"      ==  one surface LIKE-signed

which inverts v66's headline: its cheapest-when-co-located result belongs to the
*like* pair, and its identically-zero bisector is the **node of the opposed
field**, which is where it belongs.

**Coincidence cancels exactly.** `α = 0` with opposite orientation gives `u ≡ 0`
at every time — zero, not small — so no amplitude connects it.

**The monochromatic law.** `u = −2A sin(mα/2) sin(mθ − ωt)`, verified
symbolically and on a grid, so `B = 2A|sin(mα/2)|` and the optimum is
`α* = π/m` — **half a wavelength**, with the antipode simply the `m = 1` member.
And `sin(mπ/2)` is `±1` for odd `m` and `0` for even `m`:

> **the antipode is parity-dependent** — maximal for odd modes, exactly
> cancelling for even ones. Not a visualization effect: on `S³` the same parity
> is `Z_n(π) = (−1)ⁿ`, checked at `2.0000` and `0.0000`.

**Where the two models part company.** A zonal harmonic is *centred*
(`Z_n(0) = 1`, `|Z_n| ≤ 1`), so `|Z_A − Z_B| ≤ 2` with equality only where one
focus sees `+1` and the other `−1` — exactly the antipode with odd `n`. For
zonal modes `α* = π` for **every** odd `n` and it *saturates* the bound; half a
wavelength reaches only `1.10–1.41`. For even `n` the antipode cancels and
nothing reaches the bound at all. **The parity carries across the two models
exactly; the location of the optimum does not.** (The kernel here is `n = 1`,
odd — so for it the antipode is optimal *and* saturating.)

**A pulse is not a mode.** v46's field carries a power-weighted mean `n ≈ 10`
with fifteen modes holding 90% of the power. For it the `1/|sin|` divergence is
confined to about one pulse width; past that the pulses stop overlapping and the
threshold **saturates** at `0.2163` instead of falling to `0.13`.

**The chord, and what it costs.** At the optimum the two extrema sit `π/m` apart,
so `L = √(D² + 4 R_out R_in sin²(π/2m))` falls from `2.000` to the purely radial
gap `0.520`. At fixed *display amplitude* the span is flat at `2.0000` across the
whole family — same deformation, shorter connection. But `E ∝ ω²A²`, so at fixed
**energy** `A ∝ 1/ω` and the span falls as fast as the chord: the highest mode
that still spans the gap is `m = 7`. No favourable frequency is claimed — that
needs an energy normalisation and a packet focusing law this model lacks. What is
claimed is narrower: **a frequency slider cannot hold displacement fixed and then
be read as constant-energy physics.**

```bash
python -m experiments.closure_ledger.one_surface_probe
```

Full write-up: `docs/one_surface.md`.

### Where each front sits on that surface

Asked inside the one-surface object: as the two axes move apart, where do `A`
and `B` individually sit, what are their signs, and how does the surface answer?
Only the **surface** is ever a closed curve in the annulus; the two
contributions appear on graphs of field against `σ`, and the annulus panels
colour the single curve by which front owns each arc. An inward dent is a
negative contribution and an outward one positive, so each front's sign reads
straight off the surface.

| offset `α/π` | peak `c_A` | peak `u` | amplification | overlap arc |
|--|--|--|--|--|
| `0.00` | `0.6710` | `0.0000` | `0.0000` | `0.794` |
| `0.15` | `1.1796` | `1.1994` | `1.0168` | `0.148` |
| `0.25` | `1.1796` | `1.1978` | `1.0155` | `0.000` |
| `1.00` | `1.1796` | `1.1935` | `1.0118` | `0.000` |

At `α = 0` the surface is a **perfect circle** — the contributions cancel
identically. Past one pulse width they stop overlapping at all, and the total is
`1.012–1.017×` **one** contribution, peaking exactly where a single one does.

> The offset does not turn interference on. It turns the **cancellation** off,
> and what is left is two nearly independent dents in one surface.

```bash
python scripts/geometrodynamics_v68_two_fronts.py --still v68.png
```

## The centre as a finite bearing, not a point

**The point was doing work, and it cost `f = 0`.** Every picture in this arc put
a point in the middle, because a point is where the clock-hands story works: two
radial arms `P_A → O → P_B` change direction at `O` for free, since at a point
there is no angular direction left to change. That is the property the
connection is wanted for. It is bought where the geometry stops existing.

**Blow it up.** Keep `dℓ² = ds² + f(s)²dΩ²` and set `f_min = f₀ > 0`. The middle
becomes a small circle in the 2-D cross-section, or the space of radial
directions `S^{d−1}` — `RP^{d−1}` if the clock hand is an unoriented axis.

**The arms are the repo's own geometry with the symmetry dropped.**

```
L(F) = √(F(F − f₀)) + f₀ arcosh√(F/f₀)        I(F) = (2/f₀)√(1 − f₀/F)
```

Set `f_o = f_i = sin a`, `f₀ = sin³a` and these reproduce
`VacuumThroat.length()` and `.resistance()` **bit for bit**. So `L_o ≠ L_i` is
ordinary — scanned to `L_o/L_i = 437` with nothing breaking — and the old
vacuole's one shared arbitrary radial gap is gone.

**Two caveats that the first draft of this section missed.** Unequal arms are
an *intrinsic* statement: they are truncations of one scalar-flat profile. They
are **not** a fully matched #265 throat with the symmetry removed, because `C¹`
matching to a unit round `S³` forces `f₀ = sin³a_j = F_j³` at each end, and one
common `f₀` fixes `F = f₀^{1/3}` uniquely — so *both matched mouths have the
same scale*, and asymmetric arms need asymmetric ambient attachments. And
`R_inner/R_outer` does not lose all significance: the *endpoint scale ratio* is
load-bearing, since `w_i/w_o = f_i/f_o`. What loses significance is the
vacuole's **arbitrary drawing ratio**.

A feature of angular width `Δθ` has physical width `f(s)Δθ`, so it is
**squeezed into the bearing and let out again** rather than teleporting at
fixed size; `w_i/w_o = f_i/f_o`, with `f₀` nowhere in it.

**And the result is a correction to the proposal.** Turning through `α` around
a bearing of radius `f₀` looks like it should cost the arc, `f₀α`. That is exact
for the down-turn-up route and an honest upper bound — but the geodesic spreads
the turn instead. **Why it wins is Pythagoras, not leverage:** the corner pays
its angle as *pure transverse motion* (`f₀α`, first order), while the geodesic
*tilts* motion that is already radial, and a tilt costs `≈ ½f²θ′²ds` — second
order.

```
T(α) = α²/(2I₂) + O(α⁴)  ,   I₂ = ∫ds/f²      quadratic, not linear
```

Leading order, not an exact law: the exact object is the integrated
`turn_cost`, which is `0.9248` of the quadratic value at `π`. And `I₂` is **not
a new quantity** — it is `physical_throat`'s own resistance, so
`T(α) = α²(4π/I₂)/(8π)` at angular dimension `q = 2`. Long arms give
`I₂ → 4/f₀` and `T → f₀α²/8`. Checked against the integrated geodesic, not the
expansion: exact to `8e-05` at `α = 0.1`. The geodesic spends `1.25%` of the
arc at `α = 0.1` and `36%` at `π`.

*Where* the turn happens also came out backwards in the first draft: `θ′ = h/f²`
puts the angular rate **highest where `f` is smallest**, so the geodesic hugs
the neck — `76%` of the turn inside `f < 2.4 f₀`.

**So the property the point was wanted for survives, more strongly than
proposed.** A half-turn costs `8.4e-04` of the arms — and `π` is the largest
separation there is, since `bearing_distance` reduces any pair of directions to
`[0, π]`, so that is the worst case over the whole configuration space. **No
reachable orientation makes the hinge cost as much as the journey.** (An
earlier draft quoted a `104` rad "break-even angle"; withdrawn — it extrapolates
outside both the law's domain and the configuration space.) And the point model
is the **limit**, not a rival: `T` is linear in `f₀`.

**Intersection becomes overlap.** Two fronts land on the bearing at angular
positions. *Whether* they meet is a question about angles with `f₀` nowhere in
it; *how big* the meeting is, is `f₀ × (overlap angle)`. So `f₀ → 0` does **not**
make every route meet. **As `f₀ → 0` the angular incidence survives and the
physical interaction region collapses:** direction of arrival and angular
overlap never involved `f₀`, while the region where the fronts actually share
space is `f₀ ×` (overlap angle) and goes to zero — as does the separation of two
that miss. (The *size* law is dimension-dependent: a length on the drawn `S¹`
cross-section, an area `~f₀²` on `S²`, a volume `~f₀³` on `S³`. The yes/no
criterion is not.) The distinction survives as a yes/no and disappears as a length.

**The deeper identity.** `I₂` appearing in both the monopole conductance and
the hinge is not two calculations sharing a number. They are **one Dirichlet
form** on the tube:

```
minimise  E[φ] = ∫ f² φ'² ds   at fixed increment   ⟹   (f²φ')' = 0
```

Read it at `φ = u` and the conserved current *is* the monopole flux `4πf²u′`;
read it at `φ = θ` and it *is* Clairaut's `h = f²θ′`. **Static monopole flux
and infinitesimal throat rotation follow the same spatial weighting** — but
only at one dimension, and the first draft did not say so. The azimuth's weight
is the *metric* coefficient `f²` for every bearing dimension; the monopole's is
the *volume* element `f^q` for an `S^q` cross-section, so its resistance is
`∫ds/f^q`. They coincide **exactly at `q = 2`** — the physical case here, a
3-D spatial throat, and what `physical_throat` carries. The great-circle
reduction of the hinge *is* dimension-free; this identity is not.

The sharpest form is about the *profiles*, not the numbers: normalised to their
own total, the monopole potential and the geodesic azimuth are the **same
function of position** along the tube, with the deviation falling as `α²`
(`4.9e-03` at `α = 1` → `4.9e-07` at `α = 0.01`, a clean 100× per decade).
That is why *infinitesimal* is the operative word.

**And the moment hierarchy says what is universal.** Expanding exactly,

```
T(α) = α²/(2I₂) − α⁴I₄/(8I₂⁴) + O(α⁶)      I_n = ∫ds/fⁿ
shape = T/(α²/2I₂) = 1 − α²I₄/(4I₂³)
```

- **The universal thing is the leading functional form** `α²/(2I₂)` — every
  neck obeys it with its own `I₂`, which is *not* itself universal (`4/f₀` here
  against `π/f₀` there). What `I₂` has is a second job: at `q = 2` it is also
  the monopole resistance.
- **`I₄` is the first *additional independent* moment**, and where the neck's
  shape first shows. Not the entire profile dependence: `I₆` and beyond enter
  at `O(α⁶)` and matter by `α = π`.

| profile | `I₂` | `I₄` | shape |
|--|--|--|--|
| scalar-flat | `4/f₀` | `32/(15f₀³)` | `1 − α²/120` |
| hyperbolic `√(f₀²+s²)` | `π/f₀` | `π/(2f₀³)` | `1 − α²/(8π²)` |

`1/120` against `1/79` sets how fast they separate — the shape difference is
`α²(1/79 − 1/120)`, so `4.3e-05` at `α = 0.1` growing to `3.5e-02` at `π`. (An
earlier draft said they "agree to eight digits" at `α = 0.1`; **withdrawn** —
eight digits is how well each profile matches *its own* quartic law, not how
well the two match *each other*.) Every moment has a closed form: substitute
`t = f′` and `I_n = (2/f₀^{n−1})∫₀^T(1−t²)^{n−2}dt`.

**How far it generalises, measured.** `T = α²/(2I)` never used the profile, and
holds to `1.3e-04` on an unrelated one (`f = √(f₀²+s²)`, `I → π/f₀`). The
`O(α⁴)` correction does not: the shape at `α = π` is `0.9250` scalar-flat
against `0.8886` hyperbolic. **The quadratic law is about necks; the ~8–11%
deficit at a half turn is about a particular neck.**

**Scope.** Geometry only — a metric, its geodesics, and an angular width carried
along them. No field equation is solved, nothing evolves, and this does not
choose between the three candidate bulks; it works the finite bearing out far
enough to be compared with the finite caustic ring and the finite neck with
moving attachment maps.

```bash
python -m experiments.closure_ledger.regularized_center_probe

python scripts/geometrodynamics_v69_regularized_center.py --still v69.png
```

Full write-up: `docs/regularized_center.md`.

## What higher dimension does to the bulk picture

**3-D intuition models an extra dimension as "the same sphere, with another
direction available."** It is not, and the ways it is not bear directly on the
finite bearing.

**A correction first.** The familiar "spheres peak at 5D" is the **unit ball**,
`V_d = π^{d/2}/Γ(d/2+1)`, peaking at `d = 5`. The unit *sphere*'s surface,
`A_{d−1} = 2π^{d/2}/Γ(d/2)`, peaks two later at `d = 7` — the sphere being
`S⁶ ⊂ ℝ⁷`. And neither is a fact about dimension alone: the two carry different
units at different `d`, so comparing across `d` picks a length scale and the
peak follows it — `d = 1` at `R = 0.5`, `d = 5` at `R = 1`, `d = 100` at
`R = 4`.

**Almost all of a sphere is at the equator of any chosen point.** The shell at
angle `χ` has measure `∝ sin^{n−1}χ`, and `χ = π/2 + δ` gives
`e^{−(n−1)δ²/2}` — a band of width `~1/√n`. Measured, `std(χ)·√n` runs
`0.9669 → 1.000000` over `n = 2 … 1000`.

**So the antipode is an extremely non-generic relation.** Random directions have
`x·y` of width `1/√n`, so `α → π/2`; the fraction with `α > 0.99π` is `3.2e-04`
on `S²` and *zero* in `2e+05` samples by `n = 10`. Selecting `x ↔ −x` is not
"pairing a point with the far one" — it picks a vanishing-measure relation out
of an overwhelming nearly-orthogonal majority, and gets **more** non-generic as
dimension rises. (That does not make it correct; it removes the bland reading.)

**And the collapse is `fⁿ`, not `f`.** For `dℓ² = ds² + f²dΩ_n²` the transverse
measure of an angular patch is `fⁿ dΩ_n`:

| squeeze `f₀/F` | `S¹` | `S²` | `S³` | `S⁴` |
|--|--|--|--|--|
| `1e-03` | `1.0e-03` | `1.0e-06` | `1.0e-09` | `1.0e-12` |

> **The angular overlap can stay finite while the physical overlap collapses as
> `f₀ⁿ`.**

**Which `n` is physical depends on which object is drawn**, and that has to stay
explicit or the exponent will migrate between objects that do not share it. `n`
is the dimension of the object's own transverse sphere: the drawn cross-section
is `S¹`, **PR #265's spatial throat is `S²`** — `n = 2`, understating the drawing
by a **thousand**, and its neck area is the measured `4π f₀²` — while the `S³`
that gives the millionfold figure is a *bearing in a four-spatial-dimensional
embedding*, a different object. Nothing here licenses carrying an exponent from
one to the other.

That changes what PR #268's picture is a picture *of*: not two thick ribbons
squeezing until they touch, but **large angular structure → tiny proper measure →
large angular structure**, angular labels intact throughout — two angular sectors
becoming coincident on a greatly compressed direction space, then re-expanding
into different radial sectors. The yes/no overlap criterion is untouched; it was
always angular, so the drawing need not force a dramatic macroscopic crossing:
`ΔΩ` stays constant while `V_overlap ∝ f(s)ⁿ`, and the intersection is real in
the topology of the coordinate mapping and extraordinarily small in measure.

**And the finite centre is a routing manifold, not a hub.** Directional capacity
— how many directions a bearing resolves at a given angular resolution — is
**dimensionless**: at `20°` an `S³` bearing distinguishes `113.5` directions and
an `S²⁰` one `2.2e+10`, and the number is *bit-identical* across `f₀ = 1e-01 …
1e-07` while the bearing's proper measure runs `1.974e-02 → 1.974e-20`. So the
singular centre is not obtained because every direction becomes equivalent
there. It is obtained because an entire finite direction space is compressed to
zero proper measure with its angular structure intact — which is a different
statement, and the `f₀ → 0` limit separates three things that were being run
together: angular incidence survives, directional capacity survives, proper
interaction measure collapses as `f₀ⁿ`.

**Orientability flips with parity — and this repo uses two quotients that are
always opposite.** `ℝP^n` is orientable iff `n` is odd (`det(−I_{n+1}) =
(−1)^{n+1}`). The repo carries the **spatial** quotient `S^d/± = ℝP^d` *and* the
**two-body exchange** space `(ℝ^d∖0)/± ≃ ℝP^{d−1}`, one apart:

| spatial `d` | spatial `ℝP^d` | exchange `ℝP^{d−1}` | `π₁`(exchange) |
|--|--|--|--|
| 2 | non-orientable | orientable | `ℤ` (braid) |
| **3** | **orientable** | **non-orientable** | `ℤ₂` |
| 4 | non-orientable | orientable | `ℤ₂` |

At `d = 3` the Pin⁻ structure that makes the throat a spinor lives on the
*exchange* `ℝP²`. Raising the spatial dimension by one **swaps which is which**,
so that mechanism would have to be re-derived rather than carried across. Said
as a consequence *if* the dimension moved — not an argument that it should.

**And `S³` is not a generic sphere.** `S³ ≅ SU(2)`; it is parallelizable (the
frame `q·i, q·j, q·k`, orthonormal to `6.7e-16` everywhere), which only `S¹`,
`S³` and `S⁷` are; and it carries the Hopf fibration `S¹ → S³ → S²`. `S²` admits
no nowhere-zero tangent field at all. So none of the above is a smooth trend to
extrapolate.

**Scope.** Measure, orientation and frames on round spheres. No field equation
is solved, nothing evolves, and the embedding-centre reading of the bearing —
that `f₀ > 0` restores at finite size the direction space the origin crushed —
is marked as an interpretation, not a result.

```bash
python -m experiments.closure_ledger.hyperspherical_probe

python scripts/geometrodynamics_v70_hyperspherical.py --still v70.png
```

Full write-up: `docs/hyperspherical.md`.

## The first evolved Einstein equations (PR #270)

Every gravity result above this line is stationary, weak-field or linearized, and
`THESIS.md` has said in the same words across five rounds that *"the strong-field
endpoint (a horizon / a resolved throat) is left for full numerical relativity."*
Nothing in the tree evolved the Einstein equations in time. This round is the
first that does, at the highest-symmetry 4+1 problem — `D = 5`, spherical
symmetry, one minimally coupled massless scalar — in **horizon-penetrating**
ingoing Eddington–Finkelstein coordinates,

    ds² = −A(v,r) e^{2δ(v,r)} dv² + 2 e^{δ(v,r)} dv dr + r² dΩ_n² ,   n = 3

Vacuum is not an option: Birkhoff in `D` dimensions makes Tangherlini the unique
spherically symmetric vacuum, so the scalar is the dynamical content.

**Derived, not recalled.** The metric, connection, Ricci and Einstein tensors are
built in sympy for **general `n`** and the system self-checks at both `n = 3` and
`n = 2` — the latter being the known `D = 4` system, which is what validates the
general-`n` derivation. What comes out:

    rr    →   ∂_r δ = (κ/n) · r · (∂_r φ)²
    vr    →   (r^{n−1} e^δ A)' = (n−1) r^{n−2} e^δ
    wave  →   2 r^n ∂_r(∂_v φ) + n r^{n−1} ∂_v φ + ∂_r(e^δ A r^n ∂_r φ) = 0
    vv    →   an independent equation containing ∂_v A — never used

The `vr` result is the surprise: it is not an ODE to integrate alongside `A`, it
is an exact **quadrature**.

**The Einstein equation the code never solves converges at second order.** The
hierarchy *solves* `rr` and `vr` on every slice, so their residuals are
identically zero and testing them would be circular. `vv` is the one independent
component left over, it carries `∂_v A`, and the code never forms `∂_v A` for any
other purpose:

| points | spacing | max abs `vv` residual | rate |
|--|--|--|--|
| 400 | `0.0501` | `1.5511e-04` | — |
| 800 | `0.0250` | `3.9070e-05` | **`1.989`** |
| 1600 | `0.0125` | `9.7862e-06` | **`1.997`** |
| 3200 | `0.0063` | `2.4478e-06` | **`1.999`** |

Stated as the characteristic-scheme *analogue* of a Hamiltonian/momentum
constraint test, not as one. Two exact solutions pin the scheme first:
Tangherlini comes back at machine precision (`1.6e-15`, `δ ≡ 0`, `ψ ≡ 0`), and
the closed-form flat mode `φ = cos(ω(v−r))J₁(ωr)/r` is reproduced at rate
`2.003`.

**And a regular centre forbids a trapped surface.** The `vr` quadrature reads
`r^{n−1}e^{δ(r)}A(r) = (n−1)∫₀^r s^{n−2}e^{δ(s)}ds` — a positive integrand over a
positive interval — so `A > 0` strictly for `r > 0`, **identically**. Four
profile families driven to `min A = 5.63e-03` confirm it never crosses. So
**horizon formation is not observable in this gauge**, and the criterion has to
be posed as the loss of central regularity rather than as `A` changing sign. That
is a statement about the chart, not the physics: collapse still happens, and it
is why production characteristic codes use *outgoing* null cones or excise the
centre.

**A discrepancy found in passing, reported and not acted on.** The
Schrödinger-form potential for a minimally coupled massless scalar with
`ψ = r^{n/2}φ` is `A[(ℓ(ℓ+2) + 3/4)/r² + (9/4)r_h²/r⁴]`, while
`tangherlini.radial.V_tangherlini` carries `A[ℓ(ℓ+2)/r² + 3r_h²/r⁴]` — a
difference of exactly `3A²/(4r²)`, reproduced to `5.4e-16`. The flat limit
settles it: `ψ = r^{1/2}J_{ℓ+1}(ωr)` gives `V → ((ℓ+1)² − ¼)/r²`, matched to
`4.3e-16`. **Nothing was changed** — `V_tangherlini` is consumed by roughly fifty
probes and by several derived constants, so acting on it is a decision about the
repository's published numbers, not a side effect of a dynamics round.

**What this round did not earn.** The perturbation spectrum and the retarded
outer→inner transfer function are **not delivered**. Two horizon-penetrating
time-domain constructions — a Kerr–Schild slicing of the same chart and a
tortoise `(t,r*)` evolution with the derived potential — are both stable and both
*converged*, and they disagree: real parts within `0.3%` at `ℓ = 1`, damping
rates apart by `37%` (`1.01622 − 0.36231i` against `1.01876 − 0.26404i`). So no
quasinormal frequency is reported, and the transfer function is not built because
it is a ratio of the same two signals. **A converged number is not a correct
number.** *(Settled by PR #274 against published values: Matyjasek 2021 gives
`1.01601691 − 0.36232802i` at `ℓ = 1`, confirming the Kerr–Schild code to
`0.005%` and excluding the tortoise damping, which is `27.1%` off. #270's own
prime suspect — the Kerr–Schild inner cut — was the wrong code. See
`docs/ringdown_cross_validation.md`.)*

**Scope.** Classical, spherically symmetric, one massless scalar, second-order
accurate and stated as such. Horizon *persistence* is shown only on a seeded
background, where it is exact; a dynamically formed horizon is not evolved.

```bash
python -m experiments.closure_ledger.tangherlini_dynamics_probe

python scripts/geometrodynamics_v71_tangherlini_dynamics.py --still v71.png
```

Full write-up: `docs/tangherlini_dynamics.md`.

## The radial scalar operator, corrected (PR #271)

PR #270 found — while doing something else — that `tangherlini.radial.V_tangherlini`
was not the master potential of a minimally coupled massless scalar, and reported
it without changing anything. This round makes the correction and **prices** it.

**The result, first.** Correcting the operator leaves the radial spectrum and the
cross-`ℓ` structure nearly intact, but **removes the numerical support for the
claim that the canonical `R_OUTER = 1.26` geometry generates the locked lepton
pinhole `γ = 22.5`.** Eigenvalues move at `10⁻³`; the cross-`ℓ` operator is
unchanged to `3.6e-15`. What moves is the barrier sum — and the lepton chain is
far more sensitive to it than had been measured: `d ln m_μ / d ln γ = −17.5` at the lock (secant `−16.6` over `22.331…22.836`), so
a half-percent error in `γ` is a nine-percent error in the muon. Under the
legacy operator the canonical geometry nearly produced the lock (`22.453` at
`R = 1.26`, `0.21%` away, masses within `3.8%`); under the corrected operator
**no channel set at `R = 1.26` lands near `22.5`** — `22.331` or `22.836` — and
both damage the ladder at the `15–21%` level. The locked Hamiltonian never sees
`R_OUTER` or the channel set (`del l, n_points, rs, r_outer`), only `γ`, so
enforcing `γ = 22.5` makes alternative geometric roots **observationally
indistinguishable**. *`γ = 22.5` remains required by the locked model; its
claimed derivation from the canonical radial barrier geometry is reopened.*

For `ds² = −A dt² + A⁻¹dr² + r²dΩ_n²` with `ψ = r^{n/2}R`, the unique
first-derivative-free Schrödinger form carries

    V_scalar = A[ ℓ(ℓ+n−1)/r² + n(n−2)A/(4r²) + n A'/(2r) ]

verified symbolically at `n = 2 … 6`. The repository carried
`A[ℓ(ℓ+2)/r² + 3r_h²/r⁴]`, short by exactly `3A²/(4r²)`. The flat limit settles
which is which with no appeal to authority: `ψ = r^{1/2}J_{ℓ+1}(ωr)` gives
`V → ((ℓ+1)² − ¼)/r²`, matched to `2.2e-16` — and the legacy operator **fails**
that test. **A bug, not a convention.**

`V_tangherlini_legacy` is frozen for archived runs; `V_scalar_tangherlini` is the
corrected general-`n` operator; `V_tangherlini` now delegates to it.

**The eigenvalues barely move, and move less as `ℓ` rises** — `+0.1320%` at
`ℓ = 0` down to `+0.0192%` at `ℓ = 5`, overlaps above `0.999998`. An eigenvalue
averages the potential against a bound state, so an `ℓ`-independent shift matters
least where the centrifugal term already dominates.

**The barrier sums are not protected, and the `γ` story swaps:**

| channels | legacy | corrected | `R_OUTER` legacy → corrected |
|--|--|--|--|
| `ℓ = 1..5` | `22.00824` (`−2.19%`) | `22.33119` (**`−0.75%`**) | `1.28737 → 1.26788` |
| `ℓ = 0..5` | `22.45268` (`−0.21%`) | `22.83642` (**`+1.50%`**) | `1.26227 → 1.24614` |

The canonical README claim improves threefold with nothing tuned; the claim that
adding the `ℓ = 0` 5D channel closes the pinhole gap **breaks**, and the sum
closest to `22.5` swaps channel sets. **Withdrawn, not replaced.**

**Exactly invariant:** `ΔV` carries no `ℓ`, so the cross-`ℓ` operator
`V_{ℓ+2} − V_ℓ` is unchanged to `3.6e-15`. Its matrix elements still drift,
because the eigenfunctions do — structure invariant, numbers shifted. Hopf, Pin⁻,
the odd-`k` ladder and antipodal parity have no dependence on this operator and
are **not** re-run: proximity is not dependence.

**One narrow downstream re-derivation, run before merging.** Three geometries
through the *locked* lepton Hamiltonian with nothing retuned: **A** fix
`R_OUTER = 1.26`; **B** enforce `Σ[1..5] = 22.5`; **C** enforce `Σ[0..5] = 22.5`.
**B and C come out bit-identical** — `compute_knotted_lepton_spectrum` discards
`r_outer` outright, so the locked block sees the geometry *only* through the
scalar `γ`, and the channel-set choice leaves no trace in any observable.

> **`γ = 22.5` is the selector; `R_OUTER` is downstream of it.**

Fixing `R_OUTER` and letting `γ` float is what breaks the ladder: `+15.16%` and
`−20.52%` on `m_μ`, against the legacy geometry's `+3.78%`. So **the correction
weakens the "geometry supplies `γ`" story** even while improving the `1..5`
residual in isolation — because `d ln m_μ / d ln γ = −17.5` at the lock (secant `−16.6` over `22.331…22.836`), and a sub-percent
geometric residual is not a small residual in this chain. The channel-set
question is **not decidable by the lepton observables**.

**And the suite never protected any of it.** Flipping the operator broke exactly
**2 tests out of 1582**, both PR #270's own bookkeeping. The `γ` sums, the
`R_OUTER` fixed point and the `1.054` factor are not regression-locked anywhere;
they live in prose. A silent replacement would have sailed through CI.

```bash
python -m experiments.closure_ledger.scalar_operator_audit_probe
```

Full write-up: `docs/scalar_operator_audit.md`.

### The deferred re-derivation, carried out (PR #272)

#271 classified the downstream chains and re-derived none of them. Doing it for
the **quark residual sector** reverses the expectation: all three residuals
derived from the same eigensolver move **toward** their locked values —
`pinhole −1.09% → +0.36%` (sign change), `transport +0.88% → +0.70%`,
`resistance +0.49% → −0.02%`.

One barrier feeds both sectors and the correction moves it once, so the split
verdict is not about geometry — it is **elasticity**: `d ln m_μ/d ln γ = −17.5`
against `d ln m_s/d ln pinhole = +4.8`. The lepton's `−0.75%` residual is a
measured `15.2%` muon error; the quark's `+0.36%` is a measured `1.79%` strange
error.

> **A percentage agreement between a geometric quantity and a fitted knob means
> nothing until multiplied by the elasticity of what it feeds.**

Two things get *weaker* on inspection, under both operators. The derived triple
**never** reproduced the ladder (`3.44%` legacy, `3.78%` corrected, against the
fitted lock's `1.61%`) — and the ordering reverses, because the legacy triple's
larger individual errors partially cancel. And `N` still drifts by O(50) with
the residuals pinned, so `β` remains the model's last fit knob.

One thing gets stronger: read as demands on `R_OUTER`, the corrected operator has
the two sectors **straddle** `1.26` (`1.25645`, `1.26788`) where the legacy
operator put it outside their bracket entirely. Different evidence from the
single-sector fixed point #271 reopened, and weak — a `0.91%` window admits
anything inside it.

```bash
python -m experiments.closure_ledger.quark_residual_reaudit_probe
```

Full write-up: `docs/quark_residual_reaudit.md`.

### The fit manifold, not the residuals (PR #272, same round)

The residual round measured one knob at a time and guessed the gap between
individually-right and jointly-wrong residuals was a scalar relation between
`transport` and `resistance`. **The guess was wrong and so was the object.**
The right one is the response map `J_ia = ∂ln(m_i/m_d)/∂ln p_a` and its SVD.

**Three statements survive, none metric-dependent:**

1. **Four scored masses cannot identify the current parameterisation.**
   `rank J = 4` — capped by the observable count — against **8** first-order
   knobs; `JᵀJ` carries four exact zeros. `pinhole`, `transport`, `resistance`
   and `N` are **not separately constrained**; at most four combinations are.
   Every compensation seen since PR #76 is this.
2. **The positive-knob Jacobian is numerically full row rank**, converged to
   five digits across three decades of step size — a real derivative, not a
   difference artefact.
3. **Per-knob proximity to a fitted value does not determine the effect on the
   spectrum.** The three radial residuals do not compose linearly into the
   ladder.

**Does correcting the operator move toward the data?** Two different questions,
and the first draft of this round ran them together. As *candidate
displacements from the lock*, `cos(J·g, r)` is `+0.464` (legacy) and `−0.616`
(corrected). But the move the correction actually makes is
`Δg = g_corrected − g_legacy`, measured against the residual the legacy triple
leaves — and that is **`+0.873`**, toward it. The two objectives also disagree:
the L2 log-residual **improves** (`0.0548 → 0.0433`) while the repository's
max-relative-error score **worsens** (`3.19% → 3.80%`). Both are true; the
direction of "improvement" is objective-dependent.

**The `1.61%` floor is not structural, and removing it proves nothing.** A
displacement whose largest single knob moves `1.78%` reaches `0.0179%` on an
exact nonlinear re-run — but the rank deficiency guarantees some such
displacement exists.

Three nulls were separated into three different objects: `action_base` is an
**exact gauge** (`H(a) = H(0) + a·I`, killed by the zero-point subtraction
upstream of the anchor); `phase` is an **antiunitary** `Z₂` of the spectrum
(`H(−φ,p) = H(φ,p)*` for *arbitrary* `p`, so the masses are even in `φ` at
every mixing); `partition_mixing` is a **unitary-conjugation** `Z₂`
(`H(−p) = D H(p) D†`). The latter two are quadratic, visible in `q = x²`.

The four **nonzero** singular values span only `22.6×`, so there is no long
hierarchy among identifiable directions — but the rank deficiency is exact, so
the pathology is **structural non-identifiability**, not ill-conditioning. And
which knobs drift is itself structure: identifiable share runs from `1.0000`
(`uplift_asymmetry`) to `0.0003` (`eta_k3k5_minus`).

```bash
python -m experiments.closure_ledger.quark_response_jacobian_probe
```

Full write-up: `docs/quark_response_jacobian.md`.

### Is the CKM a prediction? (PR #273)

The flavor half of the same question, and the audit arc's terminal round. Build
two response maps over **one** parameter chart `x` — `J_M` for the mass ratios
and `J_F` for four *genuinely independent* flavor coordinates
`y_F = (θ₁₂, θ₂₃, θ₁₃, δ)` — take the mass-preserving tangent space
`N_M = ker J_M`, and form **`K = J_F N_M`**. Its rank counts the physically
independent CKM directions reachable without disturbing the masses. Rank is
chart-independent, so unlike a pseudoinverse it smuggles in no metric.

**`rank K = 4`** — the full dimension of the physical flavor space of a unitary
3×3 matrix. Stable over a 3×3 grid of step and cutoff, singular values spread
only `379×`.

**And on the decisive restricted question too.** v4 was built additively over a
*frozen* v3 lock, so the surplus test is whether the v4 calibration freedoms
**alone** span the CKM at fixed masses: `K_v4 = J_F[:,G]·ker(J_M[:,G])` with the
v3 knobs held fixed. It gives **`rank K_v4 = 4`** with `φ_h` also fixed, over
the 10 quantities selected in the re-lock — the three targeted `η`s, the
`η₃₅` **retune**, and the six diagonal shifts. Confirmed nonlinearly: scaling a
mass-preserving direction by `ε` and re-running the Hamiltonian gives clean
`O(ε²)` (ratios `4.00`).

> The mass-preserving parameter freedom spans everything the CKM can be.
> **Fitting it is a successful realisation, not a prediction** — and there are
> zero left-null vectors, so no first-order relation `wᵀδy_F = 0` exists to
> compare against experiment.

**The `φ_h` A/B test.** The library treats `φ_h = π/k₅` as derived and as the
source of CP structure. Holding it fixed leaves **`rank K = 4`** — the other
fitted matrix elements absorb arbitrary CKM data on their own. Its response **is** genuinely a `δ` direction — `0.99978` of its `J_F` column
lies along `δ`, and that share is chart-independent — and releasing it
multiplies the leading singular value by `4.8`, though **that ratio is
chart-dependent** and is kept only as a scoped diagnostic. Efficient, not
identifying. This sharpens PR #173, which found that
*adding* `φ_h` left the observable rank unchanged.

**The census, measured rather than counted.** `rank J_F` restricted to each
knob group: v4 targeted `η`s **3**, `eta_k3k5_minus` retune **1**,
`diag_shift_plus` **2**, `diag_shift_minus` **2**, `φ_h` **1** — and the nine v4
additions with `φ_h` fixed measure **4**, saturating the flavor space. The trace
direction of each diagonal triple is an **exact CKM gauge** (`|J_F·1| ≈ 2e-10`
against `|J_M·1| = 12.5`), which is why three symbols measure rank two; both
realised triples are traceless to `~1e-10`.

**The "+3 parameters for +5 independent observables, net +2" claim is refuted
on the ceiling alone:** a unitary 3×3 CKM has exactly four physical parameters,
so at most four of the nine quoted flavor-CP observables are independent.
Measured net surplus **≤ 0**.

This does not say the v4 numbers are wrong — the `≤ 1%` agreement across nine
observables is real. It says the agreement is not evidence *for* the
Hamiltonian, because the same Hamiltonian could have reproduced any *locally
neighbouring* CKM equally well at the same masses. **Scope:** local and first-order at the v4
lock; the excursions required are not small (`|δx| ≈ 50–80`).

```bash
python -m experiments.closure_ledger.flavor_identifiability_probe
```

Full write-up: `docs/flavor_identifiability.md`.

## Settling PR #270's ringdown cross-validation (PR #274)

PR #270 left one thing explicitly unearned: it had two horizon-penetrating
time-domain codes for a test scalar on a fixed `D = 5` Tangherlini background,
both stable, both converged, and they disagreed — real parts within `0.3%` at
`ℓ = 1`, damping rates apart by `37%` of the smaller value. It refused to quote a
frequency, which was right, and it named a prime suspect: the Kerr–Schild
operator's inner cut.

**The Kerr–Schild code was right. The tortoise code's damping was wrong. The
prime suspect was the wrong code.**

The decisive evidence is **external to this repository**: Matyjasek, *Phys. Rev.
D* **104**, 084066 (2021), [arXiv:2107.04815](https://arxiv.org/abs/2107.04815),
which computes these modes by continued fractions cross-checked against Hill
determinants, agreeing to 11 digits. Converting its scaled frequency
(`ω̃ = ω/T_H`, `T_H = 1/(2π)`) gives `ω = 1.01601691149 − 0.36232802385i` at
`ℓ = 1`, `r_h = 1`. All errors below are relative to it.

| source | `ω` at `ℓ = 1` | damping error |
|--|--|--|
| **published** (CF / Hill) | `1.01601691 − 0.36232802i` | — |
| #270 Kerr–Schild | `1.01622 − 0.36231i` | **`0.005%`** |
| **this round** (characteristic, `h = 0.025`) | `1.01612 − 0.36244i` | **`0.031%`** |
| **this round** (characteristic, `h = 0.05`) | `1.01618 − 0.36240i` | **`0.019%`** |
| #270 tortoise | `1.01876 − 0.26404i` | **`27.1%`** ← excluded |

**No `h → 0` value is quoted.** Both rows are raw values at stated step sizes;
the sequence is not monotone in its distance to the published value, so
Richardson extrapolation is not justified and none is performed.

**So this round is not merely a tie-breaker.** An independent
Gundlach–Price–Pullin characteristic evolution, written from scratch and sharing
no code with either #270 implementation, reproduces a published high-precision
spectrum: `0.018%` and `0.028%` in damping at `ℓ = 1` and `ℓ = 2`. That is a
considerably stronger check on PR #271's corrected radial operator and on the GPP
machinery than internal arbitration could be.

**Note the ordering.** #270's Kerr–Schild code is about **six times more
accurate** than this round's solver. The characteristic scheme was chosen not for
accuracy but because **it applies no spatial boundary condition at all** — the
domain of dependence is the null diamond, so the horizon and infinity are limits,
never boundaries, which is exactly the excision question #270 suspected. An
arbitrator that could fail the same way would have settled nothing. It arbitrated
correctly; it did not out-resolve.

**Naming the denominator.** "`X%` off" is ambiguous, and earlier drafts of this
round used both conventions in different places. The tortoise damping is
**`27.1%`** off in the conventional sense (divided by the published value) — the
number to quote — and equivalently the correct damping is **`37.3%` larger** than
the tortoise value. #270 measured the latter because it had two codes and no
reference. Both are now reported together, neither bare.

**What the external reference exposed about this solver.** The step-size study's
last successive difference in damping is `4.0e-5`, while the finest value's
actual distance to the published one is `1.07e-4` — **2.7× larger** — and
`h = 0.05` lands *closer* to the truth than `h = 0.025`. Precisely:
**self-convergence estimates the error component associated with the refinement
parameter, not the total error.**

**Where that component lives, measured rather than asserted.** Varying the
extraction knobs: the window dominates by orders of magnitude (`0.019%` at
`(60,140)`, `0.33%` at `(80,160)`, `61%` at `(90,180)` as the power-law tail
enters), the observer radius matters at the `1e-2` level, and `t_max` is
bit-irrelevant. Over reasonable choices the band is `0.019%`–`0.039%` against a
step-refinement difference of `0.011%` — **3.6× larger**. An earlier draft also
claimed nothing internal could reveal this; that scan is internal and uses no
external value, so the claim was too strong. What the published spectrum
uniquely supplies is the **anchor** — which point in the spread is right.

**A real discretization bug, and what it did not explain.** The GPP potential
was sampled at `r*_c − h/4` rather than at the diamond centre `r*_c = (j−i)h/2`,
contradicting the function's own docstring (the two half-steps in `u_c` and
`v_c` cancel). Fixed and locked by a test. **Measured effect: `~1e-6`** — three
orders of magnitude below the error floor, so a genuine bug that does *not*
explain the discrepancy. The tempting story was available and false.

Two `D = 5` identities make the problem checkable, and **both** were overstated
as exact in this round's first draft. The tortoise correction has the exact
closed form `r* − r = −artanh(1/r) = −1/r − 1/(3r³) − ⋯`, so `−1/r` is the
*leading asymptotic behaviour*. The physics is untouched — every term decays,
unlike 4D's growing `2M ln r` — and the test is now sharper than the prose was,
checking `r(r*−r) + 1` against the predicted `−1/(3r²)` rather than merely
requiring it to shrink. Likewise the potential is only *asymptotically* Bessel:
exactly, `V = L/r² + (9/4−L)/r⁴ − (9/4)/r⁶` with `L = (ℓ+1)² − ¼`, so
`√r H⁽¹⁾_{ℓ+1}(ωr)` is the **leading** outgoing solution, not the exact one at
finite `r`. It is the same flat-limit identity PR #271 used to settle which
radial operator was correct, reused here as an *asymptotic* boundary condition.

**Two honest negatives, reported as negatives.** Frequency-domain shooting
**reproduced** #270's non-convergence rather than fixing it — the root moves with
every knob, and the QNM boundary-value problem is exponentially ill-conditioned
in real `r`. That diagnosis is **contributing, not demonstrated-sole**: the outer
condition was truncated to pure Hankel at finite `R`, and since the exact
outgoing solution carries a further series, some drift is boundary truncation.
This round did not separate them. Sixth-order WKB by finite differences
**diverges** under refinement (`9.01 → 18.63 → 623.09`). The published
continued-fraction calculation is the frequency-domain reference both were
reaching for, so neither is worth forcing.

**What this round cannot do.** There is **no autopsy**. Neither #270 code was
landed in the tree, only their reported numbers, so this establishes *which*
number is right — not which line of the unlanded tortoise code did it. **Scope:**
test scalar on a fixed background, no backreaction, fundamental mode only. `ℓ = 0`
is `0.21%` off the published value, an order of magnitude looser than `ℓ = 1, 2`,
which independently vindicates having quoted it with a wider uncertainty.

**Next, and now done in PR #275.** The retarded transfer function, gated on
three checks before any physical reading: causal support, flux conservation
`|R_ℓ|² + |T_ℓ|² = 1`, and late-time ringdown consistent with the **external**
`1.01601691149 − 0.36232802385i` rather than this solver's own fitted number. All
three pass; see below. The kernel turned out **not** to be rigid.

```bash
python -m experiments.closure_ledger.ringdown_cross_validation_probe
```

Full write-up: `docs/ringdown_cross_validation.md`.

## The retarded outer→inner transfer kernel (PR #275)

PR #270 deferred the retarded transfer function because it is a ratio of two
signals it could not trust. PR #274 settled which signal was right, against a
published spectrum. This round builds the object.

A wave sent in from the far region reaches the horizon filtered. That filter is
the transmission amplitude `T_ℓ(ω)`; in time it is a convolution kernel,
`ψ_trans(v) = (K_ℓ ⋆ ψ_inc)(v)` with `v = t + r*`. Since `T → 1` at high
frequency, `K_ℓ(t) = δ(t) + K_ℓ^reg(t)` — an instantaneous part plus memory.

**The transfer is not rigid, and not marginally.**

| quantity | measured | meaning |
|--|--|--|
| `∫K_reg dt` | `−0.999996` | exact value **`−1`**, a sum rule, not a fit |
| `∫\|K_reg\| dt` | `2.03` | against the `δ`'s weight of `1` |
| `T` at lowest bin `ω = 0.00488` | `4.10e-07` | `T(0) = 0` exactly; this is the lowest **sampled** bin |

A rigid exchange kernel is `δ(t)`, possibly delayed: whatever enters leaves
undistorted and a static signal passes perfectly. The real geometry **blocks a
static signal completely**, and does so *entirely* through the memory term.
`∫K dt = T(0) = 0` forces `∫K_reg dt = −1` **exactly** — so the memory does not
modify the instantaneous term, it cancels it. In absolute mass it is about twice
the delta. Not a correction to rigid exchange; the same size as the thing it
would correct. **Scope:** a test scalar on a fixed background, per angular
channel. Whether any BAM exchange kernel is *meant* to approximate this object is
a modelling question this round does not settle.

**Why the frequency domain works here, having failed twice.** #270 and #274 could
not converge a quasinormal frequency by shooting in real `r`: for `Im ω < 0` the
outgoing solution grows like `e^{|Im ω|R}` and swamps the coefficient being
zeroed. That objection does not apply — here `ω` is **real**, both `e^{±iωr*}`
have unit modulus, and nothing dominates anything. This is a different, well-posed
problem, not a repair of the failed one. The evidence is unitarity, imposed
nowhere: **`|R|² + |T|² − 1` ≲ `6.3e-13`**.

**The outer boundary condition is not plane waves.** Matching to free `e^{±iωr*}`
at a finite edge assumes `ωr* ≫ ν`, and at the low-frequency end of a kernel grid
that is badly false — at `ω ≈ 0.005` the outer turning scale is `√L/ω ≈ 397` and
`V` at the edge (`1.7e-4`) still exceeds `ω²` (`2.4e-5`). That bin sets the DC end
of the transform and hence the numerical realisation of the `−1` sum rule, so it
is the worst place to be sloppy. Using the exact centrifugal solutions
`√x H^{(1,2)}_ν(x)` (normalised to `e^{±ix}`, Wronskian exactly `−2i`) makes the
low-`ω` spectrum **independent of the outer edge** — relative spread `5.6e-5`
across `r*_out = 150, 300, 600`, where plane waves drifted — and moves `T(ω→0)`
from `1.73e-06` to `4.10e-07`, four times closer to its exact zero.

**Three exact anchors, derived not recalled.** In `x = 1/r²` the potential is a
cubic, so the barrier peak solves a quadratic; at `ℓ = 1` the discriminant is a
perfect square and **`r² = 9/5`, `V_max = 100/81` exactly** — the only non-negative
integer `ℓ` that is rational, which is a **theorem**: with `m = ℓ+1` the
discriminant is `(16m⁴+28m²+73)/4`, and for `m ≥ 4` that numerator lies strictly
between `(4m²+3)²` and `(4m²+4)²`, leaving only `m = 1, 2, 3` → `117`, `441 = 21²`,
`1621`. It is also the mode #270's codes disagreed on. The peak radius climbs toward `r² = 2`, the photon sphere #274
pinned. Since `dr* = dr/f` cancels the `f` in `V`, **`∫V dr* = ℓ(ℓ+2) + 3/2`
exactly**; the truncated quadrature's deficit matches the predicted tail
`L/r*_out` in every row. Hence the kernel's high-frequency phase is closed-form,
`T_ℓ(ω) → exp(−i c_ℓ/ω)` with **`c₁ = 9/4` exactly** — which is what makes the
kernel computable, since `T − 1 ~ −ic/ω` decays too slowly to transform
numerically and knowing `c` lets it be removed analytically instead of windowed
away. The **exact** value is what gets subtracted: a fitted `c_fit ≠ c_exact`
would leave `−i(c_exact − c_fit)/ω`, still `1/ω`, silently defeating the
subtraction. The fit is kept as a *measurement against* the exact value and
agrees to `0.047%`, uniformly in the outer edge.

**Three gates, all measured.** Causal support `K(t < 0) = 0` to `~1e-6` away from
the front — bounding **acausal** transform artefacts, not the total error, since
a causal error can live entirely at `t > 0`; flux conservation to `6.3e-13`; and the kernel's own ringdown fitted
against the **external** published value — real part `0.062%`–`1.17%`, damping
`0.11%`–`3.80%` across nine settings, with the band reported rather than the best
row, per #274's lesson.

**An independent method reproduces it.** Convolving `K` with the incident profile
against #274's characteristic null-grid march — a different propagation
algorithm on the same operator, though both rest on the same `potential` and
tortoise definitions:
**`0.73%` peak, `0.13%` rms** at launch radius `r* = 400`. The residual tracks the
*exactly known* potential remaining beyond the launch point, `∫V ≈ L/r*`, halving
as the launch radius doubles (`2.73% → 1.40% → 0.73%`, ratios `1.94`, `1.93`) —
which is what identifies it as placement rather than a method disagreement. #274's
pulse launches at `r* = 6` where `V ≈ 0.1`: harmless for a quasinormal frequency,
fatal for a transmission ratio. *An earlier draft of this round reported `0.92%`
here; that was two errors partly cancelling, since the plane-wave outer condition
carried its own error in the opposite direction. The larger, converging number is
the honest one.*

**What the causality gate caught.** Two artefacts, both at exactly the amplitude
of the physics being sought, neither visible from `t > 0` alone: a missing DC cell
(right-endpoint `ω` sampling left `[0, dω]` uncovered, putting a constant `−1.9e-3`
under the whole kernel) and Gibbs ringing from the `1/ω` tail (a `1.6e-3` plateau
at large `|t|` — on *both* sides). The second would have been read as a late-time
tail. **An exactly-zero region is a free monitor for the artefacts that violate
it:** #274 needed a published spectrum to find its floor; here causality supplied
a monitor on the same run — but it bounds only the errors that break the known
value, not those that respect it, so the tail claim rests on positive-time
parameter variation instead (the spread across settings exceeds the values, and
the sign is not stable).

**A second correction this round made to itself.** An earlier draft measured the
high-frequency coefficient with `Re[iω(T−1)]` and read the resulting `0.047%`
shortfall as the `1/r⁴`,`1/r⁶` part of `V`. That estimator is biased —
`ω sin(c/ω) = c − c³/(6ω²)`, worth `−1.3e-3` over the sampled band, the whole of
the "deficit". The unbiased `−ω arg T` gives `+2.6e-4`, opposite in sign, and no
physical attribution is offered for it. The tell was in the data: the deficit was
independent of the outer edge, which a truncation effect would not be.

**Not delivered.** The **late-time power-law tail is not measured** — the ringdown
reaches the `~1e-6` noise floor by `t ≈ 40` and a tail would be orders of magnitude
below it. No exponent is quoted. That needs a method with dynamic range where this
one has none, not a refinement of this one.

```bash
python -m experiments.closure_ledger.transfer_kernel_probe
```

Full write-up: `docs/transfer_kernel.md`.

## Negative-coupling EGB closes too — the exterior decides it

*Pre-registered in `docs/negative_egb_prereg.md`, committed **before** the
module. Module `geometrodynamics/bulk/negative_egb.py`; probe
`negative_egb_probe.py` (7/7); tests `tests/test_negative_egb.py` (29).*

The Gauss–Bonnet round left one branch open: `α_GB ≤ −R²/4` *does* satisfy the
matter NEC along the throat. **The step it missed is that `α_GB` is a coupling
constant in the action**, so the same value acts in the exterior the throat is
glued into. The throat was analysed in isolation, and it should not have been.

**The exterior constrains `α_GB` the other way.** For `ℝ × S⁴_R`,
`R_kk = +3/R²` — *positive*, because the exterior holds ordinary matter rather
than flaring out — and `H_kk = 12/R⁴`, so

```
8πG₅T_kk^ext = 3(R² + 4α_GB)/R⁴  ≥ 0   ⟺   α_GB ≥ −R²/4
```

against the throat's `α_GB ≤ −R²/4`. **The same number, pointing opposite ways.**

**And that is not a coincidence.** Both regions share one bracket, since
`T_kk = R_kk(1 + 4αμ/f⁴)`: inside `R_kk < 0` so the NEC needs the bracket `≤ 0`;
outside `R_kk > 0` so it needs `≥ 0`. And `μ/f⁴ = 1/R²` on **both** sides of the
seam — the same Misner–Sharp continuity as P2 — and is `χ`-independent
throughout the exterior. So the bracket is continuous there and must be exactly
zero. The two bounds are two one-sided limits of one continuous function.

A 4001-point scan over `[−2, 2]` finds survivors of total width **`0.0e+00`**:
the admissible set is the single point `α_GB = −R²/4`. There is no open set of
couplings — a fundamental constant of the action would have to be tuned exactly
to the radius of the universe.

**The survivor forces a vacuum-form 5D exterior.** `H^i_j = 0` for **any**
ultrastatic product `−dt² + h₄`, because in `D = 5` the spatial block is the 4D
Gauss–Bonnet (Euler) tensor of `h₄` and Gauss–Bonnet is topological in `D = 4`.
An earlier draft credited this to maximal symmetry of the slice — the right
value for the wrong reason, and weaker than the truth: Gauss–Bonnet cannot touch
the pressure *anywhere* on this geometry, throat as well as exterior, so the
whole correction lands in `ρ`:

| `α_GB` | `8πG₅ρ` | `8πG₅p` | `ρ+p` | `w` |
|--|--|--|--|--|
| `0` (Einstein) | `+6.000` | `−3.000` | `+3.000` | `−0.500` |
| `−R²/4` (critical) | `+3.000` | `−3.000` | `0.000` | **`−1.000`** |
| `−1.5R²/4` | `+1.500` | `−3.000` | `−1.500` | `−2.000` |

**Three claims of a first draft are withdrawn** *(post-review)*. `w = −1`
describes the *total 5D bulk stress*, not the observed `S³` — which is its
equator, with a different stress tensor — and a homogeneous `−Λg_ab` can be
moved to the gravitational side, so "the universe must be empty" overreached.
"Measure zero, therefore refuted" also fails on its own: the relation reads
equally as the field equations selecting `R² = −4α_GB`, and gravity routinely
ties a vacuum curvature radius to a coupling. And at the critical point the
throat matter is **not** exotic at all: with `A = b²/f⁴` and `q = R²b²/f⁴ ≥ 1`,
`ρ = 3Aq`, `p_s = −3A`, `p_Ω = A`, so `ρ+p_s = 3A(q−1) ≥ 0` (saturated only at
the mouth) and `ρ ≥ |p_s|, |p_Ω|` — **NEC, WEC and DEC all hold**. Relocation
happens only strictly below critical.

**What actually closes the branch is the classical principal symbol.** This is a
classical PDE question and nothing else — BAM does not quantise the metric, and
its gravitational waves are classical metric waves. Write
`g_AB = g⁽⁰⁾_AB + h_AB`, linearise the classical equations `G_AB + α H_AB` about
this background with `h_AB` transverse-traceless, and read off the
highest-derivative operator — *derived* here, since the textbook
`1 + 2α(D−3)(D−4)K` is for a maximally symmetric spacetime and `ℝ × S⁴_R` is a
product:

```
P(ω, κ) = C_t ω² + C_s κ²      C_t = −½(1 + 4α_GB/R²)     C_s = +½
c² = 1/(1 + 4α_GB/R²)
```

verified across six couplings, two bulk radii and two polarisations. That `P` is
this quadratic form is **measured, not assumed**: directions off the coordinate
axes, including mixed time–space ones, reproduce `C_t d_t² + C_s|d_space|²` to
`2.7e-7`. `C_t` vanishes **exactly** at `α_GB = −R²/4` — the same value the NEC
pins — while `C_s` is entirely coupling-independent:

| `α_GB/α_crit` | `C_t` (`ω²`) | `C_s` (`κ²`) | `degₒ P` | hyperbolic | `c²` |
|--|--|--|--|--|--|
| `0` | `−0.5000000` | `+0.5000000` | `2` | yes | `1.00` |
| `0.5` | `−0.2500000` | `+0.5000000` | `2` | yes | `2.00` |
| `0.96` | `−0.0200005` | `+0.5000000` | `2` | yes | `25.0` |
| `1.0` | `−0.0000005` | `+0.5000000` | **`0`** | **no** | **`∞`** |

Two distinct failures, which an earlier draft ran together. On the open interval
`−R²/4 < α_GB < 0` the operator is **still hyperbolic**; what fails is `c² > 1`,
so the tensor characteristic cone lies *outside* the metric null cone — a
**causality** failure, not ill-posedness (characteristics parting company with
the metric cone is a general Lovelock feature, attributed not claimed). At the
critical coupling the `ω²` coefficient itself vanishes while `κ²` survives, so
`P` drops from degree 2 to degree 0 in `ω`: **the linearised system stops being
an evolution equation at the one coupling the NEC allows.** The lower-order term
stays finite at `−5.0`, so it is the principal part that degenerates, not the
whole equation.

**Untested here:** whether an admissible *source* realises the throat's full
anisotropic stress — this round determines the stress the metric requires, not
fields obeying their own equations that supply it; the scalar and vector
perturbation sectors; dilatonic `α(φ)L_GB`, where the scalar's own stress enters
and where the heterotic term actually lives; `f(R)`; and a *different* exterior,
since the constraint is derived for the round `S⁴_R` completion this programme
assumes.

```bash
python -m experiments.closure_ledger.negative_egb_probe   # 7/7
```

## Gauss–Bonnet: narrowed, not closed

*Pre-registered in `docs/gauss_bonnet_prereg.md`, committed **before** the
module. Module `geometrodynamics/bulk/gauss_bonnet.py`; probe
`gauss_bonnet_probe.py` (6/6); tests `tests/test_gauss_bonnet.py` (32).*

The source audit left five branches. **Gauss–Bonnet was the only one keeping
both a classical geometry and a traversable throat** — and in `D = 5` the
invariant is dynamical rather than topological, so it is the natural
higher-curvature term. It is a calculation, not a choice, so it went first.

**Raychaudhuri does not care about the gravitational action.** Flare-out still
forces `R_kk < 0` at the neck; only *which tensor supplies it* changes. With
`G_ab + α_GB H_ab = 8πG₅T_ab` and the `g_ab L_GB` term dropping under null
contraction:

```
R_kk + α_GB H_kk = 8πG₅ T_kk
```

The branch's hope was that `α_GB H_kk` supplies the negative part
geometrically. **It does the opposite.** For an arbitrary lapse and profile:

```
R_kk = −3(N f″ − N′f′)/(N f)          H_kk = 12(f′² − 1)(N f″ − N′f′)/(N f³)
```

and the lapse drops out at any neck for the same reason it did in P4 — `N′`
multiplies `f′`, and `f′(0) = 0` is what *makes* it a neck:

```
R_kk = −3f″/f₀ ,   H_kk = −12f″/f₀³ ,   H_kk/R_kk = 4/f₀²  >  0
```

**Gauss–Bonnet has the same sign as Einstein and deepens the violation.** More
generally `H_kk/R_kk = 4(1−f′²)/f² = 4μ/f⁴`, with `μ = f²(1−f′²)` the *same*
Misner–Sharp parameter P2 showed is continuous across the seam — so the
reinforcement holds along the whole throat, not just at the neck, wherever
`μ > 0`.

**So the matter NEC needs a *negative* coupling**, `α_GB ≤ −f₀²/4` at the neck
(`−0.001906728` at `R = 1, a = 0.3`). The heterotic value `α′/8 > 0` fails
**hardest**, deepening `8πG₅T_kk` from `−393.34` to `−786.69` — though that is
a *comparison*, not a closure argument, since the heterotic term is
dilaton-coupled and this round tests constant coupling only.

**A first draft claimed the branch was closed. It is not** — that claim is
withdrawn, and two corrections replace it.

*Withdrawn:* "at threshold `α H_kk/R_kk = −1`, so the expansion has broken down
and the whole Lovelock tower contributes." Both halves are wrong in `D = 5`.
The `k`-th Lovelock density antisymmetrises `2k` indices, so it vanishes for
`2k > D`: **cubic Lovelock is identically zero here** and the tower already
terminates at Gauss–Bonnet. And exact EGB is a *complete classical theory* with
second-order equations, not a truncation that can lose validity.

*What replaces it, and it is a stronger constraint:* the NEC must hold **along**
the throat, and the neck is its easiest point. Pointwise it demands
`α ≤ −f⁴/(4μ)`, and at the mouth `f_m⁴/(4b²) = R²/4` **exactly**, independent
of `a`:

| requirement | `α_GB` | `min T_kk` over the throat | NEC everywhere? |
|--|--|--|--|
| neck only, `−b²/4` | `−0.001906728` | `−98.33` | **no** |
| whole throat, `−R²/4` | `−0.250000000` | `−0.000000` | **yes** |

A global solution therefore needs `√\|α_GB\| ≥ R/2` — a Gauss–Bonnet length of
**half the radius of the closed universe**, not a short-distance scale, and
`131×` the neck-only requirement at `a = 0.3`.

**Validated where the answer is known.** In `D = 4` the Gauss–Bonnet term is
topological, so `H_ab` must vanish identically — and it does, for two general
**non-vacuum** `A(r)` metrics as well as for Schwarzschild, so the zero is not
an artefact of `R_ab = 0`. The closed forms are then reproduced by a Riemann
tensor built from numerical differentiation, sharing no algebra with them
(worst relative error `5.9e-4`, finite-difference limited).

**Five branches remain**, and this round refutes none — including
negative-coupling EGB itself, whose global existence and stability are
untouched: accept the Tangherlini horizon; a ghost; quantum stress;
reinterpretation. **Not tested here:** a *dilatonic* `α(φ)L_GB`, where the
scalar's own stress enters and known 5D solutions exist, and `f(R)`. The
Lovelock tower is **not** a separate premise in `D = 5` — it terminates at
Gauss–Bonnet.

```bash
python -m experiments.closure_ledger.gauss_bonnet_probe   # 6/6
```

## No existing BAM field can keep the throat open — a negative result

*Pre-registered in `docs/source_audit_prereg.md`, committed **before** the
module. Module `geometrodynamics/bulk/source_audit.py`; probe
`source_audit_probe.py` (5/5); tests `tests/test_source_audit.py` (24).*

**The requirement is a flare-out theorem, not an artefact of `N = 1`.** The
radial null congruence has a three-dimensional screen in `D = 5`, so
`θ = 3f′/f`, and Raychaudhuri gives (residual `1.1e-13`, `σ = 0` by symmetry):

```
θ(0) = 0 ,   dθ/dλ|₀ = +3/b²   ⟹   8πG₅T_kk = R_kk = −3/b²
```

recovering P4 with no reference to `p_s`, to `N = 1`, or to reflection
symmetry. **`smooth radial flare-out + Einstein gravity ⟹ T_kk < 0`.**

**This is a known theorem, and saying so is the point.** It is the 5D
specialisation of the Morris–Thorne flare-out requirement in the local
Hochberg–Visser form. Recovering it *validates the finite-mouth construction* —
and the audit found the repository has essentially one external anchor for 324
claims, so a second is worth more than a misattributed discovery.

**The verdict: every existing candidate gives `T_kk ≥ 0`.** Each built from its
actual stress tensor, not from prose:

| | candidate | `T_kk` | why |
|--|--|--|--|
| C1 | minimal scalar `ψ` | `(k·∇ψ)² ≥ 0` | every `g_ab` term drops |
| C2 | **complex GL throat-order `q`** | `κ\|k·∇q\|² ≥ 0` | the field introduced to *represent* the throat cannot pay for it |
| C3 | GL potential, incl. symmetry-breaking | **exactly 0** | pure `g_ab`; `V < 0` is irrelevant to the NEC |
| C4 | Maxwell / KK | `\|F_{ab}k^b\|² ≥ 0` | `V·k = 0`, so `V` is spacelike or null |
| C5 | cosmological constant | `0` | `T_ab ∝ g_ab` |
| C6 | perfect fluid | `(ρ+p)(u·k)² ≥ 0` | conditional on the NEC |
| C7 | classical 5D GWs | `R_kk = 0` | vacuum; Isaacson energy positive |
| C8 | wrap sign / identification | none | `hopf/spinor.py` is holonomy **transport**, with no stress tensor |
| C9 | projected bulk Weyl (#167/#168) | none **in 5D** | there `T⁽⁵⁾_ab = 0`; the projection is an effective *4D brane* source |
| C10 | conformally improved scalar | `∝ (1−2ξ)(dq/dλ)²` | the only sign not fixed a priori |

**C10 was the only real loophole, and it closes in every dimension.** At the
`q = 0` defect core the prefactor `1−8πG₅ξq²` is exactly `1` and
`d²(q²)/dλ² = 2(dq/dλ)²`, so the sign is `sign(1−2ξ)`. A flip needs `ξ > 1/2`,
while conformal coupling gives

```
1 − 2ξ_c = D/(2(D−1))  =  2/3, 5/8, 3/5  in D = 4, 5, 6  —  never ≤ 0
```

**The dynamic escape fails too.** With `T_kk ≥ 0` every term on the right of
Raychaudhuri is non-positive, so `θ` cannot turn from negative to positive. 15
integrations over non-negative `R_kk` profiles and shear produce **zero**
turning points, and every ray focuses within its analytic caustic bound
`λ ≤ 3/|θ₀|` — the vacuum cases hitting it to 0.3%. So **any** smooth two-way
traversable BAM throat in classical Einstein gravity needs null-convergence
violation somewhere; a numerical-relativity round hunting a vacuum dynamic
rescue would be hunting something the null equations forbid.

*A methodological note kept in the module:* a first draft integrated to a fixed
`λ ≤ 6` and reported that not every ray focused. That was the **window**, not
the theorem — at `θ₀ = −0.05` the vacuum caustic sits at `λ = 60`. The
no-turning-point result never depended on it; the focusing sub-claim did.

**Five branches remain, and the audit refutes none of them** — each is a
*premise* of the theorem, not a consequence: accept the Tangherlini horizon and
drop MTY traversability; add a ghost (and its instability); leave Einstein
gravity (in `D = 5` the natural term is Gauss–Bonnet, exactly where the premise
fails); invoke quantum/Casimir stress (so the geometry is no longer classical);
or reinterpret exchange so it needs no traversable throat.

```bash
python -m experiments.closure_ledger.source_audit_probe   # 5/5
```

## The finite-mouth handle: one assumption, everything else forced

*Pre-registered in `docs/finite_mouth_prereg.md` and committed **before** the
module existed — the first application of the audit's recommendation that a
probe must be able to fail. Module `geometrodynamics/bulk/finite_mouth.py`;
probe `finite_mouth_probe.py` (6/6); tests `tests/test_finite_mouth.py` (29).*

**Three inputs, not one** *(corrected after review)*. A first draft said "one
assumption, everything else forced", which hid two: (1) the closed `S³` is the
totally geodesic equator of a round `S⁴_R` bulk; (2) the handle is **scalar-flat
on a time-symmetric slice**, `⁴R = 0` — which does *not* follow from (1), since
matching supplies only two boundary conditions and constrains no interior; and
(3) the mouth angle `a`, a free dimensionless shape parameter.

**Given all three, the rest is forced.** Excise two geodesic four-balls of angular radius
`a < π/2` and join their `S³` boundaries. Demanding `⁴R = 0` on the
time-symmetric slice gives `ff″ = 1−f′²`, hence `f = √(s²+b²)`. Darmois matching
(`f_m = R sin a`, `f′₊ = cos a`) is then two conditions on two constants:

```
b = R sin²a ,   S = R sin a cos a ,   L = 2S = R sin 2a
```

**There is no tube area, neck radius or throat length left to choose** — which
is precisely the freedom that carried the answer through PR #263–#265. Holding
the areal radius correct and moving `b` by 5% leaves a slope error of `4.7e-3`:
no second matching pair exists.

**One spatial geometry, two lapses.** `ds² + (s²+b²)dΩ₃²` is *also* a
time-symmetric slice of 5D Schwarzschild–Tangherlini with `F = 1 − b²/r²`,
`r² = s²+b²`. So the repository's two throat pictures were never different
spatial geometries:

| branch | `N(0)` | stress | character |
|--|--|--|--|
| Tangherlini `N = \|s\|/√(s²+b²)` | `0` | vacuum | horizon, non-traversable |
| ultrastatic `N = 1` | `1` | anisotropic, NEC-violating | traversable |

**But that is a statement about the spatial profile only** *(corrected after
review)*. A first draft said "the whole physical fork is the number `N(0)`".
Only the ultrastatic branch is shown to join the ultrastatic `S⁴` exterior
shell-free; the Tangherlini lapse has `N(S) = cos a ≠ 1` and
`K^t_t = −tan(a)/R ≠ 0` at the seam against `0` outside — a genuine Israel
layer — so it does **not** Darmois-match the same exterior and would need its
own. What the two branches share is the spatial geometry, not one matched
spacetime with an interchangeable lapse.

**The neck price is unavoidable, and stronger than proposed.** `ρ ≡ 0` for
*any* lapse (Gauss–Codazzi with `⁴R = 0`), and the lapse enters `p_s` only
through `3f′N′/(fN)` — where `f′(0) = 0` is what *makes* `s = 0` a neck. So

```
8πG₅(ρ + p_s)|₀ = −3/b² = −3/(R² sin⁴a)
```

for **every** smooth lapse with `N(0) > 0`, needing no reflection symmetry.
Seven hostile lapses — asymmetric `1+0.7s`, oscillating `2+cos 9s`,
exponential `e^{4s}`, nearly-null `0.05+8s²` — all return the identical value.
*Smooth and traversable ⟹ radial NEC violation at the neck*; the only escape is
`N(0) = 0`, the Tangherlini horizon.

**The seam is shell-free.** `[h_ab] = [K_ab] = 0` to `1e-15`, computed from the
two sides separately, so `S_ab = 0`. The normal pressure agrees exactly at
`−3/(8πG₅R²)`, as Gauss–Codazzi requires when no shell is present. The geometry
is `C¹` and not `C²`: `f″` jumps, a finite *step* in bulk stress, not a delta
function. And the Misner–Sharp parameter `μ = f²(1−f′²)` is `b²` inside and
`R²sin⁴χ` outside — continuous at `χ = a` — the 5D lift of #265's
Hawking-mass matching.

**The observable is a DtN operator, not an S-matrix.** There is no infinity, so
`T_ℓ(ω)` against Jost phases at `s = ±∞` is not physical — and its constant
phase is exactly what dissolved #276's closure verdict. The finite-mouth map
`Y_ℓ(ω): (φ_A,φ_B) → (q_A,q_B)` at the two actual `S³` surfaces has an absolute
reference. Its static limit is closed-form: with `X = arcosh(1/sin a)`,
`k = ℓ+1`, `F = R sin a`,

```
Y_ℓ(0) = 2π²F² [[ k coth 2kX − cos a , −k csch 2kX ], [ −k csch 2kX , … ]]
```

reproduced to `1e-5` by an independent tridiagonal BVP solve that never uses
the `sinh`/`cosh` reduction, converging at second order (ratios `4.0`) at every
`ℓ ≤ 8`. The monopole gives `G = π²R²sin⁴a/cos a = 2π²/I₃` with
`I₃ = 2cos a/(R²sin⁴a)`, and **row sums vanish exactly**: no static monopole
shunt. Closure then becomes `det[Y^ext + 𝒰†Y^th𝒰] = 0` — a finite-boundary
determinant, not an asymptotic phase test, so a change of basis conjugates the
operator instead of shifting a free constant.

*A solver note worth keeping:* a shooting basis was tried first and rejected —
its two solutions span `e^{±kx}` over rapidity `2kX ≈ 23` at `ℓ = 5`, so
imposing the far boundary costs ten digits and **the error grew under
refinement**, which is how it was caught.

**Still open, and it is the real question.** The finite ANEC cost is
`−(3/R)[cot a + (π/2−a)csc²a]`, diverging as `−3π/(2Ra²)`: the point-mouth
limit is singularly expensive. *What classical BAM degree of freedom, if any,
supplies the stress that keeps `N(0) > 0`?* If none, the geometry collapses onto
the Tangherlini branch and the MTY transaction mechanism is unavailable. The
discrete identification is deliberately untouched — `Φ_spatial`, `(−1)^ℓ`,
`η_orientation`, `η_wrap`, `U_spin` remain five separate objects.

```bash
python -m experiments.closure_ledger.finite_mouth_probe   # 6/6
```

## The finite mouth does not select the gluing — but its mouth supplies the Pin⁻ transport class

*Pre-registered in `docs/finite_mouth_topology_prereg.md` (`d9d85bc`) and,
after review, `docs/mouth_pin_holonomy_prereg.md` (`7f46fff`), each
committed before the code it constrains. Module
`geometrodynamics/bulk/mouth_topology.py`; probe
`finite_mouth_topology_probe.py` (7/7); tests `tests/test_mouth_topology.py`,
`tests/test_mouth_spin_frame.py`.
Derivation: `docs/finite_mouth_bundle_transport.md`.*

**Verdict: `FINITE_MOUTH_ADMITS_BUT_DOES_NOT_SELECT_THE_BAM_LIFT`**, and
after review the "admits" half is stronger than the first draft said.

* **The seam gluing is free.** Darmois matching is `O(4)`-invariant, so the
  loop monodromy `m ∈ O(4)` is a choice. `det(−I₄) = +1`: the antipodally
  glued two-mouth handle is **orientable** in the bulk; the antipode twists
  the brane `S²`-handle and the brane's normal bundle, `(det m₃, ε) = (−,−)`.
* **The non-orientable object is the quotient.** With `P_B = −P_A` (a choice
  PR #277 never made) the unique free involution is `ι(s,Ω) = (−s,−Ω)`, and
  `M/ι = RP⁴ # RP⁴` (Pin⁺ only), brane slice `RP³ # RP³`, brane neck `RP²`
  (Pin⁻ only). A first draft called the two Pin types a mismatch. **They are
  not**: the neck's normal bundle is `λ ⊕ λ`, and the ambient Pin⁺ induces
  the intrinsic Pin⁻ through it, `w(TM|_N) = (1+a+a²)(1+a²) = 1+a`.
* **PR #129's antipodal condition is the `η = +1` scalar sector of `ι`,**
  `ψ_ℓ(−s) = η(−1)^ℓ ψ_ℓ(s)`, obtained at the finite ultrastatic neck with
  no horizon and no limit; the half-tube admittance is the `(1, ±1)` sector
  of the PR #277 oracle, reproduced by an independent second-order solve to
  `5e-7`. It depends on three choices: `P_B = −P_A`, quotient over cover, `η`.
* **The mouth's induced Pin⁻ holonomy has square `−1`, and it is the
  component `J` lives in.** The deck generator of the neck `RP²` acts on the
  frame `(∂_s, n, t₁, t₂)` as `diag(−1,−1,+1,−1)` (transport computed by
  ODE, then `dι`): both normals reverse. Its Pin⁺ lift `±e_s e_n e_{t₂}` has
  `H̃² = −1`, the square root of the spin holonomy `−1` of the `2π` tangent
  rotation around the neck's great circle (angle unwrapped to `2π` to
  `2.6e-11`); Pin⁻ would give `+1` and is excluded. In the intrinsic module
  `Cl⁻(2) ≅ H` the holonomy is left multiplication by a unit quaternion of
  the `(i, j)` plane — the fibre-reversing component of `Pin(2) ⊂ SU(2)` that
  contains `σ = L_{−j}` — up to a `Spin(2) = U(1)` conjugation and a sign.
  **`J² = −1` is geometric; `−j` and the sign are not selected** (outcome B).
* **`J = iσ_y K` is the spin lift of the rotation `σ = L_{−j}`,** `(−j, 1) ∈ Spin(4)`,
  not a lift of `ι` or of `−I₄`. Its `K` is a statement about complex
  structure: antilinear for the Hopf `L_i` (or for the mouth's `Spin(2)`
  generator `L_k`), linear for `R_i`. If the Hopf fibre phase is identified
  with the mouth's tangent-plane rotation, the antilinearity is canonical;
  that identification is unproved. A first draft said "not a lift of any
  gluing map"; that was wrong.

* **The Hopf bundle is the spin-frame bundle of the brane mouth, and the
  sign pairs** (`docs/mouth_spin_frame_prereg.md`, `6bc4306`; module
  `bulk/mouth_spin_frame.py`). `q ↦ (q⁻¹iq, q⁻¹jq, q⁻¹kq)` is
  `Spin(3) → SO(3) = F_SO(S²)`: the bulk mouth `S³`, with the brane normal as
  identity, **is** `P_Spin` of the brane mouth `S²`, and the repository's
  Hopf fibre `q ↦ e^{iφ}q` rotates the tangent frame by `2φ` — the
  Levi-Civita form is `−2A` (residual `1.7e-9`), `c₁ = 1` against `e = 2`.
  So the Hopf phase is the mouth's `Spin(2)`, not an assumed `U(1)`, and the
  `U(1)` direction of the holonomy is gauge (one `Spin(2)`-conjugacy class,
  the units `u ⊥ i`, each covering the antipode with `L_u² = −1`). What
  remains is the sign: the two Pin⁻ structures of `RP²`, `ABK = 1` and `7`.
  With `Ω₂^{Pin⁻} = Z₈`, two mouth necks bound a Pin⁻ worldvolume **only in
  opposite sectors**, and a single neck cannot bound at all: the sign is a
  conserved pair label, not `wrap_parity = +1` by fiat. Verdict
  `HOPF_IS_MOUTH_SPIN_BUNDLE_AND_PAIRING_FIXES_OPPOSITE_PIN_SECTORS`,
  conditional on the antipodal quotient construction and on modelling pair
  creation as a Pin⁻ bordism of the mouths.

`embedding/transport.py`'s claim that `σ` is "the unique orientation-reversing
Hopf-preserving isometry" is withdrawn in the module itself. The defensible
statement about `J` is now: the finite non-orientable mouth forces the Pin⁻
order-four transport class, the antilinearity is canonical because the Hopf
fibre is the mouth's `Spin(2)`, and the two signs are conjugate sectors
produced in opposite pairs. Still chosen: `P_B = −P_A`, quotient over cover,
`η`, the time extension, the bordism modelling of creation.

```bash
python -m experiments.closure_ledger.finite_mouth_topology_probe   # 7/7
```

## The Born rule does not follow from the mouth's classical measure

*Pre-registered in `docs/classical_born_prereg.md` (`7ff6e41`), committed before
the module. Module `geometrodynamics/bulk/mouth_measurement.py`; probe
`classical_born_probe.py`; tests `tests/test_mouth_measurement.py`. Write-up:
`docs/classical_born_rule.md`.*

**Verdict: `CURRENT_BAM_PREPARATION_AND_DETECTOR_DYNAMICS_DO_NOT_DERIVE_BORN`**
(the pre-registered label `BORN_REQUIRES_AN_IMPORTED_MEASURE_OR_DETECTOR_LAW`
was narrowed after review, since it read as a no-go against every classical
detector, which was not established). With the classical state the
spin-frame rounds supply — Bloch direction fixed by the preparation, fibre
phase given the natural invariant (Haar) measure, whose status as gauge or
physical the repository has not decided — a deterministic
detector's outcome frequency is the arc measure of its `+1` basin, a free
function constrained only by reversal `f(π−θ) = 1 − f(θ)`. Born, a straight
line and a step all pass; symmetry plus Haar select nothing. Every coupling
in the repository then fails: a linear torque/gradient functional of the
frame gives an `arccos` family with plateaus (best miss `0.109`); the
classical Malus intensities are phase-independent and give a step (the
intensity fraction *is* `cos²(θ/2)`, which is Theorem 1: intensity is not
probability); spinor-plus-frame harmonics miss by `≥ 0.5`; the repository's
own winding Stern–Gerlach is a step, and its measurement round feeds it an
explicitly *Born* throat ensemble. The one classical route that reaches
Born exactly, `sign(a·(x + κy))` with `y` Haar on `S²` (Archimedes:
`a·y` uniform on `[−1,1]`), needs a measure a prepared mouth does not have
and a weight tuned to `κ = 1` (`κ = 0.9, 1.1` miss by `0.05`). That is
Bell 1964 / Kochen–Specker 1967: deterministic hidden outcome, probabilities
from ignorance — typology C. It is an open route, not a closed one: an
identical unprepared detector mouth would give `y` Haar by isotropy, and a
symmetric polarisation coupling could give `κ = 1`; even then it would be a
classical completion of one spin and would not touch Bell. Single-system
Born and Bell have separated: the next target is whether the BAM global
boundary problem, solved with both analyzer settings as boundary data,
yields `ρ(λ|a,b) ≠ ρ(λ)`. Composition and CHSH are deferred.

```bash
python -m experiments.closure_ledger.classical_born_probe   # 10/10
```

## Sharp closure of a closed history: measurement dependence at the source, no signalling, not Born

*Pre-registered in `docs/closure_measurement_dependence_prereg.md` (`1b0144e`),
committed before the module. Module `geometrodynamics/bulk/closure_measurement.py`;
probe `closure_measurement_probe.py`; tests `tests/test_closure_measurement.py`.
Write-up: `docs/closure_measurement_dependence.md`.*

**Verdict: `CLOSURE_INDUCES_SETTING_DEPENDENT_SOURCE_MEASURE_NO_SIGNALLING_NOT_BORN`.**
Take the **phase-closure component** of the repository's closed-history axiom
(phase closure `≡ 0` or `π` around every loop — not the full axiom, whose
stationarity condition is implemented nowhere), under a **chosen
geodesic-realignment ansatz**, with no amplitude, no Gaussian and no width:
the created pair's frame direction `x ∈ S²` with Haar prior (**its
physicality is a choice**), the loop `source → A → B → source` of geodesic
legs through the outcome directions `s_A a`, `s_B b`, and the spin-frame
geometric phase, half the solid angle `Ω = 2 atan2(x·(u×v), 1 + x·u + u·v + v·x)`.
Closure is `x` on the great circle through both settings; Haar conditioned
on the **phase** is the coarea measure with respect to `θ`, density
`|D|/(2|u×v|)`, the `ε → 0` limit of the closure window the code applies. The
conditioning *variable* is a **chosen** input, not a consequence of the zero
set: an `|N| < ε` window has the same support and gives the uniform measure and
`E = 0`. It is justified by the closure axiom being stated on phase
(`history/closure.py:11`), and that justification is not a derivation. The
equal prior over the four outcome sectors is likewise a **chosen** counting
measure. Then: the source ensemble depends on both
settings; marginals are `1/2` to `1e-12` — **detector** no-signalling, with
operational no-signalling to the past *not* established, since `ρ(x|a,b)`
depends on the future settings; the correlation is
the closed form `E(γ) = [c²(π−γ) − s²γ]/[2 sin γ + c²(π−γ) + s²γ]`, giving
`S = 2.1423` at the standard angles (also the maximum) — a Bell violation
by measurement dependence, computed rather than inserted — and it is **not**
`cos γ`. Controls: a loop that does not link both detectors does nothing;
local detectors on the same source give `S = 0.94`; the repository's own
Gaussian closure weight (`history/closure.py`, `σ = 0.6`, times an imported
`|amplitude|²`) moves `E(1)` from `0.398` to `0.170`.

```bash
python -m experiments.closure_ledger.closure_measurement_probe   # 14/14
```

## The fork: positive count or holonomy-weighted sum over the closure branches

*Pre-registered in `docs/closure_current_prereg.md` (`f954e3d`). Module
`geometrodynamics/bulk/closure_current.py`; probe `closure_current_probe.py`;
tests `tests/test_closure_current.py`. Write-up: `docs/closure_current.md`.*

**Verdict: `FORK_UNRESOLVED_BY_CURRENT_STRUCTURES`.** On the closure set
`e^{iΩ/2} = sgn D`, so the "signed" density of the previous round is the
coarea density times the holonomy of the `0`/`π` closure branch — not an
inserted quasi-probability. Two things are now derived: the **reduction** of the chosen
`source → A → J → B → source` itinerary to the geodesic triangle
`x → u → −v → x` (the two throat transports contribute only `J² = −1`, so the
closure holonomy is `−sgn D(x,u,−v)`; the itinerary and the geodesic
realignment at the detectors remain model choices), and the fact that the
holonomy-weighted current of that derived loop gives the quantum joint law
`P(s_A,s_B) = (1 − s_A s_B cos γ)/4`, `E = −cos γ`, `S = 2√2` with no
projectors, from `∫_Γ x dσ = 0` — computed on the derived loop itself, not
inferred from the triplet by a sign substitution. What is **not** derived is
threefold: the branch aggregation (positive count `S_max = 2.1423` or
oriented sum `2√2`), the relative sector coefficients (the equal prior moves
the correlation on *both* branches; the quantum law appears only at `r = 1`),
and the readout (why frequencies would be linear in the integrated current
rather than quadratic in it). The Pin
structure supplies the branch holonomy as a *label* on each closed history,
not as a weight; the repository's fourth closure condition is *extremal
action*, which is implemented nowhere, and the phase-stationarity proxy is
analytically **disjoint** from sharp closure (`∇Ω|_{N=0} = 2(u×v)/D` never
vanishes), so no variational principle available here can choose; the equal
sector prior is a chosen counting measure. The oriented branch is not a
negative-probability theory: `∫_Γ D_s dσ = 2π(1+u·v) ≥ 0`, so the
cancellation is internal, as in classical wave interference. By the pre-registered rule the oriented sum may not be
adopted because it gives `2√2`. **The quantization gap is now located: not the spin structure, not the
reduction, not Bell — but three inputs the repository does not supply, namely
branch aggregation, the sector coefficients, and the current-to-frequency
readout.**

```bash
python -m experiments.closure_ledger.closure_current_probe   # 9/9
```

## Is there a classical action that selects the branch? No — and the source becomes readable

*Pre-registered in `docs/history_action_prereg.md` (`a33a901`). Module
`geometrodynamics/bulk/history_action.py`; probe `history_action_probe.py`;
tests `tests/test_history_action.py`. Write-up: `docs/history_action.md`.*

**Five independent verdicts; the pre-registered headline is not printed.**
This round inherits the Hopf/spin-frame strand only — nothing in it depends on
the antipodal scalar BC, on `η`, or on quotient-versus-double-cover, since the
throat transports enter the reduced loop as the global `J² = −1` that cancels.

The candidate is the holonomy trace of the round-6 SU(2) holonomy,
`S_H = −½ Tr G = −cos(Ω/2) = −D/√(D²+N²)`. It does everything one could hope:
the derived closure set is exactly its **Morse–Bott critical manifold**, with
index `0` on `θ = 0` and `1` on `θ = π`, and its transverse stationary-phase
magnitude `|D|/|u×v|` **is** the positive coarea density of round 5, with
nothing tuned. It is still not an action.
**A — `HOLONOMY_TRACE_IS_A_STATIONARY_FUNCTIONAL_NOT_A_DERIVED_ACTION`.**
Closure holonomies at a common basepoint lie in the `U(1)` generated by `x`, so
`θ` composes additively (`3.3e-16`): `e^{iθ}` is a genuine holonomy and carries
the branch sign `sgn D`, but `∇θ = (u×v)/D ≠ 0`, so `θ` has **no critical
points at all** — off the closure set as well as on it, since a regular
critical point would need `x_p = −sec(γ/2)`, outside the sphere. `S_H` has the
critical set but is **not additive** (defect `1.805`), so `e^{iκS_H}` is not
the holonomy of any connection and `κ` is a free normalisation. *Scoped:* what
this closes is the class of real class functions of the holonomy alone — not
classical actions in general, which may carry `∫p dq − H dt`, detector terms or
boundary terms. Morse–Bott stationary phase gives
`A_π/A_0 = (M_π/M_0)e^{2iκ}e^{∓iπ/2}`, and the component masses are the
positive coarea masses of the two arcs, generically unequal
(`M_0 = 11.6708`, `M_π = 0.1695`). They satisfy, to residual `0.0`,
`(M_0 ∓ M_π)|u×v| = ∫_Γ D dσ` and `∫_Γ |D| dσ` — so **stationary phase
reproduces both candidate aggregations exactly and leaves only their relative
phase open**. Two qualifications: this holds for `a = 1`, i.e. conditional on
round 5's inherited Haar measure (a non-constant in-plane amplitude moves both
masses — `1 + 0.5 x·u` takes the oriented sum from `9.6780` to `12.0975`), and
it is stationary phase over the two-parameter family of geodesic triangles, not
BAM's full history space. The punctures where `S_H` is singular carry no mass:
the excised disc is `O(ε²)`, `sin γ · ε²/|u×v|` two-sided, so the coefficients
are genuine rather than formal. That phase is real only when `4κ/π` is an odd integer
(convention-independent), alternates with `κ` mod `π`, and at `κ = 1` gives
**neither** branch. Control: every `F(cos θ)` with `F' ≠ 0` shares the same
critical set, so critical-set agreement is not evidence of selection.
**B — `NO_IDENTIFIED_SYMMETRY_FORCES_EQUAL_SECTOR_MEASURE`.** Orthogonality
forces `a·b = ε_Aε_B(a·b)`, so at non-orthogonal settings the **base-isometry**
group has order 4 and two sector orbits `{++,−−}`, `{+−,−+}`. `r = 1` is forced
*only* at `γ = π/2`, which is not a CHSH angle; fibre symmetries cannot help,
the weights being fibre-blind. The other identified discrete operations —
detector-label exchange, history reversal (`D` is symmetric in `u,w`), the Pin
deck — all preserve `s_A s_B` to `0.0`. That is an enumeration over the
operations the model has, **not** a classification of every discrete symmetry,
hence *no identified symmetry* rather than *no symmetry*.
**C — `NO_BAM_DETECTOR_COUPLING_CURRENTLY_DEFINES_THE_READOUT`.** Measured
under `φ ↦ cφ`, all five null stresses of `source_audit.py` and the conserved
mouth current `Im(q*Aq)` have degree exactly `2.000000`; none is linear —
six audited quantities, not every observable in the repository, and the
perfect-fluid row scales `u·k` rather than a field amplitude. Those are stress
tensors and a conserved flux, not detector models, and
degree-2 homogeneity names no law: squaring the integral gives
`E = −2cos γ/(1+cos²γ)`, `S_max = 8√2/3 = 3.7712`, while squaring locally and
integrating gives — from the exact `⟨D_s²⟩ = (1+c_s)(2+c_s)` —
`E = −3cos γ/(2+cos²γ)`, `S_max = 12√2/5 = 3.3941`. Both keep marginals at
`1/2`; both exceed Tsirelson; **they disagree**. The surviving finding, in its
narrow form: all six audited stress and flux quantities are degree-2
homogeneous and none supplies the linear history-current readout the oriented
branch needs.
**D — `HISTORY_ACTION_INDEPENDENTLY_POSTULATED`.** `closed_orbit_action` is a
genuine one-form integral (independently integrated legs `0.9924 + 0.7358`,
additive to `2.0e-8`); the angular term of any such construction is `∮A = θ`,
which is nowhere stationary, so `−cos θ` must be appended for its critical set.
*Scoped:* a statement about the repository's existing radial action, not a
general no-go.
**E — `SETTING_INFORMATION_IS_PRESENT_AT_SOURCE_READOUT_DYNAMICS_OPEN`.** The
conditioned density is *exactly* antipodally even (`3.4e-20`), so every integrable
**odd mean vanishes** — `E[x·m|a,b] = 0`. The tested nondegenerate projections
have `P(x·m>0)=1/2`, but their full readout laws can differ through their variance.
The earlier claim that odd observables were blind was too broad; see the
[source-readout correction](source_readout.md). *Some*
even functions separate the ensembles (`E[(x·m)²]` spread `0.00609`,
`E[|x·m|]` spread `0.0103`), though not
all — constants and `x·x` are even and blind. For non-coplanar settings the
supports are mutually singular (total variation `1.0`). Three things are **not**
shown and are not claimed: that BAM's couplings are even *in `x`* (degree in
`φ` is not parity in `x`, and no map between them exists); that the synthetic
observables used are quantities BAM can measure; or that any could be read
without altering the global two-boundary solution. A prescribed final pointer
value would add a boundary condition; an output record need not. The
follow-up constructs an ideal classical pointer preserving both source
endpoints, but does not supply the informative frame-to-field map. So this is a **causality hazard, not a
demonstrated channel**: `ρ(x|a,b)` carries future-setting information an ideal
faithful readout would reveal. Detector no-signalling stands; operational
no-signalling to the past is unproved either way, and closing it needs a
dynamical non-readability theorem or a reformulation in which `x` is not
operational — which collides with round 5.

**Net: the round removes none of the three underived inputs, and adds `κ` as a
parameter of the route it closed, plus a first-class causality hazard.** The geometry supplies the branch
holonomy as a label and the coarea masses as magnitudes — from two provably
different functionals — and nothing yet makes either a probability. The
probability layer is not one clever action away.

```bash
python -m experiments.closure_ledger.history_action_probe   # 24/24
```

## The conditioning variable is a choice, not a consequence of the closure set

*Pre-registered in `docs/conditioning_variable_prereg.md` (`39be3e3`). Module
`geometrodynamics/bulk/conditioning_variable.py`; probe
`conditioning_variable_probe.py`; tests `tests/test_conditioning_variable.py`.
Write-up: `docs/conditioning_variable.md`.*

**Verdict: `CONDITIONING_VARIABLE_IS_A_CHOSEN_INPUT_JUSTIFIED_BY_THE_PHASE_AXIOM`.**
A correction round, prompted by an external audit of `92a915b`. It changes the
recorded *status* of the input rounds 5–7 all rest on, and changes **no number**
they produced (worst movement `3.2e-11`).

The repository said "Haar conditioned on `N = 0` is the coarea measure, density
`|D|/(2|u×v|)`" and ledgered it **derived**. But `window_monte_carlo` conditions
on `|Ω mod 2π| < ε` — the **phase** — and coarea density is
`1/|∇(conditioning variable)|`. On `Γ`, `|∇N| = |a×b| = sin γ` is **constant**,
so an `N`-window gives the *uniform* arclength measure; `|∇θ| = |q|/|D|`, so a
phase window gives **`|D|`**. Same support, two limits: conditioning on a
measure-zero set is not determined by the set (Borel–Kolmogorov).

Worse for the `N`-window: `u×w = −s_A s_B (a×b)`, so `|N|` is **identical in all
four outcome sectors** — it selects the same `x` in each. Measured at `γ = 1`,
`ε = 0.01`: all four counts `5956`, equal rather than approximately equal,
giving `E = 0` exactly at every `ε`, against the phase window's
`0.397, 0.400, 0.398, 0.395, 0.399 → 0.3984966504`.

The repository's choice is nevertheless right, for a reason it had not recorded:
`history/closure.py:11` states the third closure condition as *"Phase closure:
total phase around every loop ≡ 0 or π (mod 2π)"* — an axiom **on phase**, of
which a phase tolerance is the natural regularisation, while `N = 0` is a
derived description of the same locus. The pre-registration forbade preferring
the phase window because it gives the interesting answer, so the module reads
that line out of the source rather than quoting it. Justified is not derived,
and the ledger now separates `conditioning variable = phase [chosen]` from
`coarea density given that variable [derived: 1/|∇θ|]`.

Two narrowings from the same audit: **`κ`** is a parameter of the holonomy-trace
route round 7 closed, not a fourth universal underived input; and
**`born_rule_equivariance.md`'s reason (iii)** — that `v = J/ρ` is the *unique*
velocity field closing continuity — is withdrawn, since `∇·K = 0` makes
`v' = (J+K)/ρ` equally valid (`|∇·K|/|∇·J| = 5e-16`), and `∫K d³x = 0` for
compactly supported `∇×A` means a mean-velocity check cannot exclude it either.

```bash
python -m experiments.closure_ledger.conditioning_variable_probe   # 10/10
```

## Counting suffices: positivity does not obstruct the quantum correlation

*Pre-registered in `docs/positive_counting_prereg.md` (`a987342`). Module
`geometrodynamics/bulk/positive_counting.py`; probe `positive_counting_probe.py`;
tests `tests/test_positive_counting.py`. Write-up: `docs/positive_counting.md`.*

Opened to test whether the repeated near-misses (`2.1423`, `3.3941`, `3.7712`)
were a structural obstruction. **They are not.** On the closure circle
`D(x) = t + √(2t) cos ψ` with `ψ` uniform and `t = 1 + u·w`, so — since
`t_like = 1 − cos γ` and `t_unlike = 1 + cos γ` sum to `2` — every positive
counting model `W_s = ∫_Γ Φ(D_s) dσ` collapses to one function of one variable,
and `E = −cos γ` is equivalent to `G(t) = W(t)/t` being **even about `t = 1`**.

**Q1 — `sup CHSH = 4`.** A nonnegative bump at `v = 1+√2` makes `W` vanish below
`t = 1`, giving the algebraic maximum at the standard angles. Positivity bounds
nothing. (The step `E = −sgn(cos γ)` is a zero-width limit: at width `0.2` and
`cos γ = 0.1` the bump straddles both sectors and `E = −0.56133`. The standard
angles, where the claim is made, are exact.)

**Q2 — the quantum law is attained by a nonnegative weight.** Expanding
`Φ = Σaₙ Dⁿ`, `Gₙ(u)` has degree `n−1` with leading coefficient `1`; the single
degree-3 condition `a₂ + 5a₃ = 0` gives

```
Φ(D) = D²(1 − D/5),   G(u) = 1.2 − 0.2u²,   E = −cos γ to 1e-16,   CHSH = 2√2.
```

Nonnegativity is immediate: `D² ≥ 0` and `1 − D/5 ≥ 1/5` on `D ≤ 4`. The
closed form `W(t) = (2π/5)·t·(5 + 2t − t²)` has a second factor manifestly
invariant under `t ↦ 2−t`, which *proves* `E = −cos γ` rather than checking it
angle by angle. Degree 3 is minimal, and no polynomial solution is globally
nonnegative (the top degree is forced odd).

**What this withdraws.** Round 5's conclusion that *"the distance to quantum
mechanics is exactly the distance from `|D|` to `D`"* is wrong. The quantum
correlation needs no signed cancellation, no closure holonomy and no oriented
current — it needs a particular counting function. Round 7's result that the
holonomy and the coarea magnitude come from different functionals stands, but is
no longer the barrier.

**It does not close the causality gate.** The cubic's sector-summed weight is
`Σ_s Φ(D_s) = (8/5)[3 − (a·b)(a·x)(b·x)]`, *constant* on the circle for
orthogonal settings — yet the two closure circles lie in different planes, so
#284's odd readout still has variances `0.1` and `0.4`. Reproducing the singlet
correlation and closing the source-readout hazard are independent requirements.

Everything now rests on one question: **what selects `Φ`?** #283's equilibrium
selects `|·|`, hence `2.1423`. Nothing in the geometry, positivity, marginals or
no-signalling distinguishes it from `D²(1 − D/5)`.

```bash
python -m experiments.closure_ledger.positive_counting_probe   # 9/9
```

## Classical frame equilibrium supplies a conditional closure measure

The remaining measure question has a concrete conditional answer:
**a round rotor in canonical equilibrium with frame-restoring energy
`V = K ||Ad_G - I||²_F / 16 = K sin²θ / 2` approaches the positive
phase-coarea law.** Integrating the momenta supplies sphere area; Gaussian
integration normal to closure supplies `|D|/|u×w|`. The two geodesic
punctures carry no limiting mass. With equal sector priors and the singlet
partner sign, standard-angle `CHSH = 2.1422831632`.

The closure circle alone does not force that measure. The classical
countermodel `V = K N²/2` has the same regular zero set but uniform
arclength and `E = 0` at every temperature. For a residual `F` and physical
stiffness `a`, replacing `F` by `gF` preserves the measure when `a` changes
to `a/g²`; keeping `a` fixed changes the physical response. This supplies
a conditional physical realization of the phase-window prescription
clarified by PR #282.

The choice is **relocated into a coupling to holonomy rather than N**.
Round kinetics plus canonical equilibrium imply the inherited Haar position
prior, but are stronger sufficient premises than that prior alone. Neither
Liouville volume nor the equilibrium calculation proves equilibration.

This is a new specified Hamiltonian and preparation, **not a derived BAM
detector coupling**. Equal sector priors, equilibration, local apparatus
implementation, composition, event readout, and source-readout causality
remain open. The result does not derive the Born rule or exhaust classical
alternatives. See [the derivation and dependency ledger](closure_equilibrium.md)
and [the preregistration](closure_equilibrium_prereg.md) (local commit
`76ed50e`, frozen before implementation; uploaded to GitHub afterwards).

```bash
python -m experiments.closure_ledger.closure_equilibrium_probe   # 19/19
python -m pytest -q tests/test_closure_equilibrium.py             # 49 tests
```

## Source readability: parity does not protect the full record

The [preregistered source-readout follow-up](source_readout.md) corrects
round 7's odd-observable claim. With fixed `a=e_z`, future choices `b=e_x,e_y`
and the same readout `F=(x_x+2x_y)/sqrt(5)`, both means vanish and both signs
are balanced, but the variances are exactly **0.1 and 0.4**. With Gaussian
resolution `0.15`, the same event `|Y|>0.6` has probabilities **0.05286 and
0.51361**. The distinction survives finite temperature.

This does not make every odd projection informative for these settings:
`F=x_z` has the same complete distribution for both future choices, with
sharp variance `1/2`. The post-review controls verify this symmetry at finite
temperature too. Parity alone gives no general unreadability guarantee;
sign tests are not the only possible blind records.

An explicit canonical pointer retains its reciprocal force. At ideal initial
`P=0`, a finite pulse reads the repository's conservative scalar source
oscillator while preserving its periodic source endpoints to `2.3e-13`.
Finite `P` recoils. **The oscillator is not the informative spin-frame
variable:** no map or operational BAM channel has been constructed. This
rules out an obstruction based only on two source boundary conditions **at
ideal zero pointer momentum**. Momentum spread generically restores recoil,
with impulse RMS momentum change linear in that spread. A finite-spread
follow-up must solve for the instrument-modified ensemble as well as the
record. The complete apparatus, preparation and intervention problem remains open.

The field audit supplies a **conditional** parent for #283's frame energy:
extend the scalar tube to an unconstrained matrix field with endpoints
`I,Ad_G`; minimizing its gradient energy gives
`A||Ad_G-I||²_F/(2L)`, or `K=8A/L`. The extra transported channels and their
holonomy matching are not in the audited spherical/monopole implementations.
Bi-invariance does not uniquely select that exact potential. A cross-round
sweep of 24 angle/sector cases agrees, including
`M_0+M_pi = M(cos(1)) = 11.8403181` to numerical integration accuracy.

The public freeze is `d258bb1`; implementation was reconstructed after a
session reset and rerun with the earlier outcomes known. This differs from
#283's original local-only freeze. Full derivations, assumption budget,
provenance and evidence are in [source_readout.md](source_readout.md).

```bash
python -m experiments.closure_ledger.source_readout_probe   # 46/46
python -m pytest -q tests/test_source_readout.py             # 23 tests
```

## Finite pointer spread preserves the conditional record distinction

The [pointer-spread experiment](pointer_spread.md) follows the source-readout
review with a finite pulse, Gaussian source and pointer momenta, and reciprocal
source force. It computes closure weights using the actual source trajectory
and its parallel transport. The early record is taken at `t=1`, before the
future closure at `t=2`; no later pointer output is used for selection.

At source and pointer momentum widths both **0.1**, the same event `|Y|>0.6`
has probabilities approximately **0.158 and 0.458** for the two future choices.
The contrast **0.300** survives nonzero momentum recoil RMS **0.0816**. The
primary law preserves the actual Gaussian pointer momentum marginal for both
settings. A separate joint-conditioning control reports how its posterior
pointer distribution changes. Reusing the old source posterior would overstate
the contrast (`0.326` at width `0.1`, and `0.160` versus `0.024` at width `0.5`).

The [public preregistration](pointer_spread_prereg.md), commit `baf856d`,
preceded implementation and all spread calculations. All four primary numerical
scrambles exceed the frozen contrast threshold `0.1`; all **25/25** probe
criteria pass, including independent Hamilton-equation integration, work
balance, stationary-model agreement, symmetry and resolution controls.

This removes the exact-`P=0` objection **within this classical rotor extension**.
Local access to the informative frame, the coupling, positive history weights
and physical preparation/intervention law remain assumptions. No actual BAM
source-field map, operational retrocausal channel or Born-rule derivation is
supplied. The result identifies what a field-level realization would have to
exclude or make unreadable.

```bash
python -m experiments.closure_ledger.pointer_spread_probe   # 25/25
python -m pytest -q tests/test_pointer_spread.py             # 14 tests
```

## The existing TT field does not close on a free triangle rotor

The [preregistered TT field test](tt_triangle_rotor.md) attempts the
missing field-to-rotor reduction using the repository's homogeneous ESU
tensor mode. An independent ADM derivation gives the quadratic field action
and its normalization. The uniaxial family `beta=A(nn^T-I/3)` embeds a
director with `n ~ -n`, and its restricted action has a round angular metric
with inertia `2CA^2`, where `C=Vol(S3)/kappa`.

**The full field equations do not preserve the rotating family.** Two
omitted biaxial components have free residual norm
`sqrt(2)|A||n_dot|^2`. Unconstrained tensor evolution leaves the cone with
distance `|A||n_dot|^2 t^2/sqrt(2)` at small times. The relative departure
persists as the field amplitude is reduced, so it cannot be dropped as a
higher-order field correction while keeping director motion. A stationary
director with oscillating amplitude is the invariant control.

Post-review, the departure is solved exactly over a full period: the tensor
is biaxial between isolated returns to the cone at `omega t=k pi`. Its
nearest uniaxial fit switches between perpendicular axes at equal-distance
ties; a continuously tracked eigenline can advance monotonically. This
obstructs the uniaxial rotor reduction, not eigenframe rotation in general.

A manufactured drive at the frozen speed supplies radial and normal stress.
At the restricted system's own circular-orbit speed `omega/sqrt(3)`, the
radial force vanishes while the two omitted normal equations still fail.
The continued eigenline winds exactly `pi` per field period even with
nonzero initial amplitude velocity. That fixes its mean rate while leaving
initial orientation and rotational charge variable.
This scopes the obstruction to the free uniaxial reduction; it does not rule
out every source or BAM field. The existing matter coupling is quadrupolar,
but no triangle-holonomy energy, canonical preparation, selected `Phi` or
operational source readout follows from the failed reduction.

The public freeze `0eb684b` preceded implementation. **42 tests, all 22
frozen checks and seven post-review checks pass**, including independent field integration, normal-equation
projection, global distance minimization, ADM/Cartan agreement, conserved
quantities and the driven control. Passing the obstruction checks is not a
successful rotor reduction.
The amplitude-scaling and STF kinetic identities are explicitly labelled
as such; a new general-trace ADM control detects omission of the `-K^2` term.

```bash
python -m experiments.closure_ledger.tt_triangle_rotor_probe   # 22 frozen + 7 post-review
python -m pytest -q tests/test_tt_triangle_rotor.py             # 42 tests
```

## Independent composition selects no counting function (round 10)

The [preregistered joint-closure test](joint_closure.md) asks what data a
joint history of two independently prepared triangles actually retains. The
joint closure locus is `Gamma_1 x Gamma_2`, the two differentials occupy
orthogonal tangent blocks, and the coarea Jacobian is
`|q_1||q_2| / |D_1 D_2|`, so the reference density is
`|D_1 D_2| / (|q_1||q_2|)` — a function of the **absolute product** alone.

**That sufficiency does not transfer to any other weight.** At `t_1 = t_2 = 1`,
`(1,2)` and `(sqrt2,sqrt2)` have the same signed product, and `(1/4,1)` and
`(-1/4,1)` the same absolute product; the reference density agrees to `1e-15`
on both pairs while the factorwise cubic `Phi(D) = D^2(1 - D/5)` separates them
by `0.1373` and `0.005`. Sufficiency of the reference measure is not a
sufficiency theorem for a family of weights.

**No inherited module supplies a joint weight rule for two disconnected
preparations.**
`history/closure.py` sums all phases into a single number, which on a union is
the rank-one condition `theta_1 + theta_2 in pi Z`: two sub-loops at `+pi/2`
and `-pi/2` are each maximally far from closure yet their union is accepted. At
that module's default `sigma = 0.6` the worst attainable mismatch still scores
`0.0325 > 0.01`, so the phase gate cannot reject any history on phase alone.
`history_action.py`'s composition theorem *is* available on the closure locus —
`theta_i in pi Z` makes the reduced holonomies central, so they commute exactly
(`3.0e-31`, and `2 sin(e_1) sin(e_2)` inside finite windows). Centrality does
not propagate to a rank-one joint condition, though: the differential of the
composed holonomy at a closed configuration is
`c_1 c_2 (x_1 d theta_1 + x_2 d theta_2)`, of **rank two** for non-parallel
axes (singular values `0.5, 0.5` in the reviewed configuration), so it
reproduces the two independent conditions and opposite phases do not cancel.
The rank-one defect belongs to the explicit scalar sum alone. What the holonomy
route gives is a joint *closure condition*, not a joint *weight*, and it
assumes a common quaternion frame that is not derived. The transaction modules
presuppose a throat connection.

Verdicts: `INDEPENDENT_PHASE_PRODUCT_VERIFIED`, `PRODUCT_STATISTIC_SUFFICIENT`
for the reference rule through the absolute product,
`JOINT_WEIGHT_RULE_UNSPECIFIED` for any further rule, and
`NO_SELECTION_FROM_INDEPENDENCE`. Review corrections N23-N29 (excision cutoff, off-closure
sampling, a withdrawn rank-one claim, disconnected and narrow window gaps,
verdict schema, a mislabelled control) are recorded in
[the write-up](joint_closure.md#review-corrections); none changes the
conclusion. The freeze's conditional P3 obstruction is
**not** invoked — none of its hypotheses is established here. Absence of a rule
in the five inspected modules is a repository gap, not a theorem about every
BAM completion. The inherited phase conditioning remains **chosen**.

The public freeze `b78157a` preceded implementation. **49 tests and all 17
required probe checks pass**, alongside five structural regressions that the
product construction guarantees and that are recorded as oracles rather than
evidence: product marginals, three-factor associativity, joint window
factorization, the vanishing Gram off-diagonal and copy exchange.

```bash
python -m experiments.closure_ledger.joint_closure_probe   # 17 required checks
python -m pytest -q tests/test_joint_closure.py             # 49 tests
```

## Constraint solvability does not derive the antipodal condition (round 11)

The linearized Hamiltonian constraint on the round `S^3` has a genuine
four-dimensional `l=1` kernel, so it is solvable only when `int rho x^A dV=0`.
Antipodal parity purity guarantees that — which raised the question of whether
general relativity *derives* the identification BAM imposes (audit item F6).

**It does not.** The obstruction is bilinear across the parity sectors and is
carried entirely by the degree-1 triple overlap `int Y_n Y_n' Y_1 dV`, which is
nonzero only for **adjacent** degrees `|n-n'|=1`. Measured over every pair to
degree 6: minimum adjacent norm `3.464102`, maximum non-adjacent `1.39e-14`.
So any degree set with no adjacent pair is equally solvable, including
mixed-parity ones — `{1,4}`, `{2,5}`, `{3,6}` give `|P^A| <= 2.9e-14` over 600
samples each, against `5.08`, `6.93`, `9.03` for `{1,2}`, `{2,3}`, `{3,4}`.
Parity is sufficient, strictly stronger than necessary.

The eigenspaces are **not** maximal even within an adjacent truncation. Two
narrower results hold — no nonzero evading subspace of `V_{n+1}` against all of
`V_n`, and no nonzero evading graph of a map defined on all of `V_n` — but both
families miss subspaces with smaller projections, and those evade:
`span{x_0, x_1 x_2}` in `V_1 + V_2` is mixed parity, adjacent, and has an
identically vanishing dipole. Nor is the momentum sector a parity condition:
the six `SO(4)` Killing charges are diagonal in degree, while the four gradient
conformal charges follow the adjacency rule and pair field against momentum, so
field in `V_2` with momentum in `V_3` gives zero Killing charge and zero
Hamiltonian dipole yet a gradient charge of `0.267`.

The public freeze `495f1f1` preceded implementation and recorded the negative
expectation in advance so it could not be softened. **61 tests and all 11
required probe checks pass.** Six implementation corrections are recorded in
the write-up: [C1](parity_solvability.md#implementation-correction), a
factor of two caught by the frozen cross-check, and
[C2-C6](parity_solvability.md#review-corrections) from review — a stale
factor of two, a verdict that could not fail on a *missing* check, the
withdrawn "fails only globally" claim, a momentum audit covering three of ten
charges, and archived verification narrower than the freeze demanded.

```bash
python -m experiments.closure_ledger.parity_solvability_probe   # 11 required checks
python -m pytest -q tests/test_parity_solvability.py             # 61 tests
```

## The Klein time attachment: complementary quadratures, a twist-dependent resonance (round 12)

*Pre-registered in `docs/klein_time_attachment_prereg.md` (`bb6ff2c`),
committed before the module; corrected after review of `5b79975`. Module
`geometrodynamics/bulk/klein_time.py`; probe `klein_time_probe.py`; tests
`tests/test_klein_time.py`. Write-up:
[klein_time_attachment.md](klein_time_attachment.md).*

`docs/finite_mouth_bundle_transport.md` records that PR #129's antipodal map
reverses time orientation (PT-type), that a P-type alternative does not, and
that "for the static problem the two agree". This round solves the dynamic
problem for a classical real conformal scalar on `R x S^3`, zonal sector,
where the leapfrog lattice at unit Courant number is exact. They do not agree.

**Two results stand; one frozen interpretation is withdrawn.**

* **Complementary quadratures.** The P-type quotient keeps half the modes
  with both quadratures: a symplectic subspace (dimension 24, Wronskian rank
  24). The PT-type quotient keeps *every* mode with *one* quadrature: a
  **Lagrangian** subspace (dimension 23 of 46, Wronskian zero to `7e-15`),
  for every cap position and both twists. The untwisted and twisted sectors
  are conjugate to each other. Both quotients carry the same data on their
  own spatial section; the PT quotient lacks a bracket, not data.
* **A twist-dependent resonance.** Two caps a time `tau` apart compose to a
  closed history, and mode `k` survives only if `2 k tau` is `0`
  (untwisted) or `pi` (twisted) mod `2 pi`, the form
  `history/closure.py:11` postulates. At `tau = pi/2` the split is exactly
  even against odd harmonics, the `Z_2` rule of `odd_k_closure_lemma.md`,
  with the choice relocated into the twist. A time-orientable closed time of
  the same period selects the same harmonics with both quadratures, so the
  resonance belongs to temporal closure and the caps contribute the halving.
* **Withdrawn: "a generic closed history has no free field".** That was a
  property of the `N = 24` cutoff. At the frozen `tau = 7 pi/48` the
  continuum mode `sin(48 chi) sin(48 t)` satisfies both caps, and every
  rational spacing `p/q` admits the mode `k = q`. Irrational spacing is a
  small-divisor problem and is open. The verdict is now
  `UNIQUE_SOURCED_SOLUTION_IN_THE_FROZEN_TRUNCATION`.
* **Withdrawn: the Wheeler-Feynman attribution.** A unique, reciprocal,
  time-symmetric response already exists on orientable closed time with no
  cap constraint. The attachment only halves the homogeneous space, the
  admissible sources (81 of 161) and the solvability conditions (11 of 22).
* **Narrowed: the complex structure.** `T j = -j T` holds, but `j` maps no
  admissible field of a fixed twist to another. The two sectors together
  reconstruct the cover's complex mode space; neither carries one, and
  their physical combination is unjustified. Friedman and Higuchi's
  obstruction to global states on such spacetimes is a problem to solve.

**What it is not.** No `hbar`, no Born rule, no `Phi`, and no pairing
between the sectors. The harmonic index is not shown to be the lepton depth,
and the mode phase is not the frame holonomy of rounds 5-10. The quotient is
global and its caps and twist are placed by hand. Whether a localized,
responding mouth pair keeps the complementary-quadrature structure, and
whether its response pairs the sectors, is the question for
`docs/conjugate_boundary_pairing_protocol.md`.

```bash
python -m experiments.closure_ledger.klein_time_probe   # 28/28
python -m pytest -q tests/test_klein_time.py             # 80 tests
```

## A localized, responding Klein handle: the pairing is the charge (round 13)

*Pre-registered in `docs/klein_handle_response_prereg.md` (`5d15963`),
committed before the module. Module
`geometrodynamics/bulk/klein_handle_response.py`; probe
`klein_handle_response_probe.py`; tests `tests/test_klein_handle_response.py`.
Write-up: [klein_handle_response.md](klein_handle_response.md).*

Round 12's surviving result was for a global quotient of a linear field.
This round takes a lattice ring with one handle whose seam reverses time,
gives each tube a waist coordinate solved from the same Hamiltonian as the
field (effective oscillator support, the protocol's `q|psi|^2` coupling),
and asks whether the structure survives and whether the response pairs the
two sectors. It is not Stage 1 of the boundary-pairing protocol.

**All eight frozen predictions hold, 32/32 checks at two network sizes.**
Most are consequences of one reversing symmetry; the numerics confirm the
derivation, they are not independent evidence.

* **The structure survives, exactly.** Admissible nonlinear histories obey
  `z(t) = D z(-t)` to `7e-16` at every amplitude, including a supplementary
  run with the tube barrier more than halved, and form a Lagrangian
  submanifold. The two sectors are time-even solutions on the ordinary
  handle and time-odd solutions on the handle with one sign-twisted edge.
* **Locally nothing is halved.** One sheet's Cauchy data are free. What
  changes is conservation: the sheet Wronskian is symmetric in time but not
  constant. Symplectic flux crosses the seam.
* **The waist response supplies no pairing.** With the mouths moving, a
  purely real admissible field stays real, exactly.
* **A pairing exists only for a charged field on a seam that reverses both
  time and fibre.** Either reversal alone makes the total charge vanish
  identically. With both, the real and imaginary parts are the two sectors
  and the conserved charge is their Wronskian pairing; the variable coupled
  to it is the electric potential.

**What it is not.** The pairing is indefinite, signature `(32, 32)`, and
multiplication by `i` preserves no admissible field: not a norm, not a
complex structure, no probability. The potential is prescribed, so no
*response* is shown to supply the pairing. The repository records both a
time-reversing map (PR #129) and a fibre-reversing transport (PR #279), but
no matching map to this field exists, so which seam BAM has is
`NOT_ESTABLISHED`.

```bash
python -m experiments.closure_ledger.klein_handle_response_probe   # 32/32
python -m pytest -q tests/test_klein_handle_response.py             # 26 tests
```

## A responding electric field on the Klein handle: the sheet pairing is an electric flux (round 14)

*Pre-registered in `docs/klein_handle_electric_prereg.md` (`4ab8bcd`),
committed before the module; corrected after review of `562af71`. Module
`geometrodynamics/bulk/klein_handle_electric.py`; probe
`klein_handle_electric_probe.py`; tests `tests/test_klein_handle_electric.py`.
Write-up: [klein_handle_electric.md](klein_handle_electric.md).*

Round 13 located the pairing between the two quadrature sectors in the
charge, coupled to an electric potential that was prescribed. This round
makes the electric field dynamical: lattice scalar electrodynamics on the
handle network, with link potentials, electric fields, the charged field and
the mouths solved from one Hamiltonian. On a graph the gauge field's free
content is one mode per cycle; flux around the handle loop is Wheeler's
charge without charge.

**The seven frozen predictions hold; three conclusions drawn from them were
too strong and are corrected.** 45/45 checks at two sizes.

* **The sheet pairing is the flux through the seam**, by Gauss's law. Every
  quantity in that identity is gauge invariant. This is the result that
  stands.
* **Two inputs can drive it.** Flux trapped around the handle loop, with a
  real field; or a matter current, with no charge, no field and no flux.
  In the second the handle-loop flux stays zero throughout while the sheet
  charge grows at second order in amplitude. Both are charge-conjugation-odd
  initial data, and conjugation reverses the result exactly.
* **The structure survives in the Gauss-reduced space.** On the constraint
  surface the deck-fixed tangent space has dimension 84 (134), of which 16
  (26) are gauge directions; the remaining 68 (108) are exactly half the
  reduced space.
* **Trapped flux is admissible in exactly the two seam types where round 13
  found a charge.**

**Withdrawn after review.** That the pairing "becomes active only through
trapped flux": false, trapped flux is sufficient and not necessary. That the
tangent test was done with Gauss's law imposed: its perturbations left the
constraint surface by `0.7071`. That the generated imaginary part is a
physical orientation: a gauge transformation preserving the deck condition
changes it from `0` to `0.033`; the gauge-invariant statements are about
link currents, sheet charge and loop holonomy.

**Also not as expected.** The flux is not reliably screened (19 of 48
fields). With trapped flux, charge separates across the seam only when it
reverses time.

**What it is not.** Neither orienting datum is derived. The pairing is
indefinite and totals zero on a closed network; there is no norm or
probability. Which seam BAM has remains open.

```bash
python -m experiments.closure_ledger.klein_handle_electric_probe   # 45/45
python -m pytest -q tests/test_klein_handle_electric.py             # 34 tests
```

## The matching map: the two recorded reversals live on different spheres (round 15)

*Pre-registered in `docs/klein_handle_matching_prereg.md` (`3d3ee38`),
committed before the module. Module
`geometrodynamics/bulk/klein_handle_matching.py`; probe
`klein_handle_matching_probe.py`; tests `tests/test_klein_handle_matching.py`.
Write-up: [klein_handle_matching.md](klein_handle_matching.md).*

Rounds 13-14 needed a seam that reverses both time and fibre. The repository
records a time-reversing antipodal map (PR #129) and a fibre-reversing mouth
transport (PR #279). This round asks whether they act on one fibre-charged
field as that seam does, using the repository's own maps on the bulk mouth
`S^3` and letting them act on fibre-charged functions by pullback.

**All seven frozen predictions hold, 30/30 checks. The answer as posed is
no.**

* **The antipodal map is a Hopf fibre translation.** It fixes the Hopf base
  and acts on charge-`k` functions as the scalar `(-1)^k`. So PR #129's
  condition on a bulk scalar is the *fibre-preserving* cell: zero total
  charge and no admissible handle flux, but the sheets still exchange
  charge, evenly in time (corrected after review of `c433f91`).
* **The two maps are attached to different spheres.** The antipode is the
  antipode of the spatial brane mouth and the identity on the Hopf base. The
  transport is the antipode of the Hopf base and does not preserve the
  spatial brane mouth.
* **The transport acts on fibre-charged functions antilinearly, with square
  `(-1)^k`,** and on the charge-1 doublet as `J = i sigma_y K` up to the Pin
  sign.
* **The spinor doublet is admissible on the transport seam only on an
  antiperiodic doubled loop.** `J^2 = -1` has to be cancelled by the `-1`
  spin holonomy of the neck for any field to exist there.
* **With time reversal the charge survives and total spin vanishes; without
  it, the reverse.** The doubly reversed structure is reached for a
  spin-frame field under PT.
* **The trapped-flux sign is not the Pin label.** A quarter rotation flips
  the Pin sign and leaves the flux; charge conjugation does the opposite. My
  round-14 guess that they are tied is retracted.

**What it is not.** It does not decide whether BAM's matter is a bulk scalar
or a spin-frame field, or P against PT; the repository uses a scalar for
PR #129's kernel and `J` for its spinor structure, and those sit in different
cells. The doublet identity is representation theory, not an action-derived
pairing. No norm or probability follows.

```bash
python -m experiments.closure_ledger.klein_handle_matching_probe   # 33/33
python -m pytest -q tests/test_klein_handle_matching.py             # 26 tests
```

## The two routes on equal terms: the matter current wins, the flux lasts (round 16)

*Pre-registered in `docs/klein_handle_routes_prereg.md` (`fd78693`),
committed before the module; corrected after review of `76c2067`. Module
`geometrodynamics/bulk/klein_handle_routes.py`; probe
`klein_handle_routes_probe.py`; tests `tests/test_klein_handle_routes.py`.
Write-up: [klein_handle_routes.md](klein_handle_routes.md).*

The round-14 review showed two kinds of initial data drive the sheet
pairing: flux trapped around the handle loop, and a matter current. This
round compares them at matched total energy, over 12 draws at each of two
sizes, with gauge-invariant observables only.

**Nine of ten frozen predictions hold as frozen; one is contradicted; three
conclusions were too strong and are corrected.**

* **The matter current gives the larger sheet charge.** At short times by
  a median factor of 23 to 430, with the ratio growing as the square
  root of energy (slopes `0.497`, `0.500`); over a window of 200 time units
  by about a factor of three. The flux route led in 1 of 96 long-window
  comparisons.
* **The trapped flux is the longer-lived input.** It keeps its sign in all
  96 histories. Its median excursion is about 1 %; individual histories move
  by up to 6.3 %. The matter current's pattern loses half its self-overlap
  in half a time unit.
* **A flux with the field at rest gives no sheet charge at all**, by
  symmetry. The flux route needs field momentum.
* **A matter current separates charge on every seam except the ordinary
  handle**, at comparable strength, and the seam fixes the parity in time:
  `Q_1(s_t t) = -s_t s_f Q_1(t)`. Time reversal alone gives a sheet charge
  even in time; both reversals give one odd in time.
* **The pairing and round 12's Lagrangian halving are distinct properties.**
  The halving needs the time reversal; a matter-driven pairing needs at
  least one reversal of either kind.
* **The two routes add at leading order in the matter amplitude**, and their
  relative sign is a gauge-invariant, conjugation-invariant label.

**Withdrawn after review.** That the matter route needs the fibre reversal:
it is sufficient, not necessary, and I had not tested the fourth cell. That
there is no first-order interference: the part of the additivity defect odd
in the flux is nonzero and quartic in the field. That the flux never moves by
more than 1.5 %: that was a bound on medians.

**Contradicted as frozen.** A 5 % tolerance on a leading-order formula for
the early change of the trapped flux; one draw misses by 6.4 %. Its sign rule
holds in all 22 resolved draws and its error falls as `t^2`. It does not
explain round 14's screening result.

**What it is not.** Matched total energy is one definition of equal terms.
Neither datum is derived, no preparation gives a sheet charge of stable
sign, a lattice without dissipation has no lifetimes, and nothing here is a
probability.

```bash
python -m experiments.closure_ledger.klein_handle_routes_probe   # about 10 minutes
python -m pytest -q tests/test_klein_handle_routes.py             # 32 tests
```

## How the attachment selects the temporal symmetry of exchange (round 17)

*Pre-registered in `docs/klein_handle_parity_prereg.md` (`95d7a80`),
committed before the module. Module
`geometrodynamics/bulk/klein_handle_parity.py`; probe
`klein_handle_parity_probe.py`; tests `tests/test_klein_handle_parity.py`.
Write-up: [klein_handle_parity.md](klein_handle_parity.md).*

**The frozen predictions hold, 33/33 checks at two sizes.**

* **There is a rule.** For any conserved quantity, the parity in time of
  its value on one sheet is fixed by whether the seam reverses time and
  whether the generating symmetry commutes with the deck map: odd,
  even, constant or unconstrained.
* **On the transport seam with time reversal, charge exchange is odd in
  time and spin exchange is even.** Without time reversal the charge is
  unconstrained and the spin is not exchanged at all.
* **The attachment alone does not select the parity.** The field type and
  the time extension do. For the two recorded attachments: a bulk scalar
  under PR #129's map with PT exchanges charge evenly; a spin-frame doublet
  under PR #279's transport with PT exchanges it oddly.

**What it is not.** A symmetry consequence, verified numerically. The
reading for BAM rests on round 15's matching. No norm or probability
follows.

```bash
python -m experiments.closure_ledger.klein_handle_parity_probe   # 33/33
python -m pytest -q tests/test_klein_handle_parity.py             # 8 tests
```

## Four-cell throat comparison: normal reversal blocks net face transfer (PR #353)

At fixed angular shift, normal reversal **blocks net face-to-face angular
momentum transfer**. Circulation is allowed with either normal action;
it depends on the theta action. The four controls use the same real-wave
Hamiltonian and preserve time:

| theta action | normal action | 3D orientation | total circulation | net face transfer |
|---|---|---|---|---|
| shift | kept | orientable | allowed | allowed |
| shift | reversed (A) | non-orientable | allowed | forbidden |
| reflect | kept (R) | non-orientable | zero | forbidden |
| reflect | reversed | orientable | zero | allowed |

This corrects the original attribution to normal reversal. The
[write-up](antipodal_normal_throat.md) derives the four cases from
generator parity, face permutation and total conservation. The
[review amendment](antipodal_normal_throat_review_amendment.md)
(`31cfc67`) records the reviewer's already-known results before the
additional runs; the [original freeze](antipodal_normal_throat_prereg.md)
(`533f925`) and first archive remain unchanged.

**20 amended checks and 45 tests pass.** In addition to the original 32
trajectories, 64 generic compatible trajectories include nonzero opening
positions and momenta. Every orientable control exhibits transfer; both
non-orientable cells forbid it in this Hamiltonian family. A strong A run
reaches an opening of 1.065 with relative angular momentum drift below
3.2e-15 and energy excursion below 1.1e-5. DOP853 confirms second-order
timestep convergence.

A has **one independent opening coordinate** and one quotient boundary
component. Its two cover faces are not two independent exterior mouths.
The parity rule `(-1)^(m+n) epsilon_u = eta` selects normal response
channels, but does not derive electric charge, action quanta or spin.
The transfer/orientation correspondence is specific to this four-cell
family. Attaching distinct exterior ports and deriving their balance
remains the next geometric task.

```bash
OPENBLAS_NUM_THREADS=1 python -m pytest -q tests/test_antipodal_normal_throat.py tests/test_antipodal_normal_throat_review.py
OPENBLAS_NUM_THREADS=1 python -m experiments.closure_ledger.antipodal_normal_throat_review_probe
```

## The traversable throat PR #216 assumed, wired into it (PR #276)

`transaction/network.py` (PR #216) replaced `handshake.py`'s advanced
confirmation — which its own docstring calls *"phenomenological … assigned by
fiat"* — with a Morris–Thorne–Yurtsever mechanism: everything propagates forward
in local time, and the mouths' clock offset `Δ_BA` carries the return into the
exterior past. Real progress. But the geometry was never supplied: `MouthPort.t`,
`r_in`, `r_out` are inputs, and `closure_offset` *solves* for the `Δ` that makes
the loop close. This round supplies the geometry, **wires it into `network.py`
itself**, and recomputes the closure without tuning `Δ` to the answer.

**Why it cannot be Tangherlini — an argument, not a computation.**
`supp G_ret(c,s) ⊂ J⁺(s)` and `supp G_adv(c,d) ⊂ J⁻(d)`, so a nonzero product
needs `c ∈ J⁺(s) ∩ J⁻(d)`; but then `s → c → d` is causal, so `d ∈ J⁺(s)`.
Contrapositive: **if `d ∉ J⁺(s)` the transactional product vanishes for every
`c`.** An advanced leg by itself does not evade ER non-traversability — PR #275's
`T_ℓ` is exterior→*horizon*, exactly that zero. A symmetrized `G_sym` would give
another zero and arbitrate nothing.

**Three results.**

| | |
|--|--|
| traversability costs | `∫T_ab k^a k^b dλ = −3/(16G₅a)` **exactly** |
| one offset closing carrier *and* packet | **it closes, at `ω = 1.4617`**, on the topology `ConjugatePair` declares (`η_topo = −1`) — but `Ψ` sweeps `< 2π`, so the verdict is **gauge dependent**, not geometric |
| `Λ = 1` (the completed transaction) | **no point found on the tested band** — deficit `1−\|T\|² ~ e^{−4aω}` from first Born. A *finding*, not a theorem |

**The geometry, derived.** `ds² = −dt² + ds² + (s²+a²)dΩ₃²` with `f = √(s²+a²)`
the scalar-flat solution of `f′² = 1 − a²/f²`. With `ψ = f^{3/2}u`,
`V_ℓ = ℓ(ℓ+2)/f² + (3/4)(s²+2a²)/f⁴` — a **single smooth symmetric barrier**, so
the Fabry–Pérot split `t_At_B/(1 − r_inA r_inB e^{2iωτ})` that #216 assumes is a
modelling choice the geometry does not supply, and is not imposed here. Its tail
`[(ℓ+1)²−¼]/s²` is numerically #275's, so that round's validated Jost condition
is imported rather than rewritten. `V_ℓ(0) = [ℓ(ℓ+2)+3/2]/a²` carries the same
`ℓ(ℓ+2)+3/2` #275 found as `∫V dr*`.

**The price.** In an orthonormal frame `ρ = 0` exactly, `p_s = −3a²/(8πG₅f⁴)`,
`p_Ω = +a²/(8πG₅f⁴)`; the radial NEC fails everywhere and the complete null-ray
integral is exactly `−3/(16G₅a)`, scaling as `1/(G₅a)`. **This is not the cost of
the clock offset** — a frozen metric can carry a large `Δ_BA` with no local
stress proportional to it, since the offset comes from the mouths' aging
*history*. Costing `Δ` needs moving-mouth dynamics this round does not do.

**The threshold law, and a false regression avoided.** The exact static monopole
response is `I₃ = 2/a²`, `g = 2π²/I₃ = π²a²` — but that is a *boundary
conductance*, not `T₀(0)`. A flux-normalised amplitude between asymptotically
flat 4D spatial ends vanishes at threshold. What the static solution controls is
the coefficient: `|T₀| → (π/8)(aω)²`, confirmed with ratio `1.000294` at
`ω = 0.01` and a *constant* `+π/2` phase — exactly a factor of `i` from the
Riccati–Hankel normalisation, i.e. the stated convention freedom.

**Wired in, not reconstructed alongside.** `NetworkThroat` gained a second
backend — `whole_throat_transfer`, a callable `T_ℓ(ω)` — beside the existing
`MouthPort` one, which is retained untouched. **The dispatch lives in `t_AB`**,
the one primitive `traverse_throat`, `network_confirmation`, `projected_kernel`,
`loop_eigenvalue` and `effective_green` all already call, so every pre-existing
entry point sees the derived transfer (agreement `0`, `0`, `0`, `5.6e-17`).
Putting it in a *new* parallel function instead — as a first draft did — left
those five reading the transparent ports, so `effective_green(derived_throat,…)`
was not the `G₀/(1−Λ)` under discussion. The loop is

```
Λ_ℓ(ω, Δ) = η_topo · T_ℓ(ω) · e^{iω(d_A + d_B + Δ)}
```

**No separate `τ_th` phase, and one cannot be added**: `__post_init__` rejects a
derived backend with `τ_th ≠ 0`, so `arg T` is counted exactly once;
`loop_expansion` and `r_AA` raise rather than answer from a transparent port,
since a smooth barrier has no echo train.

**`η_topo` is read off the repository, not chosen — and that reverses the
answer.** `ConjugatePair.__post_init__` *asserts* that the two mouths of one
throat carry opposite orientations, and `make_singlet_pair` builds `(+1, −1)`.
`network_mouth_from_defect` now maps `ThroatDefect → NetworkMouth`, giving
`η_topo = −1` for a scalar. Wrap parity is kept separate — it is the
Hopf-holonomy sign a *spinor* sees, and its product is also `−1`, so the spinor
channel returns to `+1`:

| channel | `η_topo` | roots of `Ψ = 2πn` on `[0.05, 20]` |
|--|--|--|
| scalar (the field solved here) | `−1` | **`ω = 1.4617`** |
| spinor (orientation × wrap) | `+1` | none |

Eliminating `Δ` between phase closure `ω(D+Δ) + θ = 2πn` and group-*delay*
closure `D + Δ + θ′ = 0` leaves `Ψ_ℓ = θ_ℓ − ωθ_ℓ′ = 2πn`. Roots are found both
by bracketing sign changes and by minimising the smooth `|e^{iΨ} − 1|`, which is
what would catch a tangential zero. The root survives refinement of the matching
edge, spatial step and difference step to `1.0e-6`. **A first draft, searching at
`η_topo = +1`, reported no root at all.**

**But the verdict is gauge dependent, and the round says so.** `Ψ` sweeps
`[−1.0029, 2.9647]` — total variation `3.9676`, less than `2π = 6.2832`. Because
the swing is under one full branch, a constant rephasing of the Jost basis can
create or destroy the root: **neither "it closes" nor "it never closes" is a
property of the geometry alone**. Two things survive: `dΨ/dω = −ωθ″`, verified
to `2.2e-5` with second-order convergence, and the total variation. A *linear*
reference phase `b·ω` cancels identically from `θ − ωθ′`, so the whole residual
freedom is one constant. Its topological part is now derived; its Jost-basis part
needs the finite-mouth matching, so the verdict is stated relative to that basis.

**The decay is analytic — to `arg η_topo`, not to zero.**
`∫V_ℓ ds = (π/a)[ℓ(ℓ+2) + 9/8]` in closed form and
`ω(Ψ − arg η_topo) → −∫V_ℓ ds = −9π/8`, matched to `0.10 %` by `ω = 20`. The
constant must be subtracted or `ωΨ` diverges linearly — invisible at
`η_topo = +1`, which is why the first draft missed it. So `Ψ → π`, the furthest
a phase can be from a branch: **the loop is *least* closed in the ultraviolet**,
and `ω = 1.4617` is a crossing on the way there. Reading the `1/ω` tail as proof
that no finite root exists was the draft's third error — an asymptotic law
constrains the tail, not the interior.

**Can the transaction complete?** `|Λ| = 1` needs `|T_ℓ| = 1`. A direct search
for zeros of `R_ℓ(ω)` over `[0.05, 12]` finds **0 interior minima** — the
smallest `|R| = 7.2e-11` sits at the top of the range, i.e. the UV limit rather
than a resonance. So `1 − Λ` does not vanish **on that band** and
`G_eff = G₀/(1−Λ)` has no pole there; nothing is claimed below `0.05` or above
`12`. **This is a band-limited finding about this potential, not a theorem**:
positive barriers *can* have perfect-transmission resonances, so `|T| < 1` does
not follow from `V > 0`. The approach is exponential, and its constant is
predicted rather than fitted: first Born on
`Ṽ₀(q) = (3π/8a)(3 + a|q|)e^{−a|q|}` gives `1 − |T|² ~ e^{−4aω}`, and the
**local** slope descends monotonically `−4.72, −4.43, −4.27, −4.18, −4.13`
toward `−4`. The earlier `−4.25` was a fit over `1.5 < ω < 8` — the
finite-frequency approach to the analytic asymptote, not a new constant.

Unitarity `6.6e-14`, imposed nowhere; reciprocity is structural since `V` is even.

**Scope, kept explicit.** The benchmark has two asymptotically flat ends at
`s → ±∞`, while `network.py` conceptually has two *finite* mouths in the closed
`S³` exterior. `T_ℓ` is therefore a whole-throat oracle, not a literal glued
finite-mouth solution; the UV normalisation `T → 1` is what makes it usable as
an excess transfer factor. Finite matching surfaces and their junction stress
are a later construction, and should not be smuggled in merely to fit the old
`MouthPort` API.

```bash
python -m experiments.closure_ledger.traversable_throat_probe   # 7/7
python -m experiments.closure_ledger.derived_network_probe      # 8/8
```

Full write-up: `docs/traversable_throat.md`.

## The geometric-visualization arc, end to end

Nine rounds (PRs #242–#250) asked one question repeatedly: *given a geometry and
a field on it, which object should be drawn, and what does the choice smuggle
in?* **Four negative results and three positive ones, and the negatives are the
load-bearing half** — almost every apparent obstruction turned out to be a
property of the object being drawn, until the last two, where it turned out to
be an identity no drawing choice can move.

| round | question | answer |
|---|---|---|
| circle slice | can a height field wind through a glued bulk? | **no** — a graph has degree 0 identically |
| seam scale | does the gluing scale rescue it? | **no** — it sets shape, not winding |
| ring & fold | can the ring reach across and intersect? | **no** — it reaches, never crosses |
| normal field | does drawing the *vectors* change that? | **yes** — 520 crossings, threshold `ρ = 1/κ` |
| congruence | does focusing reach a singularity? | **no** — a caustic, and it passes through |
| shell junction | can a detached shell replace exotic matter? | **no** — connected implies exotic, by identity |
| multipole | where does the two-shell coupling start? | **`ℓ = 2`**, screened as `(b/a)^ℓ` |
| wormhole ledger | are the four apparent objects one wave? | **yes** — one balance, and linearity makes it free |
| pair creation | is the antipodal caustic a creation event? | **no** — it is a venue; the threshold needs two waves, and then *forces* a second antipodal interaction |
| pair history | do two closed histories constrain their shared event? | **yes, discretely** — 5 equations, 5 unknowns, rank 5, branch-completely |
| field solve | does a solved field reproduce that ledger? | **yes, exactly** — and it adds the Maslov phase rays could not carry |

The recurring methodological lesson: **a converged number is not a correct
number.** Three of the nine errors the arc caught survived grid refinement and
fell only to an independent construction — a closed form against brute force, an
operator form against a difference, an exact surface against a truncated family.
The tenth round sharpens it: both of its corrections were *representational* —
a receiver placed where the caption said "collapse" but the geometry said
"arrive", and a projection that sent the very point the scene is about to
infinity. **An object drawn correctly can still be the wrong object.**

Full write-up, including what is imported rather than derived and what each
closing result names as its own missing ingredient:
`docs/geometric_visualization_capstone.md`.
