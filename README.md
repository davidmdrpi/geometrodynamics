[![DOI](https://zenodo.org/badge/1181274003.svg)](https://doi.org/10.5281/zenodo.20225786)
# Geometrodynamics

**A research framework implementing and testing Wheeler's geometrodynamic program.**

## v1.4.39: Dynamical Geometrodynamics

[Release notes, verified results and limits](docs/releases/bam-1.4.39.md) cover the
work since v1.3.5. In the main line the metric, its supporting fields and a wave
packet evolve together: a closed space with two necks at rest, the growth of its
opposite-energy modes, a wave transfer that moves the geometry, and a neck that
opens, reverses and contracts. The runs keep the sphere and the circle round, the
antipodal rule is imposed, and no singular end state is shown.

![Measured contraction of the neck and the reversal of its transverse scale](docs/vortex_focus.svg)

The previous capstone, [v1.3.5](docs/releases/bam-foundations-1.3.5.md), and its
[research record](docs/releases/bam-foundations-research-record.md) remain available.

## Current foundation: GR outside foci plus an antipodal regularity postulate

**BAM investigates whether quantum behavior can emerge from classical bulk
geometry governed by Einstein dynamics away from focal regions, together with
an additional regularity and matching postulate at antipodal encounters. It
has not derived QFT from unmodified continuous classical GR.** The metric is
not canonically quantized, but it must respond dynamically in an event
calculation; the earlier statement that the arrow never runs from fields to
geometry excluded the very backreaction that still needs to be computed.

The revised antipodal postulate excludes physical singularities from accepted
solutions. It calls for a regular bulk continuation through an inner/outer
encounter, with explicitly defined ER-bridge/handle geometry and, where used,
a separately specified Alice charge-conjugating bundle lift. A ray caustic is
not itself a curvature singularity. Horizons and trapped surfaces are not
excluded merely by this postulate. A quotient, a boundary identification, or
a finite curvature scalar alone does not establish nonsingular evolution.

**Current gap:** regularity and conservation do not uniquely determine the
focus response. A complete action or constitutive law for that response,
including its support stress and a well-posed evolution/matching problem,
remains to be selected and tested. The [antipodal regularity specification](docs/antipodal_focus_regularity.md)
states the mathematical requirements, the actual scope of the Penrose and
Blaschke results, and a reproducible counterexample: two regular 5D necks with
the same spatial data and mouth matching give different transport.

Consequently, downstream event, particle-creation, and emergent-QFT claims are
**conditional on the additional focus law**. Existing fixed-background spectra,
propagators, determinants and exchange calculations retain their stated
mathematical scope; calculations using matter-QFT rules on a supplied geometry
do not establish that those rules follow from Einstein evolution. Historical
milestone claims below must be read with this qualification. The
[dependency ledger](docs/antipodal_focus_regularity.md#dependency-ledger)
separates postulates, conditional calculations and uncomputed claims.

The [historical foundation audit](docs/historical_foundation_claims_audit.md)
now checks the event/quantum claim chain individually. The first
[explicit focus-action admission test](docs/focus_action_admission.md)
rejects a massless ghost-scalar control: it fails the original mouth contract,
and its own regular two-ended solution has a resolved radial instability.
This is a tested candidate failure, not a completed antipodal event law.

The next [moving EGB shell test](docs/egb_shell_dynamics.md) identifies the two
mouths directly, replacing the smooth neck with a distributional junction.
It finds an open radial-stability window with nonnegative shell energy and a
subset satisfying the dominant energy condition, including a nonlinear
20-period control with exterior flux accounted for. This variant uses constant
Gauss–Bonnet coupling throughout the bulk, so it is an explicit extension of
the Einstein-away-from-foci baseline. Its shell equation of state is imposed;
the canonical kinetic norm and coupled response were left for the following
action tests. Smooth regularity remains uncomputed. It is not an admitted focus law.

The [action-level kinetic admission test](docs/egb_shell_kinetic_admission.md)
now supplies one explicit bulk/surface scalar material action matching that
equilibrium and EOS, with positive bare material kinetic coefficients. Its
conserved scalar charge excludes the old radial oscillator when the bulk
fields are frozen: displacement changes the total charge at first order.
This result assumes a continuous bulk scalar traced onto the shell and a
single-invariant barotropic surface action. The bulk must respond at the same
order as the shell; this action has not reproduced the earlier frequency or
stability window. It does not establish a gravitational ghost
or overturn the restricted radial window. The full constrained radial kinetic
sign was left uncomputed by that first admission test.

The [coupled radial calculation](docs/egb_coupled_radial.md) now solves that
linear metric–scalar problem for the specified action, including the shell
junctions, scalar current and conserved charge. The shell oscillation survives
near the earlier frequency (omega^2 R^2=1.96815015), but its **physical kinetic
norm is negative** after the gravitational boundary contribution is included.
Growing radial modes also occur in both reflection parities. An action-level
formula gives two negative kinetic directions throughout the stated WEC/C>0
branch of this canonical completion. The [no-shell control](docs/egb_coupled_background_review.md)
separates one background conformal direction and homogeneous Eddington
instability from the shell's additional negative direction and benchmark growing
modes. It fails radial admission relative to that background;
this does not exclude different focus laws or material actions.

The [null-horizon continuation preflight](docs/null_horizon_continuation_audit.md)
separates the regular local Tangherlini horizon from that cosmological support
model. It preserves and audits three submitted continuation laws. The proposed
linear bounce reverses generator ordering and cannot join the retained exterior
sides; a separate reciprocal-map control is covariant and conserves horizon
trace energy, but needs negative-density null-shell stress. Metric, wave-operator,
and flux-normalization errors in the submitted protocol are identified before
evolution. This is an analytic and trace-quadrature audit, not a completed packet
evolution or a new focus-law admission.

The [reciprocal-map packet calculation](docs/reciprocal_packet_evolution.md)
now evolves the full two-characteristic scalar problem in both exterior patches
and computes its leading spherical Einstein mass and area response. The packet
reaches an exterior observer with convergent mass/energy balance, but the two
null constraints demand different induced radii at O(A²). The fixed reciprocal
null junction therefore fails perturbative geometric matching for this canonical
scalar, despite conserving the field trace. A dynamical surface completion has
not been supplied; no nonlinear matched spacetime is claimed.

The [deflected spacelike-seam calculation](docs/spacelike_seam_junction.md)
then restores the leading induced-metric match by allowing the seam to change
causal character. Its required surface stress has the correct reciprocal
null-shell tensor-density limit, despite a divergent unit-normal angular
coefficient. A nonzero scalar normal-derivative jump requires a surface scalar
source. Leading conservation identities hold; a supporting action, full
subleading conservation, and a regular finite-thickness solution remain open.

The [antipodal complex-structure result](docs/antipodal_complex_structure.md)
applies the antipodal identity to the first step of quantisation. For a free
conformal scalar on the static 5D bulk R × S⁴, evolving for half a period and
reading the field at the antipode is exactly the map `J` (`J² = −1`, positive
norm) that turns classical solutions into one-particle quantum states. On S³
the same operation gives only `−1`. A registered test shows that the finite
handle keeps the rule for each fixed low mode, with error proportional to `a⁴`
for mouth angle `a`. The error passes 0.1 at a frequency of roughly `0.4/b` for
neck radius `b`, and the norm first turns negative near `1/b`.
The value of ħ, the Born rule, detection, interactions and many-particle
states remain open.

[Which spaces allow the rule?](docs/antipodal_geometry_selection.md) A closed
space with a handle can never satisfy it on the whole field. Selected modes can
still come close. Above 1/b on the computed handle most of these miss the
mouths, but about half of the states that reach a mouth also come close. None do
in the odd spherical channel of the flux detector, in the bands tested. If the rule is exact and light first reaches the antipode at half a
period, the space is the standard smooth S⁴. This assumes the rule rather than
deriving it.

The [antipodal detector](docs/antipodal_detector.md) puts the rule to use. A
classical oscillator that touches the field at x and again at −x half a period
later responds in proportion to a squared one-particle amplitude, the
quadratic form of the Born rule. In a registered test on the finite handle with
equal kicks, the smallest response error falls as `a^2.69`, against a predicted
`a^(8/3)`. A three-contact schedule found afterwards does better, with an error
falling as `a^4`. The transfer is continuous: it gives no discrete events and no
probabilities. The detector is supplied and driven, not derived.

Can the [handle's own neck](docs/neck_detector.md) replace that detector? The
isolated resonance amplitude decays on a timescale of about `2b`. On the closed
handle the neck is nearly empty at `π/2` and recovers at least 96% of the
registered packet's energy at `π`. The packets tested do not return with the
phase the rule requires. The neck
is not ruled out: two of the three registered predictions failed on their
numbers. An internal oscillator at the throat works only when tuned.

The [returning wave can supply the second quadrature](docs/neck_launch.md) when
the coupling is odd across the neck. Such a coupling follows from the action of
a throat whose radius breathes while a flux threads it. The detector then stays
in the neck, and its response follows the one-particle weight with an error of
0.04 to 0.07 out of 0.5. The flux, the detector's frequency, a counterterm and
the contact schedule are supplied. One of four registered predictions failed.

[Phase-plane widths](docs/phase_width.md) bound positive and negative frequency
mixing in the full canonical map. A counterterm multiplier fitted at one mouth
angle reduced geometric excess by factors of 6.62 and 9.41 at two held-out angles.
The calculation covers one angular sector at finite cutoff. A finite Gaussian
pulse explains much of the correction. The [breathing action](docs/neck_restoring.md)
gives positive relaxed stiffness but leaves a negative radius inertia in the
scalar sector alone. After adding a diagnostic inertia the mode near 5/2
carries a radius fraction below 10⁻⁶ at both tested angles. With Einstein's
equations imposed no free inertia appears at the neck centre. The motion there is
set by how the supporting tension responds to the radius. With unit central
lapse, a mode at 5/2 needs that response to be almost exactly neutral. The
supporting matter and the sign of its kinetic form remain open.

[Gauss–Bonnet gravity does not remove that tuning](docs/egb_neck_breathing.md)
on the matched neck. It leaves the neutral point where it was and changes only
the inertia. A coupling large enough to slow the neck stops one gravitational
shear wave from evolving there. Within the allowed range of couplings the
matter stays exotic. A slow stable throat would have to be long, comparable to
the bulk radius for a flux-like support.

[Freezing the handle and using its gauge holonomy](docs/holonomy_detector.md) as
the detector gives a positive inertia, and gauge invariance fixes the counterterm.
Nonspherical waves that graze the mouths come back with the right phase. The
detector still fails in this driven, projected model. It feels the waves only
through a charged background, and a background that obeys its own wave equation
radiates and spoils the reading. The local Gauss law has not been solved. Two of
four registered predictions failed, and one numerical gate.

A [neutral field read through an electric flux](docs/flux_detector.md) avoids
that problem for spherical waves. The local Gauss law is solved exactly there,
and the flux follows its charges without radiating. A weak contact reads the
right vector with an action error of 9 to 12%. Repeated contacts move about 22%
of the target packet's action into the detector, and the field loses as much.
The registered target was 50%, and that response is missed with a worst-case
error of 0.66. Splitting the transfer further would make the contacts accurate,
but the returning short waves get out of step first. In exploratory runs longer
contacts moved 46%. In all these runs a source added by hand keeps part of the
scalar field at rest; without it 17% and 29% still move. The charges are moved
by hand, and the work this takes or yields is 1.7 to 28 times what the detector
gains. All seven registered predictions passed, but one gate was badly chosen
and failed, so the verdict is unresolved.

[Charges that move by themselves](docs/charge_clock.md) need no outside agent.
Two clouds of charge circle the handle and return nearly in step with the waves,
because both circle the same space. They move 98% of a small wave packet's
action into the detector. With a larger packet they also take up the energy
difference. By the protocol's text, two of seven registered predictions passed:
the transfer, and its reversal with light-like clouds. The energy balance and
one control passed only in the registered code, which tested something other
than the text. As written, total energy misses its limit at the smallest neck
because of the time step. At the other two it closes, but the clouds gain 6 to
7% less than predicted, because the prediction left out other waves that they
excite. The last three predictions failed because the clouds have mass: the
ringing detector pushes them out of step, and slow clouds run away. Clouds ten
times lighter follow the calculation (exploratory). The transfer is reversible
and needs a very even start. The clouds hold more than 20,000 times the energy
that the detector gains. By an estimate, that is too much for a rigid neck at
the Kaluza–Klein coupling.

[Beams that fill the whole handle](docs/light_beams.md) are light enough for the
neck, and their own weight keeps them in step with the waves. A first registered
test passed, but its model left out one effect. The detector gives energy to one
beam and takes it from the other, so net energy passes the neck. Einstein's
equations then make the neck slide in its support. A second registered test
includes this and passed too. If the support's tension falls as radius⁻², the
beams break up in the fourth round trip. If it falls as radius⁻⁶ or radius⁻¹⁵, a
small wave packet loses 94 to 98% of its action and the detector responds
strongly. Its own reading, 0.65 to 1.13 of that action, is not an exact share,
because the beams take part in its motion. So whatever holds such a neck open
must also resist sliding, and here that support was assumed. The charges also need
almost no mass, while Kaluza–Klein particles are heavy.

[What holds the neck open?](docs/neck_support.md) On a neck that energy can pass,
none of the supports I tried resists sliding enough. A neck that is a mirror cannot
slide, because light turns round there. A brane of negative tension and a radial
flux hold it open, and both follow from an action. All seven registered predictions
passed, with 98 to 99% of a small packet's action in the detector. I found later that
this model gave no weight to the energy of the detector's restoring force, which
breaks one of Einstein's equations. With such a weight the detector ends with 85 to
94%, or with more than 99% if it is tuned anew. The radius has a positive inertia once
the constraints are solved. Nothing gets through this neck. The brane is supplied, and
the matter in the volume is held at rest by assumption. With this brane an empty
antipodal neck of BAM's kind, alone in flat space, has bumps that grow. For the empty
mirror neck I found none. A neck with its beams is untested.

[A neck made of geometry alone](docs/smooth_neck.md) needs no brane, no beams and no
charges. An extra circle closes smoothly on it, so space ends there without an edge. A
magnetic flux holds it open, and all its matter has positive energy. The same flux
couples the waves to the detector. It is static, so it does not radiate, and no outside
agent does any work. In a registered test the detector takes 97 to 102% of a small
packet's action (only the energy is conserved exactly), and 87 to 98% of a packet a
hundred times larger. All gates and all six predictions passed. BAM's antipodal map
fits this neck together with half a turn around the circle. For an empty neck, alone
in flat space, I found no growing bump in either version. The price is a circle as
large as the neck, which makes waves of odd degree heavy in BAM's version. The scalar,
a massive vector and their coupling are supplied, the volume is held at rest by
assumption, and the exchange is reversible.

[Can the neck keep the action?](docs/kept_action.md) In the last test the wave took
everything back. On the two necks that I tested, the neck's own breathing does not
keep it either. A volume that is free to change its size does, for a while. With a
packet in it such a volume cannot be at rest, and I choose that it grows. The wave's
frequency falls with the size and passes that of the detector only once. In a
registered test the packet starts as a common swing of wave and detector that is
mostly the wave. At least 99.4% of a small packet then stays in the common swing that
is mostly the detector, and at least 89 to 94% of a packet ten times larger. The
detector alone has at least 94% of the small one. If the wave starts alone, with an
empty detector, the neck keeps at least 87 to 97% of a small packet, and the detector
alone has at least 73 to 94% (exploratory). All gates and all eight predictions
passed, and no outside agent is needed. The neck holds more than half of the action
for 21 to 29 exchange times, until the next wave comes. If the volume falls back, the
wave gets the action back. The largest assumption is that the empty volume is balanced
at every size, within about 2·10⁻⁶ on the smallest neck. Exploratory runs need less.
With a balance at one size only the neck still keeps at least 70 to 94% of a small
packet, if the vector's mass is 10% below the tuned one. A field that is wound once
around the volume has the right energy. It is known to be unstable, but BAM's
antipodal quotient would exclude its only unstable shapes. I checked this without
gravity and without necks, so it is a lead and not a result. This field cannot replace
the dust around the necks.

[Can two magnetic fluxes hold a closed space with two necks?](docs/second_flux.md) The
last test needed dust around the necks and a balance that I had put in by hand. Now
two magnetic fluxes, a field that follows the position on the sphere and one
cosmological constant hold such a space at rest. All of it follows from one action. In
a registered test on three necks I looked at all small changes of the metric and of
the fields at once, for degree 0 to 8 on the sphere and up to 4 waves around the
circle. Six of them grow, and BAM's antipodal rule excludes five. The one that is left
is mostly the size of the extra circle. It would grow by a factor e two or three times
during one exchange, so I have not added a wave here. All gates and all six
predictions passed. The review then found a very narrow range of the first flux. For
one neck in it I looked at all shapes. Nothing grows there that the rule allows, and
five changes grow without it. Another space at rest with almost the same fluxes lies
very near, and there one change grows. So this balance may not survive a push. A
[follow-up](docs/two_flux_krein.md) found that the two slow oscillations there have opposite
energies and an internal 2:1 resonance. A field
whose phase runs once around the circle might hold the circle better. With such a
field the full equations have a window without growth, among the changes that keep the
sphere and the circle round. The range and the window are exploratory. The fields are
supplied, and I do not explain why the strengths of the two fluxes fit the other
constants.

[Does this space keep its shape, if each neck carries a vortex?](docs/vortex_shapes.md)
With the field around the circle each neck carries a vortex. The later tests use such a
space, but its sphere and its circle always stay round in them. In a registered test I
looked at small changes of four such spaces at rest, with bumps up to degree 8 and up to
4 waves around the circle. With BAM's antipodal rule nothing grows. Without it the two
necks fall towards each other, like two bodies on opposite sides of a sphere. One neck in
flat space gives this rate within 2.1%, and the same calculation explains the five changes
that the rule excluded in the last test. All gates and all six predictions passed. The
share of the second flux has to lie in a window. Outside it a round change grows. The
field must not be too light either. If its mass times the radius of the circle is below √5, a
wave around the circle grows, and the rule allows it. While the neck opens and collapses
in a later test, the circle gets shorter than that. So it is open if this collapse stays
round. The fields are supplied, and the rule is imposed.

[Can wave placement prevent trapping?](docs/prevent_trapping.md)
In a closed comparison model with a fixed internal sphere and a new
matter coupling, seven of nine matched pairs separate. Polar peaks
stay clear through first light arrival while equatorial peaks trap.
A separate short-time argument excludes all compact future-trapped
surfaces for one polar family at sufficiently small initial expansion.
In the review continuation, every equator that trapped expanded
again. The internal sphere is unstable if freed at this coupling.
The original vortex launches remain open.

[Can a different Ricci action undo the focusing?](docs/auxiliary_focusing.md)
On the regular branches considered here, ordinary null stress still
focuses the auxiliary rays. In homogeneous cores the plane flux also
bounds a weighted physical light distance. Five Born–Infeld runs
end at finite radius where the physical rate equations lose invertibility.
A simple fold predicts an inverse cube of remaining time for physical
curvature squared, consistent with the measured approach.
This leaves room for a closed space to bounce with negative pressure.
Such a turn can follow trapping of its equator.

[Does the sphere reopen in Palatini Born–Infeld gravity?](docs/palatini.md)
In two runs with positive coupling the physical sphere reaches a
minimum, grows by 22–25% and turns back toward contraction. Deeper
numerics suggest physical curvature blowup at finite radius.
The auxiliary metric that governs
gravitational waves keeps contracting. A bound on the remaining
lifetime and signal range excludes a complete regular bounce within
these homogeneous projections. The other input turns in the plane
directions. Negative coupling approaches a singular metric response.

[Can a Gauss–Bonnet core bounce?](docs/core_screen.md)
A gravitational wave speed reaches zero in all ten nonzero runs.
The entries are nearly stiff fluids. In the flat stiff limit the sphere
cannot turn at all. For either coupling sign, a nondegenerate sphere
minimum in the homogeneous model requires a gravitational cone outside
metric light under the stated energy and kinetic assumptions. Separately,
about 91% of the outward sigma flow at 0.20 survives when only the
region inside 0.10 is changed to continue the pre-turn log rates.

[What flows outward when the tip turns?](docs/turnaround.md)
Nearby observers see the reversal. In the first 0.25 retarded time
units the packet fields and Maxwell field carry net energy inward
at all four cuts. Observers at fixed x measure outward matter flow
carried by the sigma field, already present before reversal.
At distance 0.20 metric work accounts for about 72% of the outgoing
sigma energy in the chosen slicing.

[Can the equator see the collapsing tip?](docs/vortex_visibility.md)
The twelve constructed examples have exteriors chosen to contract.
Their equators reach divergent curvature before any new signal can
arrive from the tip. For the original launches the computed equatorial
arrivals still show expansion at 1% of the handoff orbit area.
Closer observers already see contraction. The reversal has reached
about 29% of the way to the equator by the end of the whole-space runs.

[What happens when the light returns?](docs/maxwell_returns.md)
After two returns at equal initial stress, the phase contrast in net
energy at the far cut grows from +0.02162 to +0.84274 percentage
points for one launch and reverses from +0.05679 to −0.19396 for
the other. Either 1% driver energy change gives the same final
classes, with an earlier reversal. This measures the whole circuit.

[How fast does curvature grow, and what does nearby light see?](docs/vortex_tip.md)
For two constructed round collapse solutions, the curvature invariant
grows with the same inverse fourth power of remaining proper time
with coefficients about 0.1% apart. Late outgoing radial light
reaches a marginal orbit halfway through the remaining conformal
time in the limit, with local blueshifts of about 25% and 15%. Reception at a distant observer remains open.

[Does phase still redirect light without detectors?](docs/delayed_maxwell.md)
On the closed meridian the far cut receives 0.0216 and 0.0568
percentage points more by t = 4 for the two launches. Both changes
have the same sign. At center 0.50 the 1% energy control is larger
in magnitude (−0.0358 points). Delaying launch can reverse the phase
response with or without detectors.

[Does the phase effect survive a finite Maxwell pulse?](docs/finite_width.md)
On the four-dimensional section the far detector receives 57.699% versus
57.749% of the incident energy at ℓ = 128. Most of the difference is
offset by reflection. Delaying the light can reverse the sign. The size
relative to a 1% driver change depends on the carrier and load.

[Can the same initial stress lead to opposite exits?](docs/equal_stress.md)
Yes in the higher-order ray test. Reversing only the electric displacement
rate changes the exit in 7 of 3,900 comparable directions. In one of them
changing phase flips first passage through the pole. A 1% increase in
driving energy at fixed phase also flips this particular example.
The longest run is three sampled directions. The five-point test fails.
The finite wave tests above use a different driver energy.

[Can phase redirect light through an existing neck?](docs/neck_transmission.md)
In a filtered geometric-optics calculation, changing the driving packet's
phase changes the exit for 11 of 3,889 comparable launch directions by
t = 6. Both rays in the central example cross the pole. One turns around
near the far angular barrier. At t = 2.4 neither had exited. These are
local rays on a prescribed meridian of a fixed-topology space.

[What happens to light crossing the neck?](docs/affine_neck.md)
At 175 times the weak packet energy, the two phases give opposite signs of
local null curvature on the four-dimensional section. An initially parallel
beam expands on that section and contracts in the full six-dimensional space
for either phase. At the three registered crossings with affine length b,
the phase giving the wider section beam gives the narrower bulk beam.
This ordering changes with crossing time and beam length.

[Can incoming waves switch the sign of null curvature at a neck?](docs/induced_null.md)
On a four-dimensional section of the six-dimensional space, radial light sees a
negative Ricci contraction at the neck while the full contraction stays positive.
At the registered weak energy the relative phase changes its magnitude. Both phases
remain defocusing, and at equal packet energy the scalar alone makes a larger
change. The phase difference survives one linear tensor distortion. Early
defocusing fails to identify which phase leaves a wider neck later.

[When does a closed space survive a wave packet inside it?](docs/loaded_space.md)
The total energy of a closed space is zero, so something has to balance the energy of a
wave packet inside it. In the earlier tests a swing of the whole space did this, and the
space survived only tiny packets. Here I set the two magnetic fluxes so that the space is
at rest with its packet. My first registered test failed. One of seven spaces still ran
away, because one of its own fast vibrations took up the action. This gave me a rule with
two numbers: how much of the action the vibrations can take, and how much the space
tolerates. A second registered test on 13 new cases passed all gates and predictions.
Nine spaces survived packets of 0.023 to 0.201 b³ for 100 exchange times, and four ran
away, as the rule had said. Surviving means that the circle of the space changes by less
than 0.2 in its logarithm. It does not mean that the packet keeps its action. Without a
strong resonance it always had at least 85% of it. In three of the nine spaces it had
less for a while, on one of them only 11%, and later got it back (exploratory). The rule does
not cover longer times. One space ran away after 178 and 201 exchange times, and another
one after 388 and more (exploratory). There two slow swings of the whole space amplify
each other. Nothing keeps the action in the detector. I set the fluxes by hand.

[Do bumps or gravitational waves grow in a closed space with a wave packet inside?](docs/loaded_shapes.md)
In the test above the space could only stay round. Here all fields may change a little, on
all 15 spaces that had survived their packets. In my registered test the main prediction
passed: within 100 exchange times nothing grew beyond the limits, and the largest factor was
1.056. The pressure of the packet oscillates and could feed two bumps at once. But two of the
slowest bumps that BAM's antipodal rule allows need a frequency of 3.99 together, and the
packet offers 3.27 at most. The verdict is still that the registered prediction failed. A
smaller prediction was that nothing grows at rest, and on one space a false change of the
calculation grew. My rule had not excluded such changes. Longer runs on four spaces showed
one real growth (exploratory). On one space a pair of vibrations grows by about 10% in 300
exchange times, because a much weaker push has the right frequency. Large bumps are open.

## Where ℏ enters: scale-free closure ledger + one geometric anchor

The closure-ledger arc (`experiments/closure_ledger/`, PRs #11–#74)
proposes closure-quantum readings for the dimensionless parameters of the
locked lepton surrogate (`action_base = 2π`, `transport ≈ 8π`,
`resistance ≈ 7π/100`, `β_lepton = k_5²·(2π) = 50π`,
`ε ≈ 7π/(100·k_5⁴)`). The transport and resistance readings shift the muon by
+8.0% and −6.4%, and the `ε` reading no longer closes the Compton bridge within
its own tolerance. **The `pinhole γ = Σ V_max[1..5]` entry is reopened by
PR #271** — correcting the radial scalar operator removed the numerical support
for deriving `γ = 22.5` from the canonical geometry, and the chain's sensitivity
to `γ` (`d ln m_μ/d ln γ = −17.5`) turns the corrected −0.75 % residual into a
**measured 15.2 %** muon error. `γ` remains *required*; it is no longer
*derived*, and an audit (`maslov_dimensional_bridge_probe`,
PR #52) then established that the machinery is **scale-free**:
rescaling `R_MID → λ·R_MID` leaves every dimensionless output
invariant. By dimensional analysis, **exactly one external dimensionful
anchor is mathematically required** (B4 is irreducible). The Compton
bridge then collapses to

```
ℏ  =  m_e · R_MID · c              (equivalently  m_e = f_closure · ℏ / (ΔR·c))
```

That anchor need not be a particle mass: it is **relocatable to the
invariant bulk separation** `ΔR = R_OUTER − R_INNER` (PR #53,
`delta_r_scale_modulus_probe`), a cosmologically fixed length (the
throat is a static bound vacuole, decoupled from Hubble flow), with
`f_closure = ΔR/R_MID = 0.52`. The chain
**imposed `R_MID` → invariant geometric length `ΔR` → finite-self-energy
equilibrium** has each step more physical (PRs #55–#58):
`self_consistent_throat_radius_probe` recasts `R*` as a stable
equilibrium `E(R) = A/R + B·R²` of EM repulsion vs cohesion (`U_EM/(mc²) = α/2`,
no UV divergence); `cohesive_tension_derivation_probe` derives
`B = 4πσ` as the throat brane tension (the unique `R²` power by
power-counting); `brane_tension_tuning_probe` sharpens the bulk-gravity
relation to the **exact** RS fine-tuning `λ_crit = √(6|Λ₅|)/κ₅²`
(dimensionless factor √6, the flat / static-throat condition); and
`pair_production_threshold_probe` asserts `2 m_e c²` as the pair threshold
(one Hopf charge per throat → C-conjugate throat–antithroat pair). That
threshold is inserted electron-pair kinematics, not derived: twice the
implemented energy minimum is `(3α/2) m_e c² ≈ 0.0056 MeV`, not `1.022 MeV`
(see the validation table below).

**Scaffold status:** four of five mismatch terms (B1, B2, B3, B5) closed;
B4 audited as irreducible-by-dimensional-necessity. Full ledger:
`docs/bam_scaffold_status.md`. Release note:
`docs/scaffold_closure_release_note.md`.

**Reproduce in seconds:**

```bash
python -m experiments.closure_ledger.maslov_dimensional_bridge_probe
# Verdict: B4_IRREDUCIBLE — scale-free invariance verified.
```

## Why progress is possible beyond Wheeler's geometrodynamics

Wheeler's original geometrodynamic programme had the right *instinct*
— that what we call "matter" should ultimately be a property of
spacetime itself — but it stalled in the 1960s and 70s for a concrete
reason: it lacked the **global / topological machinery** needed to
turn that instinct into a quantitative spectrum.  The continuum
Einstein equations alone do not pick out discrete spectra; they
admit far too many solutions.  Wheeler's "charge without charge" and
"mass without mass" remained slogans precisely because there was no
mechanism to make them *count* anything.

The line continued here is concrete: discreteness arises from three
independent topological/geometric channels, all of which can be
written down explicitly and integrated numerically.

1. **Antipodal S³ closure.**  Compactifying the spatial slice as
   S³ replaces the open continuum with a closed cavity, so any
   field that closes on itself does so over a great circle of fixed
   length 2π.  Resonance on a closed cavity is intrinsically
   discrete.  The great-circle length `2π` is exact.  Using it as
   `action_base`, and setting the τ uplift to `4β = 100·(2π)`, are
   modelling choices: the integer 100 was selected to match the τ
   mass and is not a topological invariant.
2. **Non-orientable throat/shell spectra.**  A wormhole throat
   that is non-orientable carries a Z₂ partition class (`p = ±`)
   which is a real topological label, not a continuous parameter.
   The transport used at the throat is `T = iσ_y`, the lift of the
   base antipode composed with fibre reversal (`embedding/transport.py`;
   it preserves the orientation of S³, and no orientation-reversing
   isometry preserves the Hopf fibration).  T² = −I is the 4π
   periodicity of spinors; the
   partition splitting drives every mass-ordering inversion in the
   shelled sector (the m_u < m_d but m_c > m_s pattern).  The
   identification of this lift with a physical spin-½ mouth is
   conditional on the antipodal quotient construction.
3. **Uniform bulk distance from outer to inner.**  The throat
   confines a radial coordinate to the finite shell `[R_INNER,
   R_OUTER]` (geometric units; throat at `R_MID = 1`).  In tortoise
   coordinates this becomes a finite interval with regular
   boundary conditions, which produces a discrete eigenmode
   spectrum (`tangherlini.radial.solve_radial_modes`) — bound
   modes `u_{l,n}(r*)` with frequencies `ω(l,n)`.  The interval is
   finite because a wall is placed at `r = 1 + 5e-4`; the horizon
   itself is at infinite tortoise distance.  The spectrum depends on
   that chosen offset and has no limit as it goes to zero.

What was missing in Wheeler's day, and what this package
explores, is how these three channels **compose**.
The lepton ladder is a "minimal closure" spectrum where channel 1
(S³ closure) dominates: each lepton mass scales with its global
pass-count winding `β·k²` on a nearly bare closure skeleton, locked
by `4β_lepton = 100·(2π)`.  The quark ladder (added in this work)
is a "shell-coupled closure" spectrum where channel 1 picks up the
heaviest shell only and channels 2 and 3 — partition asymmetry on
the throat and bulk-mode coupling — determine the lighter shells.
Three fitted quark-sector parameters lie within 1% of quantities from
`tangherlini.radial.solve_radial_modes` and
`tangherlini.alpha_q.derive_alpha_q` at the default wall offset.  Two of
the three change by a factor of seven to ten when that offset is varied, so
these are near matches at one chosen value and not derivations
(see the [December 2026 audit](docs/audits/2026-12-21_repository_audit.md)).

This is what allows progress: the right machinery for *quantitative*
geometrodynamics exists, it is just not the differential-geometric
machinery Wheeler had at hand.  Antipodal closure on a compact 3-space,
non-orientable throat topology, and bulk-mode confinement are each
old and individually well understood; what is new here is putting
them together.  Models built from them fit the charged-lepton masses
to about 0.1% and four quark masses to ~1.6%.  Both ladders are fits:
they have at least as many adjusted numbers as masses reproduced.

## What the Code Validates

| Claim | Status | Evidence |
|-------|--------|----------|
| Charge quantisation from topology | **Verified** | c₁ = 1 to < 1e-9 error |
| Spin-½ from Hopf holonomy | **Demonstrated** | SU(2) sign-flip at 2π, illustrative |
| Coulomb solver with a throat-slope source | **Solver verified; charge is an input** | The BVP reproduces `Q/r` to rel_err < 3e-9 for any `Q`. `Q` is the wall slope of the `l = 1` mode, which now converges in the grid but depends on the wall offset and on the unit-maximum normalisation |
| Two-throat Coulomb force on S³ (finite separation) | **Demonstrated** | S³ Green response → V ∝ 1/r, F ∝ 1/r² (flat limit); F ∝ 1/sin²ψ on S³; Gauss law exact (`two_throat_coulomb_probe`) |
| α_q wall-slope ratios | **Computed at a chosen wall offset** | Chebyshev derivative at the actual wall. `α_q(5)/α_q(1) = 1.2939` at offset 5e-4, 1.2607 at 1e-4, 1.2129 at 1e-5 |
| Möbius half-integer spectrum | **Verified** | Numerical vs analytic < 5% |
| Meson energy conservation | **Verified** | Drift < 1% over test window |
| Bridge nucleation / string breaking | **Verified** | Correct daughter topology |
| Hayward metric from throat density | **Conditional static construction** | The prescribed density produces the Hayward profile; formation, a covariant focus action and dynamical regularity are uncomputed. |
| de Sitter EOS from Einstein eqs | **Conditional stress identity** | `p_r=-rho` for the supplied metric ansatz; full de Sitter isotropy is a core limit, not a dynamical matter law. |
| SEC violation for regularity | **Energy-condition diagnostic** | SEC violation is measured for the chosen core; the Penrose trapped-surface theorem uses null convergence and global hypotheses, not SEC alone. |
| Singularity avoidance (Hayward core) | **Conditional static construction** | K(0) = 24/l⁴ for the assumed core model; bounded curvature alone does not prove complete nonsingular event evolution. See the antipodal regularity specification. |
| Geodesic completeness | **Not established** | `integrate_radial_geodesic` reports observed outcomes (turning point, floor reached, time limit, solver failure) with the first-integral residual. A regular center can be crossed with nonzero speed, and none of these outcomes proves completeness without a separate extension argument. |
| BH entropy from throat counting | **Consistent** | S_throat matches S_BH by construction (N set from area law) |
| Charge without charge (BH) | **Modeled** | Net Q from orientation sum, Q/N → 0 for large M |
| First law dM = T dS | **Checked** | Residual < 5%, Schwarzschild limit only |
| T from collective modes | **Calibrated consistency check** | `ω₀ = 1/(4M)` is set by requiring the Schwarzschild Hawking temperature, and the mode factor cancels. The < 1% agreement with surface gravity for M ≥ 3 measures the Hayward correction only |
| Core scale l ≈ Planck | **Follows from inputs** | `l = 2M/√N ≈ 0.47 l_P` for the assumed density profile, with `N` set from the area law |
| Schwarzschild recovery | **Verified** | Hayward → Schwarzschild as l → 0 |
| Two-horizon structure | **Verified** | Inner + outer horizons for 0 < l < l_crit |
| Singlet from throat transport | **Constructed** | T=iσ_y → |Ψ⟩ built from transport; E(a,b) = −cos(a−b) |
| T = iσ_y from Hopf fibration | **Derived; orientation claim corrected** | Base antipode composed with fibre reversal; it *preserves* the orientation of S³ (det = +1). The identification with a physical mouth transition is conditional on the antipodal quotient (PR #279) |
| Bell phases from Hopf holonomy | **Conditional geometric calculation** | Connection/transport phases for the chosen bundle and detector map; does not select outcome probabilities. |
| History closure → E = −cos(a−b) | **Conditional readout result** | SU(2) amplitudes, squared-modulus weights and closure rules reproduce the singlet result; those readout rules remain inputs. |
| History no-signaling | **Verified within supplied readout** | Half-valued marginals from the enumerated branch probabilities; no theorem for arbitrary dynamical focus laws. |
| History conservation | **Verified** | Charge balance exact for Bell and transaction histories |
| Bulk identity Bell (kinematic) | **Conditional singlet calculation** | Tensor-product state, spin projectors and amplitude-squared probabilities reproduce E(a,b); the probability map is not derived from topology alone. |
| CHSH S = 2√2 (topological) | **Conditional Hilbert/readout result** | Correct under the supplied singlet/Born rule; binary outcomes and no-signaling alone do not impose this bound. See the [readout countercontrol](docs/historical_foundation_claims_audit.md#readout-countercontrol-for-the-bell-claim). |
| No-signaling | **Conditional singlet marginal identity** | Marginals are half under the supplied probabilities; the evolving BAM focus law has not established this property. |
| Cavity detector-conditioned dynamics | **Dynamical** | Derived Hopf phases drive cavity ODE; packets fire on 0/π branches |
| Cavity persistent memory | **Verified** | Energy persists between steps; slow ring-down |
| Green kernel derivative | **Fixed** | Now matches analytic dG/dψ to < 10⁻⁴ |
| Lepton mass ladder (e, μ, τ) | **Fitted** | 0.04% (μ) and 0.12% (τ), with the resistance solved from the observed μ/e. Using the geometric values proposed for transport, pinhole and resistance gives **+16.0%** and **+16.4%**. The locked block fits 40 of 40 random mass pairs. See the [audit](docs/audits/2026-12-21_repository_audit.md) |
| S³ action base `action_base = 2π` | **Chosen** | The great-circle length is exact; its use as the action base is a model choice (`d ln m_μ/d ln action_base ≈ −31`) |
| k=5 uplift `4β = 200π` (100 × 2π) | **Chosen integer** | The τ mass selects 100 among integer multiples of 2π |
| Closure cycle integer-quantised in 2π | **Verified** | `(N_e, N_μ, N_τ) = (3, 6, 109)` from antipodal + Hopf-throat + radial BS + τ-uplift |
| R_OUTER selected by cross-species fixed point | **REOPENED (PR #271)** | The bisection agreement was computed with the pre-#271 radial operator. The lepton observables do **not** currently select a unique `R_OUTER`: the locked Hamiltonian discards `r_outer` and sees only `γ`, so the two corrected `γ = 22.5` roots (`1.24614`, `1.26788`) give **bit-identical** masses. See `docs/scalar_operator_audit.md` |
| Pinhole γ ≈ Σ V_max[1..5] on Chebyshev grid | **REOPENED (PR #271)** | Under the corrected scalar operator the residual improves to −0.75 %, but `d ln m_μ/d ln γ = −17.5` at the lock makes that a **measured 15.2 %** muon error (linearised 14.0 %), and no channel set at `R = 1.26` lands near 22.5. `γ = 22.5` is required by the locked surrogate; its **geometric derivation is reopened**. The `9 %` first published here was a generic half-percent illustration misapplied to the actual residual — corrected in `docs/quark_residual_reaudit.md`. See `docs/scalar_operator_audit.md` |
| Lepton transport ≈ 8π = 4·(2π) | **Near match, not a derivation** | +0.13% off the locked 25.1, but `d ln m_μ/d ln transport = +57`, so using 8π shifts μ by **+8.0%** and τ by +8.2% |
| Lepton resistance ≈ 7π / 100 | **Near match, not a derivation** | +0.94% off the locked 0.2179, which was solved from the observed μ/e. Using 7π/100 shifts μ by **−6.4%**. The earlier `R_OUTER` selector is superseded (PR #272); see `docs/quark_residual_reaudit.md` |
| Inner cutoff `ε = resistance / k_5⁴` | **Rejected by its own probe** | With the PR #271 operator `inner_boundary_derivation_probe` misses by 0.14%, outside its 0.1% tolerance, and returns "Negative result". The published 0.04% used the superseded operator |
| Closure-quantum ledger closes modulo m_e | **PARTIALLY REOPENED (PR #271)** | The `2π`-quantised entries stand. The `pinhole γ` entry does not: its geometric derivation is reopened, so the ledger no longer reduces **every** dimensionless parameter to closure quanta. See `docs/scalar_operator_audit.md` |
| `D = 5` scalar quasinormal frequency (`ℓ = 1`) | **Settled against published values (PR #274)** | `ω = 1.01601691 − 0.36232802i` from Matyjasek 2021 (continued fractions + Hill determinants, arXiv:2107.04815). An independent characteristic evolution here reproduces it to `0.018%` in damping. This **confirms PR #270's Kerr–Schild code (`0.005%`) and excludes its tortoise damping (`27.1%` off)** — #270's own prime suspect was the wrong code. No autopsy: neither #270 code was landed. See `docs/ringdown_cross_validation.md` |
| Self-convergence as an error bar | **REFUTED BY MEASUREMENT (PR #274)** | This round's own step-size study gave a last successive difference of `4.0e-5` while the true error against the published value is `1.1e-4` — **2.7× larger**, with `h = 0.05` closer than `h = 0.025`. Self-convergence estimates only the error component tied to the refinement parameter. The missing component *is* findable internally — varying the extraction window, observer radius and `t_max` gives a band `3.6×` the step-refinement difference — so the external reference supplies the **anchor**, not the discovery |
| Negative-coupling EGB keeps the throat open | **NO — THE CLASSICAL FIELD EQUATIONS CLOSE IT** | `α_GB` is a **coupling constant**, so it acts outside too. There `R_kk = +3/R²` (ordinary matter, not flare-out), giving `8πG₅T_kk^ext = 3(R²+4α)/R⁴ ≥ 0 ⟺ α ≥ −R²/4` — the *same number* as the throat's bound, pointing the **other way**. Not a coincidence: both share the bracket `1 + 4αμ/f⁴`, and `μ/f⁴ = 1/R²` on both sides of the seam (the P2 continuity), so it must vanish exactly. A 4001-point scan leaves a surviving set of width `0.0e+00`. At that coupling the throat matter is **not** exotic (NEC, WEC, DEC all hold) and the exterior takes vacuum form `w = −1` — so what closes the branch is the **classical linearised operator** — a PDE statement, not a quantum one. Linearising on this product background gives the principal symbol `P = C_t ω² + C_s κ²` with `C_t = −½(1 + 4α/R²)` and `C_s = +½` (the quadratic form measured off-axis to `2.7e-7`, not assumed). `C_t` vanishes exactly there while `C_s` is untouched, so `P` drops from degree 2 to degree 0 in `ω`: **the system stops being an evolution equation.** Before that, on the whole interval `−R²/4 < α < 0`, it stays hyperbolic but `c² = 1/(1+4α/R²) > 1` puts the tensor cone outside the metric null cone — a causality failure, distinct from the endpoint's ill-posedness. **A source action, the scalar/vector sectors, dilatonic `α(φ)L_GB` and `f(R)` untested** |
| Gauss–Bonnet slows the breathing neck | **NO on the matched neck** | `Ω² = (n−2)/(b²+4α)`, so the neutral response `n = 2` and the static tension do not depend on `α`. The shear waves at the centre have time coefficients `1 + 4α/b²` and `1 − 4α/b²`, so wave evolution needs `\|α\| < b²/4`. Then a stable neck has `Ω² > (n−2)/(2b²)` and the null energy condition fails. For a neck flaring over length `L` the bound is `Ω² > (n−2)/(b²+L²)`. Support with second derivatives of the metric is untested. See `docs/egb_neck_breathing.md` |
| The gauge holonomy of a rigid handle is a throat detector | **NOT SHOWN — registered test unresolved** | H1 failed even with the background held by hand: `E = 0.48, 0.43`. A weak held contact reads the right vector (overlap above 0.99) with a relative action error of 22% and 35%, mostly gain. With a background that obeys its own wave equation the overlap is at most 0.15 and the antilinear amplitude is 0.3 of the linear one. Only the harmonic gauge mode is kept; the local Gauss constraint is not solved. The mode does not exist with the Alice lift. [`holonomy_detector.md`](docs/holonomy_detector.md) |
| A neutral field and a flux that cannot radiate make the holonomy a detector | **FINITE TRANSFER, ACCURACY TARGET MISSED — registered test unresolved** | With `Z(φ)F²` the spherical Gauss law is solved exactly. Weak contacts read the target with overlap above 0.99 and relative action error `0.12, 0.11, 0.09`. At `Θ = π/4` (50% requested) the detector gains 22% of the target packet's action at `N = 8` and 24% at `N = 16`, matched by the field's loss, but the worst-case error is at least `0.66` however the transfer is split. With perfectly timed returns the same contacts would reach `0.01`. Longer contacts move 46% with error `0.16` (exploratory, searched frequency shift). Without the supplied source that balances `Φ²`, 17%, 20% and 29% still move (exploratory). `Z`, the charges and their motion and the frequency are supplied. The net external work is 28, −16 and −1.7 times the detector's energy gain at `N = 8`, at `N = 16` and for the longer contact. All seven predictions passed; gate G1 failed because its reference was too coarse. Only `k = 0` is tested. [`flux_detector.md`](docs/flux_detector.md) |
| Charges that move by themselves work the detector | **YES IN A RIGID MODEL — five of seven registered predictions failed as written, three in the registered code** | The Hamiltonian is closed: waves of both parities, loop flux, holonomy and every shell of charge. For `J = 0.03 b³` the detector holds `0.978, 0.983, 0.978` of the action after 78, 110 and 169 contacts at `a = 0.12, 0.10, 0.08`. At `J = b³` total energy closes to `4e-4`, `2e-4` and `1.5e-3` of the detector's gain. The limit was `1e-3`, and half the time step gives `3e-4` at `a = 0.08`. The clouds gain 1.19 to 1.24 times as much as the detector, and 0.1 goes into even waves. The code of P2 subtracts the run without a packet and the code of P6 delays the packet by half a return instead of a quarter. Both pass in that form and fail as written. P3, P4 and P5 failed because the clouds have mass (`γ = 100`, and 5 for P5). At `γ = 5` a shift between them grows by 11 to 14% per contact, and they fill the detector with their own energy. With `γ = 1000` P3 and P4 follow the calculation (exploratory). `Z`, the detector's frequency, the charges, their mass and an even start are supplied. The exchange is reversible. Gravity is not included. At the Kaluza–Klein coupling the energy in the neck would have a gravitational radius of 2.1 to 2.4 `b` (estimate). [`charge_clock.md`](docs/charge_clock.md) |
| The neck can carry the charges that work the detector | **YES IN A MODEL WITH AN ASSUMED SUPPORT — two registered tests, all predictions passed** | Two light-like beams fill the handle. At the Kaluza–Klein coupling the energy inside the neck has `r² = 0.06` to `0.13 b²`. The timing fixes this weight: the beams' gravity delays them until they return with the two lowest odd waves. The first model leaves out the gravity of the difference between the beams and gives shares of `0.980, 0.976, 0.969` at `a = 0.24, 0.21, 0.18`. The second includes it. The neck slides, and the outcome depends on how fast the support's tension falls with the radius. For `radius⁻²` the beams break up in the fourth round trip. For `radius⁻⁶` and `radius⁻¹⁵` the packet loses 0.94 to 0.98 of its action at `a = 0.26, 0.22, 0.19`, and the detector responds strongly. Its own reading is 0.65 to 1.13 of the packet's action. That is not an exact share: the beams take part in its motion, and finer shells change it by up to 0.26. The calculated threshold is `radius⁻⁴·¹`, but powers near 5 and from 7 to 10 fail as well (exploratory). The support (with a thin layer at each mouth), nearly massless charges, their energy, the detector's frequency and the even start are supplied. The exchange is reversible. [`light_beams.md`](docs/light_beams.md) |
| The neck's support follows from an action | **YES ON A MIRROR NECK, NOT FOUND FOR A PASSAGE — registered test, all predictions passed, transfer corrected later** | If net energy passes the neck, the support has to push back harder than gravity pulls (`k > 1`). A ghost scalar gives `1/2` exactly, a negative fluid with a radial flux `0.82` to `0.92`, and a brane of negative tension with a radial flux less than 1 (calculated). No net energy passes a mirror neck, so it cannot slide. That brane and flux hold it open. With the radius, beams, waves and detector all moving, the detector ends with `0.983, 0.994, 0.991` of the action for `J = 0.01 b³`. For `0.3 b³` it ends with `0.28` to `0.75`, because a full detector widens the neck and falls out of step. A detector tuned 0.18 to 0.26% higher ends with `0.93` to `0.98` (exploratory). **Found later:** the energy of the detector's restoring force has no weight in these runs, and that breaks one of Einstein's equations. With a weight the shares are `0.853, 0.929, 0.941` for the small packet, below the limit of `0.95`. They are above `0.997` if the detector is tuned anew. For `0.3 b³` they are below `0.1`, and at most `0.155, 0.393, 0.815` in four new tunings (exploratory). The radius has a positive inertia, and on an empty neck it is stable for `q² > b⁴/3`. On an empty neck in flat space no growing mode was found in the registered window for the mirror (scalar degree 2 to 9, vector degree 2 to 6), while BAM's antipodal neck has growing ones of degree 3, 5 and 7. Whether a neck with beams keeps its shape during the exchange is open. The brane, two Maxwell fields, massless charges, the beams' energy and the detector's frequency are supplied, and the volume is held by assumption. This neck is no passage, so the negative result on a traversable throat stands. The exchange is reversible. [`neck_support.md`](docs/neck_support.md) |
| The neck works without a brane, beams or charges | **YES IN A MODEL WITH SUPPLIED FIELDS — registered test, all gates and predictions passed** | An extra circle closes smoothly at the neck, and a three-form flux with `q²/b⁴ = 0.44, 0.58, 0.72` holds it open. All matter has positive energy. The same static flux couples a scalar wave to a massive vector, whose lowest swing is bound to the neck by gravity and is the detector. It ends with `0.996, 0.992, 0.974` of the action for `J = 0.01 b³` and with `0.916, 0.951, 0.956` for `b³` (phase 0). One exchange takes 3.7 to 10.6 round trips, and the total energy is constant to `4e-9`. Four of Einstein's equations hold along the runs within 0.3%. For the empty neck in flat space, 50 cases per flux (degree 0 to 9 on the sphere, 0 to 4 waves around the circle) have no growing shape. This covers BAM's antipodal neck, which here means `(θ, Ω) ~ (θ + π, −Ω)`. The circle has the radius 1.3 to 1.8 `b`, and in BAM's version the lowest waves of odd degree have the frequencies 12, 8 and 5 instead of 5/2. Necks A and B are only metastable: with enough energy they open (exploratory). The scalar and its mass term, the vector and its tuned mass, and the coupling are supplied, only the coupling's strength is that of the type IIB axion. The volume is held by assumption. Nothing gets through, and the exchange is reversible. [`smooth_neck.md`](docs/smooth_neck.md) |
| The neck keeps the action of a wave without an outside agent | **YES FOR A PREPARED PACKET AND FOR A WHILE, IN A MODEL WHOSE EMPTY VOLUME IS BALANCED BY ASSUMPTION — registered test, all gates and predictions passed** | The size of the closed space is a variable of its own, and Einstein's constraint sets its speed. With a packet in it a balanced volume cannot be at rest, and I choose that it grows. Then the lowest wave passes the detector's frequency once. The packet starts as the common swing of wave and detector that is mostly this wave. While the size goes from 1.8 to 2, the common swing that is mostly the detector has at least `0.996, 0.997, 0.994` of the action for `J = 0.1 b³`, and at least `0.895, 0.944, 0.909` for `b³`. The detector alone has at least `0.982, 0.974, 0.941` of `0.1 b³`. If the wave starts alone, with an empty detector, the two shares of `0.1 b³` are at least `0.972, 0.944, 0.874` and `0.942, 0.880, 0.737` (exploratory). For small packets with the registered start the share follows the formula of Landau and Zener within `0.027`. A mass of the vector that is 10% smaller or larger leaves at least `0.96` of `0.3 b³` from this start, and at least `0.77` from the wave alone (exploratory). In a volume at rest the neck's breathing does not keep the action on two wider necks: a fifth is back in the wave after 0.7 to 0.8 exchange times. The action is not kept for good. For `0.3 b³` the neck holds more than half for 21 to 29 exchange times, and then the next wave gets `0.976` to `0.990`. If the volume falls back, the first wave gets `0.973` to `0.986`. A packet of `0.1 b³` passes slowly enough on the smallest neck only if the balance holds within about `2·10⁻⁶` at every size. For this the cosmological constant in the hole has to end at its shell. If a small constant that is the same everywhere balances the volume at one size only, the neck keeps at least `0.706, 0.948, 0.919` of a wave with `0.1 b³`, for a mass 10% below the tuned one (exploratory). The balance, the size of the circle, the direction of growth and equal halves of the closed space are assumed. The fields, their coupling and the dust around the necks are supplied. A field wound around the volume has the right energy density. Without gravity and necks its only unstable shapes are the five of degree 1, and `n(−x) = −n(x)` excludes them. It cannot replace the dust. [`kept_action.md`](docs/kept_action.md) |
| Two magnetic fluxes hold a closed space with two necks at rest, without dust | **YES, BUT NOT FOR LONG ON THE THREE NECKS TESTED: ONE CHANGE GROWS, MOSTLY THE SIZE OF THE EXTRA CIRCLE — registered test, all gates and predictions passed** | Two fluxes, a field that follows the position on the sphere and one cosmological constant follow from one action in six dimensions. On three necks the space at rest exists, and one neck in flat space gives the strengths beforehand: the second flux `P²` within 5%, `Λ` within 1%. All small changes of the metric, both fluxes and this field were calculated at once, for `k = 0` to `8` on the sphere and `m = 0` to `4` around the circle. All `1314` false changes that come from the choice of coordinates were found and taken out. Six real changes grow. BAM's antipodal rule, with charge conjugation for the second flux, excludes five of them: the odd one with `k = 0`, and four even ones with `k = 1`. This holds with and without half a turn of the circle. The last one has the rates `0.0449, 0.0656, 0.0975` in units of the volume's radius. In it the circle grows by 5.0 to 5.3% if the volume's radius grows by 1%. The review found a narrow range without growth that the rule allows, for `b = 0.1` at `q²/b⁴` from `0.54546` to `0.54554`. Without the rule five changes grow there. Another space at rest with almost the same fluxes has a circle that is only 0.009% longer, and there one change grows. A [subsequent test](docs/two_flux_krein.md) found that both slow modes in this range oscillate with opposite energies. A field whose phase runs once around the circle also leaves a window without growth. In it `P²/b⁴` is 0.33 to 0.54 of its value for one flat neck without this field, and the second flux supplies 45 to 68% of `ρ + p` along the circle. I checked this in six spaces, only for changes that keep the sphere and the circle round. The range and the window are exploratory. The fields are supplied, and their strengths have to fit each other. No wave is in this test. [`second_flux.md`](docs/second_flux.md) |
| The closed space keeps its shape if each neck carries a vortex | **YES FOR SMALL CHANGES AT REST, WITH BAM'S RULE, A SECOND FLUX INSIDE A WINDOW AND A FIELD THAT IS HEAVY ENOUGH — registered test, all gates and predictions passed, one gate only just** | A complex scalar whose phase runs once around the extra circle vanishes on both necks. It takes over a part of what the second flux does. The metric, both fluxes and both fields change at once, for `k = 0` to `8` on the sphere and `m = 0` to `4` around the circle, on three new spaces and on that of the later tests. Growth faster than `0.001` would have been seen, for oscillations up to the frequency 12. With BAM's rule nothing grows, with and without half a turn of the circle. Without it the necks fall towards each other (`k = 1`, four directions, rates `0.0769, 0.1355, 0.1816, 0.1106`), and on two of the spaces the second flux moves from one neck to the other. One neck in flat space gives the squared rate of the fall within 4.2%, without a fit. A wave with `m = 1` grows and is allowed if the field's mass times the circle's radius is below `√5`. This formula agrees on two registered and 16 exploratory spaces. The share of the second flux has to lie in a window, and it is supplied. In the later run in which the neck opens and collapses, the circle falls below that limit. A rough estimate leaves hardly any time for the wave at the equator, but nearer to the necks it does not exclude growth. So it is open if that collapse stays round. With other libraries and processor routines rounding failed one gate. A more precise second run passes it clearly, also there. No wave and no detector are in this test. [`vortex_shapes.md`](docs/vortex_shapes.md) |
| A closed space survives a wave packet inside it | **YES IF ITS TWO FLUXES ARE SET FOR THE PACKET AND ITS OWN VIBRATIONS TAKE LITTLE, FOR ROUND MOTION — a first registered test failed, a second one with the corrected rule passed** | A space survives if the logarithm of its circle changes by less than `0.2` for 100 exchange times. This is a statement about the space and not about the action in the packet. All couplings stay the same, and the two fluxes change by 2% at most, so that the space is at rest with the packet. In the first test six of seven spaces survived packets of `0.057` to `0.199 b³`, but one ran away after `8.6`, two of six gates failed, and there is no verdict. A fast round vibration of that space had taken the action. The corrected rule compares what the vibrations can take, `x`, with what the space tolerates, `t`. Both follow from the space at rest. In the second test nine of 13 new cases survived both packets, `0.023` to `0.201 b³`, and four ran away with both after `9.7` to `19.1`, all as predicted. Without a strong resonance the packet always has at least `0.85` of its action (exploratory), and in the second test the detector gets at least `0.943` of the initial action in each exchange. Three spaces with a strong resonance survive because they tolerate 2.8 to 6.4%, but there the packet gets down to `0.47`, `0.60` and `0.11` of its action. It comes back later, and at the end it is `0.74`, `0.63` and `0.17` (exploratory). Of the 15 cases that survived both packets in the two tests, 14 also survive 300 exchange times. One ran away after `178` and `201`, and another one after `388` and more than `430`, because two slow swings of the space amplify each other (exploratory). The rule does not cover this. The fluxes are set by hand. Only round motion was followed here. See `docs/loaded_space.md` |
| The loaded closed space keeps its shape | **YES FOR SMALL CHANGES AND 100 EXCHANGE TIMES, BUT THE REGISTERED VERDICT IS "PREDICTION FAILED" — all gates and three of four predictions passed** | All fields may change a little while the round space moves with the packet inside, on all 15 spaces that had survived their packets. Nine of them were new to this question. The largest factor of growth is `1.056` (limit `1.2`), and the part with the opposite frequency is `0.103` at most (limit `0.2`). The registered factor misses a part of the growth, and a safe upper limit for it is `1.149`. Two of the slowest bumps that BAM's rule allows need the frequency `3.99` or more together, and the packet offers `3.27` at most. When the space is shaken by hand with the right frequency, bumps grow at the predicted rate. The failed prediction was that nothing grows at rest. On the space K1 one change grew with the rate `42`, but it is not there on another grid. Four spaces were followed for 200 to 300 exchange times (exploratory). On three of them nothing grows. On K5 one vibration grows with itself, by about 10% in 300 exchange times, because a push of second order has the right frequency. On nine spaces no waves around the circle were followed. Large bumps are open. See `docs/loaded_shapes.md` |
| Gauss–Bonnet reopens the traversable throat | **NARROWED, NOT CLOSED** | Raychaudhuri is action-independent, so flare-out still forces `R_kk < 0`; only which tensor supplies it changes. But `H_kk/R_kk = 4(1−f′²)/f² = 4μ/f⁴ > 0` — the *same* Misner–Sharp `μ` that P2 showed continuous across the seam — so GB has the **same sign** as Einstein at every neck, and the lapse drops out exactly as in P4. So the matter NEC needs a **negative** coupling, and the heterotic `α′/8 > 0` fails hardest (`−393` → `−787`). A first draft claimed closure via "the expansion has broken down"; **withdrawn** — cubic Lovelock is identically zero in `D = 5`, so the tower already terminates at GB, and exact EGB is a complete theory. What replaces it is stronger: the NEC must hold *along* the throat, and `α = −b²/4` leaves `T_kk = −98.3` elsewhere. The mouth sets `f_m⁴/(4b²) = R²/4` **exactly**, so a global solution needs `√\|α\| ≥ R/2` — half the **bulk** radius. Validated by `H_ab ≡ 0` in `D = 4` for two non-vacuum metrics. **Negative-coupling EGB, dilatonic `α(φ)L_GB` and `f(R)` remain open** |
| A traversable BAM particle throat from existing fields | **NO — NEGATIVE RESULT** | The neck needs `8πG₅T_kk = −3/(R²sin⁴a)`, and every classical field the repository contains gives `T_kk ≥ 0`: minimal scalar, the GL throat-order `q` **that was introduced to represent the throat**, its potential (drops identically), Maxwell/KK, `Λ`, perfect fluid, 5D GWs, the wrap sign (holonomy transport, no stress tensor), and the projected Weyl stress (a 4D brane source, wrong equation). The one loophole — nonminimal coupling — needs `ξ > 1/2` while conformal gives `1−2ξ_c = D/(2(D−1)) > 0` in **every** dimension. Nonzero `K_ij` cannot rescue it either: `θ` is non-increasing, 0 turning points in 15 integrations. Five premises remain open (Gauss–Bonnet, ghost, quantum stress, horizon branch, reinterpretation) and none is refuted |
| The neck NEC price is an artefact of the lapse or symmetry | **NO — IT IS MORRIS–THORNE / HOCHBERG–VISSER IN 5D** | Re-derived from `θ` and Raychaudhuri alone, residual `1.1e-13`: `θ(0)=0`, `dθ/dλ=+3/b²`, so `R_kk=−3/b²`. Recovering a **known** theorem validates the finite-mouth construction — a second external anchor, deliberately not claimed as a discovery |
| The finite mouth's geometry | **FORCED — no free tube area, neck radius or length** | Given three inputs (`S³` = equator of a round `S⁴_R`; a **scalar-flat time-symmetric handle**, which does not follow from the first; and the mouth angle `a`), then `⁴R = 0` gives `f = √(s²+b²)` and Darmois matching fixes `b = R sin²a`, `S = R sin a cos a`, `L = R sin 2a`. Perturbing `b` by 5% at fixed areal radius leaves a `4.7e-3` slope error: no second matching pair. Seam is shell-free for the **ultrastatic** branch, `[h] = [K] = 0`, Misner–Sharp continuous; the vacuum branch does *not* match the same exterior (`K^t_t = −tan(a)/R`). See `docs/finite_mouth_prereg.md` |
| Traversability at a finite mouth | **NEC violation at the neck, for EVERY smooth lapse** | `ρ ≡ 0` for any lapse, and the lapse enters `p_s` only via `3f′N′/(fN)` where `f′(0) = 0` — so `8πG₅(ρ+p_s)\|₀ = −3/(R²sin⁴a)` needing **no** reflection symmetry. Seven hostile lapses (asymmetric, oscillating, exponential, nearly-null) give the identical value. The only escape is `N(0) = 0`, the Tangherlini horizon: **the vacuum and traversable branches are one spatial geometry with two lapses** |
| BAM's cross-mouth exchange rule | **Relocated, priced, and driven end to end (PR #276)** | `handshake.py` imposes no causal support at all (`geo4` is a spatial angle; `Particle4` has no time). `network.py` (PR #216) does better — an MTY clock offset with everything forward in local time — but supplies no geometry. Supplying it and wiring it in: traversability costs `−3/(16G₅a)` exactly, and `network.py`'s own `Λ` is now driven by a derived `T_ℓ(ω)`. See `docs/traversable_throat.md` |
| One clock offset closes the BAM loop | **YES, AT `ω = 1.4617` — and the verdict is gauge dependent (PR #276)** | Eliminating `Δ` gives the branch-free `Ψ_ℓ = θ_ℓ − ωθ_ℓ′ = 2πn`. `ConjugatePair` **asserts** the two mouths carry opposite orientations, so `η_topo = −1` for a scalar, not the `+1` a first draft chose — that shifts `Ψ` by `π` and a root appears, stable to `1.0e-6` under `edge`/`steps`/`fd` refinement. But `Ψ` sweeps only `3.9676 < 2π`, so a constant rephasing of the Jost basis can create or remove it: **neither answer is a property of the geometry alone**. Invariant instead: `dΨ/dω = −ωθ″` and the total variation |
| The `1/ω` closure tail proves no finite root | **NO — IT CONSTRAINS THE TAIL ONLY (PR #276)** | `ω(Ψ − arg η_topo) → −(π/a)[ℓ(ℓ+2)+9/8] = −9π/8` to `0.10 %` by `ω = 20`. The constant must be subtracted or `ωΨ` diverges — invisible at `η_topo = +1`. So `Ψ → π`, the *furthest* a phase can be from a branch: the loop is **least** closed in the UV, and `ω = 1.4617` is a crossing on the way there |
| Advanced legs and ER non-traversability | **An advanced leg alone changes nothing (PR #276)** | `supp G_ret ⊂ J⁺(s)`, `supp G_adv ⊂ J⁻(d)` ⟹ a nonzero product forces `d ∈ J⁺(s)`. So `d ∉ J⁺(s)` kills the transactional product for **every** intermediate event, and a symmetrized `G_sym` gives another zero |
| `D = 5` outer→inner transfer kernel | **Delivered, and NOT rigid (PR #275)** | `K_ℓ(t) = δ(t) + K_ℓ^reg(t)` with `∫K_reg dt = −1` **exactly** (sum rule from `T(0) = 0`) and `∫\|K_reg\| dt = 2.03` against the `δ`'s `1` (converged to 3 s.f.; measured sum `−0.999996`). The result is analytic: `T(∞) = 1` while `T(0) = 0` forces it. A static signal is blocked completely, entirely by the memory term. Gates: causality `~1e-6` (bounds **acausal** artefacts only, not total error), unitarity `6.3e-13`, ringdown matching the external published value. Cross-checked against PR #274's characteristic null-grid march — a different propagation algorithm on the same operator — to `0.73%`. See `docs/transfer_kernel.md` |
| Exact `D = 5` barrier constants | **Derived (PR #275)** | At `ℓ = 1` the peak is `V_max = 100/81` at `r² = 9/5` **exactly** — the only rational `ℓ`. And `∫V_ℓ dr* = ℓ(ℓ+2) + 3/2` exactly for all `ℓ`, giving the kernel's closed-form high-frequency phase `c_ℓ = (ℓ(ℓ+2)+3/2)/2`, `c₁ = 9/4` |
| Frequency-domain QNM shooting in real `r` | **Cannot settle it (PR #274)** | Reproduced #270's non-convergence rather than fixing it: the root moves with every knob because for `Im ω < 0` the outgoing piece grows like `e^{\|Im ω\|R}` and swamps the coefficient being zeroed. Sixth-order WKB by finite differences also **diverges** under refinement (`9.0 → 18.6 → 623`) |
| Quark mass ladder (u, d, s, c, b, t) | **Fitted** | 1.6% max rel err on s, c, b, t with d-anchor, four shell-index axioms, and one phenomenological β |
| Quark CKM / flavor-CP realization (v4) | **Locally flexible realization, NOT a prediction (PR #273)** | `rank K = 4` where `K = J_F ker(J_M)`: the mass-preserving parameter freedom spans the *entire* physical flavor space, so the CKM agreement is not evidence for the Hamiltonian. Zero left-null vectors ⟹ no predicted relation. Holding the derived `φ_h = π/k₅` fixed leaves rank 4. See `docs/flavor_identifiability.md` |
| Quark mass-response rank (v3) | **Measured (PR #272)** | `rank J = 4` over the four fitted masses, so the masses constrain four directions of the parameter space. The PR #271 operator correction moves the derived knobs with cosine `+0.873` toward the residual the earlier values left. See `docs/quark_response_jacobian.md` |
| Complex structure of the free bulk field | **Derived for a conformal scalar on static R × S⁴** | Half-period evolution read at the antipode equals `i` on every positive-frequency mode, and its symplectic norm is positive. Fails for minimal coupling and with interactions; approximate on a finite handle. ħ and the Born rule are not supplied. See `docs/antipodal_complex_structure.md` |
| Spaces that allow the exact antipodal rule | **Proved for smooth closed spaces, given the rule** | The fundamental group is finite, so no handle; with first arrival at half a period the space is the standard smooth S⁴. If no metric has scalar curvature R ≥ 0, every static conformal field has a growing mode. See `docs/antipodal_geometry_selection.md` |
| Classical detector response with the one-particle weight | **Shown for a supplied antipodal detector** | Two contacts, at x and at −x half a period later, read both quadratures; many weak pairs, or three suitably weighted contacts, give the response `sin²Θ·\|⟨v,f⟩\|²/⟨v,v⟩`. Fails without the antipode. No discrete events, probabilities or ħ. See `docs/antipodal_detector.md` |
| Closure measure on a closed Bell history | **Conditional** | The coarea density is derived only after a conditioning variable is chosen, and that choice is not fixed by the closure set (Borel's paradox). See `docs/closure_measurement_dependence.md` |
| Quark v4 counting: "+3 parameters, +5 independent observables, net +2" | **REFUTED (PR #273)** | A unitary 3×3 CKM has exactly **four** physical parameters, so "+5 independent" exceeds the ceiling. Measured calibration dimension of the v4 additions (`φ_h` fixed) = **4**; net surplus **≤ 0**. The six diagonal-shift symbols measure flavor rank 2+2, not 3+3 — the trace of each triple is an exact CKM gauge |
| Quark shell-index axioms (ε, η, χ, phase) | **Geometric** | All four expressible in `k_5 = 5` only: `(1−1/k_5², k_5, (k_5−1)·k_5, 0)` |
| Quark residual sector (transport, pinhole, resistance) | **Near matches at one wall offset** | The three rows below hold at offset 5e-4. Substituted together they raise the ladder error from 1.6% to 3.8% there, to 23% at 1e-4 and to 40% at 2e-3. PR #271 moved all three toward the lock; see `docs/quark_residual_reaudit.md` |
| Quark pinhole ≈ `Σ V(l=1..5)` at the outer wall | **Near match** | `−1.09%` (legacy) → **`+0.36%`** off the fitted 22.25. The true barrier peaks lie at r = 1.34 to 1.40, outside `R_OUTER = 1.26`, and sum to 23.63 |
| Quark transport ≈ `mean ⟨u_l\|V_{l'}−V_l\|u_{l'}⟩` | **Near match at one wall offset** | `+0.88%` (legacy) → **`+0.70%`** off the fitted 0.54. Runs from 0.978 at offset 2e-3 to 0.135 at 1e-5 |
| Quark resistance ≈ `transport · ln(α_q(5)/α_q(1))` | **Near match at one wall offset** | **`+0.09%`** off the fitted 0.14 with the converged wall slope (`−0.02%` with the earlier slope fit). Runs from 0.258 to 0.026 over the same offsets |
| The near-match residuals **reproduce** the quark ladder | **NOT ESTABLISHED (PR #272)** | Never established under *either* operator: substituted into the locked Hamiltonian with nothing retuned, the derived triples give `3.44%` (legacy) and `3.78%` (corrected) against the fitted lock's `1.61%`. Per-knob agreement is not ladder agreement; the legacy triple's errors merely cancel better. See `docs/quark_residual_reaudit.md` |
| `R_OUTER = 1.26` bracketed by the lepton and quark sectors | **New, and weak (PR #272)** | Legacy puts 1.26 *outside* the bracket the two sectors define (both demand more: 1.2723, 1.2874); corrected **straddles** it (1.2564, 1.2679), with 1.26 at 31% across a 0.91% window. Suggestive — a 0.91% bracket admits anything inside it — and **not** the single-sector fixed point PR #271 reopened |
| Quark winding β = N·π/2 with N=466 | **Phenomenological (scope sharpened)** | `N = 2·n_part`, parity (Z₂) topological; `n_part = 233` is fit compensator absorbing the inter-generation hierarchy — diagnosed as **dynamical** (irregular, neither power-law like leptons nor exponential like neutrinos), and specifically the **flavor puzzle**: quark mass ratios are RG-invariant ⟹ not `α_s` running but the (irregular) Yukawa couplings, which overflow the geometric shell capacity (`quark_beta_*` probes, PRs #76, #80, #97, #98) |
| Compton antipodal kinematics | **Verified** | Closure-compatible: front + back-mouth 4-momentum conservation under (E, **p**) → (E, −**p**); inter-mouth γ skew vanishes identically; throat-pinch skew is recoil-induced `O(ω²/m²)` |
| Compton S³-propagator pole `1/(s−m²)` | **Verified** | S³ Green function `G(ψ) ∼ 1/ψ` with `ψ ∝ s−m²` reproduces QED propagator pole; fitted exponent 1.0002 across five ω-decades |
| Thomson `(1+cos²θ)` angular factor | **Derived** | Polarization-summed BAM amplitude reproduces Klein-Nishina at ω → 0 from transverse photon polarisations on the tangent bundle |
| Compton vertex coupling `γ = −3/2` at O(ω/m) | **Derived** | Exact analytic solution to the 4-equation linear system in {1, c, c², c³} basis; clean rational coefficient |
| `γ = −3/2` is d-independent | **Verified** | Numerical γ(d) = −3/2 in d ∈ {3, 4, 5, 6, 8} to 7-digit precision; falsifies the embedding-dim/polarization-count origin |
| Compton vertex closed form | **Identity by construction** | `F²(x, c) = 4·x³·(x²+1−x·sin²θ) / [(1+c²)·(1+x)²]` is Klein–Nishina divided by the model baseline, so it reproduces Klein–Nishina at every energy. PRs #31–34 are its Taylor expansion. No independent derivation of `F` exists |
| F² and masses from one master integral | **Factorisation of an identity** | `K²·Q` equals the same Klein–Nishina ratio identically (`master_integral_probe`); the helicity-flip amplitude is entered in closed form. It is a representation, not a derivation of the vertex |

Entries from the dimensional anchor onward, one per research round, are in the
[claims ledger](docs/claims_ledger.md).

### Research goals (not yet fully derived)

| Physics | Proposed geometry |
|---------|-------------------|
| Electromagnetism | Curvature of the Hopf connection on S³ |
| Charged-lepton ladder (e, μ, τ) | Eigenvalues of a k-pass instanton-transition matrix with S³ action base `2π` and k=5 uplift `200π` — **sub-percent fit achieved**; a derivation without fitted inputs is open |
| Particle mass (general) | One Bohr-Sommerfeld closure operator `m² = (S/L_eff)²` over both fermion sectors: leptons = throat-winding (`k ≠ 0`), quarks = cavity-resolving (`k = 0`); inter-generation hierarchy still open (PR #83) |
| QCD confinement | 1D flux-tube network with bridge nucleation — Cornell `σL−A/L` audited (PR #99): flux tube = wormhole bridge, string breaking = PR #58 Schwinger throat-pair (`eE→σ`); `√σ` the one QCD anchor |
| Retrocausal photon exchange | Wheeler–Feynman absorber theory on S³ |
| Black-hole interior | Coherent condensate of non-orientable wormhole throats |
| Bell correlations | Non-orientable throat transport + Hopf SU(2) projection |
| Entanglement = wormholes | Bell correlations from throat connectivity |
| Quantisation from resonance | S³ antipodal cavity selecting discrete spectrum |
| Topological censorship | Non-orientable throats evading standard no-go theorems |
| QFT event reinterpretation (Compton) | Antipodal `S³` Green function as propagator + Hopf-fibre photon polarisation + closed-form vertex resummation matched to Klein-Nishina — see [QFT-event-reinterpretation thread](#qft-event-reinterpretation-thread-compton-scattering) below |

## Package Structure

```
geometrodynamics/
├── geometrodynamics/
│   ├── constants.py          # Shared physical & simulation constants
│   ├── hopf/                 # Hopf fibration on S³
│   │   ├── connection.py     # A = ½cos(χ)dφ, curvature, holonomy
│   │   ├── chern.py          # First Chern number c₁ = 1
│   │   └── spinor.py         # SU(2) spinor transport (spin-½)
│   ├── tangherlini/          # 5D wormhole eigenmodes
│   │   ├── radial.py         # Chebyshev spectral solver
│   │   ├── maxwell.py        # Sourced Maxwell BVP (Coulomb validation)
│   │   ├── alpha_q.py        # Throat slope ratios at the chosen wall
│   │   └── lepton_spectrum.py # Locked e/μ/τ instanton-transition matrix
│   ├── transaction/          # Wheeler–Feynman absorber theory on S³
│   │   ├── particles.py      # ThroatMode, MouthState, Particle4, GravWave
│   │   ├── s3_geometry.py    # Geodesics, Green function, antipodal map
│   │   ├── handshake.py      # Offer/confirm/transaction protocol
│   │   └── cavity.py         # CavityMode, CavityPacket, AntipodalCavity
│   ├── embedding/            # Non-orientable throat topology
│   │   ├── topology.py       # ThroatDefect, ConjugatePair, transport ops
│   │   └── transport.py      # T = iσ_y derived from Hopf fibration
│   ├── bell/                 # Bell correlations from geometry
│   │   ├── pair_state.py     # BellPair with cavity history evolution
│   │   ├── analyzers.py      # Detector settings as SU(2) operators
│   │   ├── correlations.py   # E(a,b), CHSH, no-signaling
│   │   ├── hopf_phases.py    # Bell closure phases from Hopf holonomy
│   │   └── bulk_identity.py  # Kinematic Bell from shared bulk topology
│   ├── history/              # Closed-history framework (unifying backend)
│   │   └── closure.py        # Events, Worldlines, History, branch enumeration
│   ├── qcd/                  # Geometrodynamic QCD
│   │   ├── constants.py      # σ, α_s, ℏc, SAT parameters
│   │   ├── color.py          # SU(3) color algebra, generators
│   │   ├── bridge.py         # BridgeField, Cornell potential
│   │   ├── network.py        # Node, Branch, Junction, HadronicNetwork
│   │   ├── topology.py       # Meson, baryon, glueball, hybrid, …
│   │   ├── solver.py         # Störmer–Verlet + SAT boundaries
│   │   ├── spectrum.py       # Möbius modes, throat–branch crosswalk
│   │   └── diagnostics.py    # String tension, mode shifts, calibration
│   ├── blackhole/            # Black holes as wormhole-throat condensates
│   │   ├── condensate.py     # CoherentCondensate, ThroatState, constructors
│   │   ├── interior.py       # Hayward regular metric, geodesics, horizons
│   │   ├── entropy.py        # Bekenstein-Hawking from throat counting
│   │   └── derivation.py     # Condensate → metric via Einstein equations
│   └── viz/                  # Watchable classical wave studies
│       ├── antipodal_focusing.py  # open disperses vs closed refocuses (#166)
│       ├── antipodal_crossing.py  # antipodal crossing / absorption events
│       ├── throat_wavefront.py    # bare S2 / sealed mouths / open catenoid
│       │                          #   throat, on one clock (#242)
│       ├── radial_caustic.py      # focal geometry: which fronts fold (#243)
│       ├── warped_sphere.py       # one continuous S2 warped by the solved
│       │                          #   wave, nested between two shells
│       ├── spin2_tidal.py         # the tensor case: spin-2 wave as tidal
│       │                          #   shear, ring at the focus, no l<2
│       ├── embedded_wave.py       # h_ab as a continuous R^3 deformation:
│       │                          #   shape = -Lap(W)/2, shear = TF Hess W
│       └── geometry_panels.py     # Hopf / throat / Green / handshake panels
├── tests/                    # pytest validation suite
├── notebooks/                # Jupyter notebooks (per-topic)
├── scripts/                  # Lepton-ladder calibration CLIs
├── docs/                     # Lepton axioms + scan archaeology
└── pyproject.toml
```

## Installation

```bash
git clone https://github.com/davidmdrpi/geometrodynamics.git
cd geometrodynamics
pip install -e ".[dev]"
```

## Running the Validation Suite

```bash
# All tests, slow ones included (about an hour on one core)
pytest

# Skip slow tests
pytest -m "not slow"

# Compare the verdicts of the probes that no test names with their baseline
python scripts/check_probe_verdicts.py --only k5_origin_probe
```

## Lepton mass ladder (e, μ, τ): a fit on a locked S³ action

The lepton surrogate ships with a **locked baseline** that fits the three
charged-lepton masses to about 0.1%. The electron mass sets the MeV scale, and the
remaining parameters were adjusted to the muon and tau masses. This is a fit and
not a prediction:

- The resistance `0.217869435878` was solved from the observed μ/e
  (`scripts/calibrate_muon_ratio.py`).
- With `β = 50π` and `action_base = 2π` held, the other parameters fit 40 of 40
  randomly chosen pairs of mass ratios to 0.1%.
- The proposed geometric values miss. Nothing is retuned here:

| inputs | μ error | τ error |
|---|---:|---:|
| locked fit | −0.04% | +0.12% |
| transport = 8π | +8.04% | +8.17% |
| resistance = 7π/100 | −6.44% | −6.35% |
| pinhole = 22.331 | +15.16% | +15.71% |
| all three | **+15.96%** | **+16.40%** |

`python scripts/audit_headline_claims.py` recomputes this table.

### Locked axioms

- `action_base = 2π`  — the S³ great-circle action (circumference invariant).
- `k_uplift_beta = 50π`  — k-selective uplift coefficient.
  For `k=5`, the uplift is `4·β = 200π`, i.e. **exactly 100 × (2π)** S³
  winding quanta.
- `winding_mode = "max"`  — off-diagonal tunneling cost scales with the deeper
  branch, `Δk = max(kᵢ, kⱼ)`.
- `depth_cost_mode = "tunnel_only"`  — the S³ base action enters only through
  the tunneling suppression, not as an additional diagonal offset.
- `resistance_model = "exponential"`  — re-entry cost `κ·(eᵏ − 1)` captures
  exponential geometric writhe/curvature build-up with generation depth.
- Baseline anchor `(phase, transport, pinhole, resistance) ≈
  (0.001, 25.1, 22.5, 0.217869)`. As of the closure-ledger sequence
  (`docs/hbar_origin_note.md`), each has a nearby geometric number:
  `transport ≈ 8π`, `pinhole γ ≈ Σ V[1..5]` at the outer wall,
  `resistance ≈ 7π/100`, with the phase channel decoupled. The ladder is too
  stiff for these to stand in for the fitted values (table above).
- `α_eff = 0.35 · action_slope = 0.175` in the off-diagonal decay below. Both
  numbers are fitted (`MAX_WINDING_SLOPE_FACTOR`), with elasticity −31.

The generation-block diagonal takes the form

```
H_kk = action_base + resistance_scale · k²  +  res_diag(k)
                  +  pinhole(k ∈ {3, 5})   +  β · max(0, k−3)²
```

and off-diagonals are `−transport · exp(−α_eff · Δk) · cos(phase · Δk)`.
See `docs/lepton_axioms.md` for the full matrix construction.

### Fitted masses (locked baseline)

| Lepton | k | Model (MeV) | Observed (MeV) | Relative error |
|--------|---|-----------------|----------------|----------------|
| e      | 1 | 0.510999        | 0.510999       | 0.0000% (anchor) |
| μ      | 3 | 105.61260       | 105.65838      | **0.0433%** |
| τ      | 5 | 1778.93809      | 1776.86        | **0.1170%** |

Muon/electron ratio: model **206.6787**, observed **206.7683**
(relative error **4.33 × 10⁻⁴**).

Reproduce directly from Python:

```python
from geometrodynamics.tangherlini import solved_lepton_masses_mev
masses = solved_lepton_masses_mev()           # read-only np.ndarray
print(masses)   # [0.51099895, 105.6126..., 1778.9381...]
```

Or by CLI (no `PYTHONPATH` needed):

```bash
python scripts/lock_beta_50pi_probe.py --n-points 32
```

which additionally pins `β = 50π` exactly and optimizes only the four
sub-leading knobs; it reports `mu/e` error ≈ 1 × 10⁻⁶% and
`τ` relative error ≈ 0.161%.

### Geometric implications

1. **Three generations correspond to odd pass depths `k = 1, 3, 5`.** The
   ladder is labelled by the number of S³ passes before closure; the locked
   baseline scans exactly these three depths. **Even-`k` absence is now
   classified** as a spin-statistics selection rule (`even_k_absence_probe`,
   PR #67): `k mod 2` is the orientability/spin-statistics grading
   (`T^k` off-diagonal for odd `k` = orientation-reversing closure across
   the non-orientable throat = spin-½ fermion; diagonal for even `k` =
   orientable double cover = bosonic). Charged leptons are spin-½, hence
   the odd class. The sharp upper bound `k ≤ 5` is the
   **three-generation boundary** (`three_generation_boundary_probe`, PR
   #70), and `k_5 = 5 = D_bulk = dim(S³) + 2` is the BAM bulk dimension
   (`k5_origin_probe`, PR #73), with `β_lepton = k_5²·(2π) = 50π`
   (`beta_lepton_derivation_probe`, PR #71) and `#generations = (k_5+1)/2 = 3`
   (`three_throat_modes_probe`, PR #72) both expressed through the same `k_5`.
2. **τ uplift is exactly 100 quanta of the S³ action.** The k=5 uplift is
   `4β = 200π = 100·(2π)`, a pure integer multiple of the great-circle action
   `2π`. The integer was chosen by scanning against the τ mass, so it is a
   one-integer fit (see `docs/lepton_tau_target.md`).
3. **The μ/e ratio is an eigenvalue ratio with a tuned resistance.** With
   `action_base = 2π` locked and the exponential resistance profile, the
   calibration scan finds exact μ/e roots on a broad resistance basin
   (±1% resistance keeps `mu_err` < 8%), replacing the earlier
   "attractor needle" regime (see `docs/lepton_tau_target.md`, "Hard S³ lock
   experiment").
4. **Quadratic diagonal `∝ k²` plus quadratic uplift `∝ (k−3)²`** together
   fit the observed `m_e : m_μ : m_τ ≈ 1 : 207 : 3477` hierarchy: the
   `k²` term sets the `μ/e` split and the `(k−3)²` term independently lifts
   the τ sector without disturbing the `μ/e` root.
5. **Tunneling-side depth cost dominates diagonal depth cost.** The ablation
   scan showed `tunnel_only` outperforms `diag_only` by nearly 2× on best
   μ/e (see `docs/lepton_ablation_results.md`) — consistent with a picture in
   which the inter-generation transition amplitude, not the on-generation
   mass term, sets the ratio.
6. **A `max` winding rule beats a `delta` winding rule.** Setting
   `Δk = max(kᵢ, kⱼ)` (rather than `|kᵢ − kⱼ|`) in the tunneling action was
   the change that first pushed `μ/e` from ~10 toward the experimental
   ~206.77, because it penalises transitions into deeper branches by the full
   target winding — a topological-cost interpretation consistent with the S³
   action base.

### Script map

| Script | Purpose |
|--------|---------|
| `scripts/calibrate_muon_ratio.py` | Coarse grid; solves resistance for exact μ/e root at each (phase, transport, pinhole). |
| `scripts/sweep_k_uplift_beta.py`  | Sweeps `β` with exact μ/e enforced; locates best τ fit. |
| `scripts/map_basin_k_uplift.py`   | Local gradient probe around an exact-μ/e point; reports basin width. |
| `scripts/refine_locked_tau.py`    | Dense locked scan with action_base fixed to 2π; reports integer-winding β family. |
| `scripts/lock_beta_50pi_probe.py` | Hard `β = 50π` lock; optimizes only (phase, transport, pinhole, resistance). |

See `docs/lepton_ablation_results.md`, `docs/lepton_tau_target.md`, and
`docs/lepton_next_steps.md` for the full scan archaeology, and
`docs/hbar_origin_note.md` for the proposed closure-quantum readings of
the locked parameters.

## Quark mass ladder (u, d, s, c, b, t) from a shell-coupled S³ closure

Parallel to the lepton sector, the six observed quark masses are
fit by a 6×6 Hermitian Hamiltonian on the closure basis
`{(k=1,±), (k=3,±), (k=5,±)}`.  The minimal v3 ansatz did not
suffice; three opt-in structural extensions (`uplift_mode =
"partition_asymmetric"`, `spectrum_zero_mode = "min_eigenvalue"`,
`chi_q_k3`, `eta_k3k5_minus`), all with defaults that recover
the minimal lepton-style ansatz, give the locked spectrum.

### Locked spectrum (d-anchor, max rel err 1.6%)

Anchored on `d = 4.67 MeV`; `u` is at zero by construction under
min-eigenvalue spectrum zero.

| species | model (MeV) | observed (MeV) | rel err |
|---------|----------------:|---------------:|--------:|
| u | 0           | 2.16    | 1.00 (by construction) |
| d | 4.67        | 4.67    | 0 (anchor)             |
| s | 94.90       | 93.4    | **1.6%**               |
| c | 1285.18     | 1270    | **1.2%**               |
| b | 4209.56     | 4180    | **0.71%**              |
| t | 170021.78   | 172690  | **1.5%**               |

### Locked parameters (constraint-reduced)

The shell-index entries are expressible in `k_5` alone. The transport,
pinhole and resistance entries are fitted; the quantity named beside each is a
near match at the default wall offset (see the table above):

| sector | reading |
|--------|---------|
| `action_base = π` | structural |
| `uplift_asymmetry ε = 1 − 1/k_5² = 24/25` | partition asymmetry from inverse-square shell scaling |
| `eta_k3k5_minus η = k_5 = 5` | (3,−)–(5,−) targeted off-diagonal coupling |
| `chi_q_k3 χ = (k_5 − 1)·k_5 = 20` | k = 3 partition splitter |
| `phase = 0` | partition-mixing channel inactive at the lock |
| `gamma_q = 1/10` | empirical clean rational |
| `transport ≈ 0.54` | fitted; mean `⟨u_l\|V_{l'}−V_l\|u_{l'}⟩` is +0.70% off |
| `pinhole ≈ 22.25` | fitted; `Σ_{l=1..5} V(l)` at the outer wall is +0.36% off |
| `resistance ≈ 0.14` | fitted; `transport · ln(α_q(5)/α_q(1))` is +0.09% off |
| `β = N · π/2 with N=466` | phenomenological parameter |

### Shell-coupled vs minimal closure

The diagonal-Hamiltonian decomposition shows what makes the
quark ladder structurally distinct from the lepton ladder:

| species | β contribution |
|---------|---------------:|
| u, d (k=1) | 0% |
| s         | +11% (level mixing only) |
| c         | **−27%** (pushed *down* by level repulsion) |
| b         | +76% via β·4·(1−ε) = β·4/k_5² |
| t         | **+99%** via β·4·(1+ε) ≈ β·4·(49/25) |

`β` only enters at the heaviest shell (k=5), via the
partition-asymmetric `(1±ε)` factor.  The lighter shells (u, d,
s, c) are determined entirely by the chamber-coupling sector
(pinhole, χ, γ_q).  This is the operational signature of the
"shell-coupled closure" picture: the same S³ closure skeleton
that drives the lepton ladder is, in the quark sector, primarily
expressed through how the closure interacts with an interior
chamber rather than through global pass-count winding.

### Calibration archaeology

| Script | Purpose |
|--------|---------|
| `scripts/calibrate_quark_ratios.py` | Coarse grid over the residual sector; identifies γ_q regime where positivity holds. |
| `scripts/sweep_quark_beta.py` | Integer-winding β sweep (now known to be a fit knob, not a topological lock). |
| `scripts/map_basin_quark_uplift.py` | Basin probe around the best β. |
| `scripts/lock_quark_beta_probe.py` | Final lock with β hard-fixed (legacy from the integer-N attempt). |
| `scripts/experiment_partition_asymmetric_uplift.py` | Tests the k=5 b/t splitter. |
| `scripts/experiment_min_eigenvalue_zero.py` | Tests d-anchor with min-eigenvalue spectrum zero. |
| `scripts/experiment_k3_splitter.py` | Tests χ for the c/s splitter. |
| `scripts/experiment_refined_k3k5.py` | Pass-2 refinement crossing the user-named "serious candidate" threshold (max rel err < 0.3 → 0.13). |
| `scripts/basin_probe_topological_locks.py` | Verifies N, χ, η are basin features, not grid coincidences. |
| `scripts/refine_pass3_coord_descent.py` | Coordinate-descent refinement to 1.6%. |
| `scripts/experiment_constraint_search.py` | Constraint-reduction pass: 9 free knobs → 4 + 1. |
| `scripts/experiment_n_ablation.py` | First N-stability check (residuals free); N drifts. |
| `scripts/experiment_residuals_from_geometry.py` | Substitutes residuals with broad geometric scalars. |
| `scripts/experiment_transport_pinhole_search.py` | 1D refinement of transport and pinhole derivations. |
| `scripts/experiment_transport_overlap.py` | Finds the transport near match from a perturbation overlap (0.87% with the pre-#271 operator). |
| `scripts/experiment_resistance_wkb.py` | WKB tunneling-derived resistance (negative result), then finds the near match `resistance ≈ transport · ln(α_q ratio)`. |
| `scripts/experiment_n_ablation_geometric.py` | N-stability check with all residuals set to their near matches; N still drifts → β is phenomenological. |

See `docs/quark_axioms.md` (full v3 spec, calibration log §8,
phenomenological interpretation §9) and the JSON archive in
`docs/calibration_runs/` for the raw outputs of every scan.

## QFT-event-reinterpretation thread (Compton scattering)

An 11-PR thread (PRs #25 – this PR) testing whether BAM's three
composable dynamical elements — **throat worldlines + time dilation
at mouth + antipodal closure** — reproduce QFT event structure for a
canonical local interaction, Compton scattering `γ + e → γ + e`. The
thread progressively identified the BAM-native ingredients needed
to reproduce Klein-Nishina, then resummed the perturbative result
into a closed-form vertex factor.

### Result chain

  - **Kinematics** (PR #25): closure-compatible. The antipodal map
    `(E, **p**) → (E, −**p**)` automatically conserves the
    back-vertex when the front does. Inter-mouth proper-time skew
    vanishes; throat-pinch skew is a recoil-induced `O(ω²/m²)`
    quantity, not a topological closure quantum.

  - **Propagator** (PR #26): the `S³` Green function
    `G(ψ) ∼ 1/(4πψ)` with `ψ = (s − m²)/(2m²)` reproduces the QED
    propagator pole `1/(s − m²)` exactly (fitted exponent 1.0002).

  - **Photon structure** (PR #28): giving the photon two transverse
    polarisations on the `S³` tangent bundle and treating the
    electron as a scalar charge in the Thomson limit reproduces
    `(1 + cos²θ)/2` exactly — the full Klein-Nishina angular factor.

  - **Finite-energy gap** (PR #29): the natural BAM construction
    fails at `O(ω/m)`. The recoil sign is qualitatively wrong
    (BAM enhances backscatter, KN suppresses it), localised to the
    missing per-channel kinematic weighting.

  - **Vertex coupling** (PRs #30, #31): an extended Family B vertex
    modification `V = (ε·ε'*)·(1 + ε·μ₁ + ...)` with
    `μ₁ = γ·(ω/m)·(1 − cos θ)` closes the `O(ε)` gap exactly at
    `γ = −3/2` — derived analytically from a 4-equation linear
    system over `{1, c, c², c³}` basis.

  - **Coefficient origin** (PRs #32, #33): 8 natural BAM ingredients
    evaluate to `−3/2`; the dimensional-scaling test in `d ∈ {3, 4,
    5, 6}` falsifies the embedding-dim / polarisation-count origin
    (candidate C), leaving 7 surviving candidates rooted in
    group-theoretic invariants of SU(2).

  - **`O(ε²)` extension** (PR #34): polynomial leading-order
    closure with `(ν₀, ν₁, ν₂, ξ) = (9/4, −4, 7/4, −1/2)`, with
    structural patterns `ν₀ = γ² = (−3/2)²` (recursive) and
    `ξ = −A_φ(0)` (Hopf-charge link).

  - **Resummation** (PR #35): the closed form

      F²(x, c) = 4·x³·(x² + 1 − x·sin²θ) / [(1 + c²)·(1 + x)²]
              = (2x/(1+x))² · [x·(x²+1−x·sin²θ) / (1+c²)]

    with `x = ω'/ω = 1/(1 + ε(1 − cos θ))` reproduces Klein-Nishina
    **exactly at all orders in ε up to ε ~ 2** (machine precision).
    The perturbative results of PRs #31–34 are Taylor expansions
    of this closed form. `F²` was obtained as the ratio of
    Klein-Nishina to the model baseline, so the agreement is an
    identity and does not test the model.

  - **Cross-process validation via Breit–Wheeler** (this PR): the
    same closed-form F, expressed in Lorentz invariants and
    analytically continued via standard Mandelstam crossing
    (`s_C → u_BW`, `t_C → s_BW`, `u_C → t_BW`), exactly reproduces
    the Breit–Wheeler pair-production amplitude `γγ → e⁺e⁻`.
    Crossed variables `x_⊗ = −(1−β·cosθ)/(1+β·cosθ) < 0` and
    `c_⊗ = (2β² − β²cos²θ − 1)/(1−β²cos²θ)` carry the construction
    from Compton lab kinematics to BW CM kinematics; the
    BAM-predicted `|M̄|²_BW = −2·(f_baseline · F²)/x_⊗²` agrees
    with the textbook formula to machine precision at all sampled
    `(β, cosθ)`, and the integrated differential reproduces the
    textbook BW total at threshold (`β → 0` linear) and in the
    ultra-relativistic regime (`β → 1` logarithmic). This checks
    the crossing algebra: `F²` contains the QED result, so
    crossing it returns the QED result.

### Structural reading

The `(1 + c²)` denominator in the angular factor IS the
polarisation-sum factor. The closed-form F must be derived AS a
modification of the polarisation-sum projector, not as a separate
amplitude factor. The two-factor decomposition

  - kinematic Padé `(2x/(1+x))²` — pure x-function
  - angular polarisation modification `[x·(x²+1−x·sin²θ) / (1+c²)]`

suggests two BAM-native ingredients combine to produce the full
vertex coupling. The clean half-integer/integer rationals appearing
at every order (γ = −3/2, ν₀ = 9/4, ν₁ = −4, ν₂ = 7/4, ξ = −1/2)
indicate a deeper geometric origin awaiting first-principles
derivation from the Hopf-bundle / throat-transport algebra.

### What survives and what is still open

  - Survives: BAM's antipodal-`S³` propagator + Hopf-fibre photon
    polarisation + closed-form vertex `F²` together reproduce
    Klein-Nishina exactly. The same closed form, crossed via
    Mandelstam permutation, reproduces Breit–Wheeler `γγ → e⁺e⁻`
    (PR #36) and pair annihilation `e⁺e⁻ → γγ` (this PR); the full
    Compton/BW/annihilation crossing triangle closes (loop is
    identity at both the Mandelstam-label and amplitude level).
  - Open: first-principles BAM derivation of `F²` from a BAM
    Lagrangian / action. Two-channel tree processes (Bhabha, Møller)
    with interfering s+t diagrams; loop corrections requiring the
    bulk radial channel.

### Probe sequence

| # | Probe | Outcome |
|---|---|---|
| PR #25 | `compton_antipodal_kinematics_probe.py` | closure-compatible |
| PR #26 | `compton_amplitude_structure_probe.py` | propagator ✓, polarization ✗ |
| PR #28 | `compton_photon_structure_probe.py` | Thomson KN ✓ |
| PR #29 | `compton_finite_energy_kn_probe.py` | recoil ✗ at `O(ω/m)` |
| PR #30 | `compton_vertex_structure_probe.py` | empirical finite-ε fit |
| PR #31 | `compton_vertex_derivation_probe.py` | exact γ = −3/2 |
| PR #32 | `compton_coefficient_origin_probe.py` | 8 plausible derivations |
| PR #33 | `compton_dimensional_scaling_probe.py` | C falsified, 7 survive |
| PR #34 | `compton_eps2_extension_probe.py` | `O(ε²)` polynomial fit |
| PR #35 | `compton_vertex_resummation_probe.py` | exact closed-form F² |
| PR #36 | `breit_wheeler_cross_process_probe.py` | F process-general under Compton → BW crossing |
| PR #37 | `pair_annihilation_crossing_probe.py` | full Compton/BW/annihilation crossing triangle closes |
| PR #38 | `throat_nucleation_caustic_derivation_probe.py` | F² = K(x)²·Q(x, c) BAM-geometric decomposition |
| PR #39 | `two_mouth_flux_action_probe.py` | K(x) = 2x/(1+x) from equal-action throat-rate splitting |
| PR #40 | `hopf_helicity_transport_probe.py` | Q(x, c) from Hopf-fibre helicity spinor (A_pres, A_flip) |
| PR #41 | `throat_action_derivation_probe.py` | BAM throat action: both equal-action postulates derived from S³ antipodal symmetry + closure quantum + stationary action |
| PR #42 | `bhabha_moller_interference_probe.py` | 4-fermion gap identified: scalar Compton kernel insufficient for Bhabha/Møller |
| PR #43 | `dirac_trace_geometry_probe.py` | 4-fermion diagonal numerators (s²+u²), (u²+t²), (s²+t²) from SU(2) Hopf-bundle Pauli traces |
| PR #44 | `mobius_exchange_sign_probe.py` | Bhabha/Møller interference signs from T = iσ_y = ε non-orientable throat transport |
| PR #45 | `bam_exchange_kernel_probe.py` | photon propagator magnitude 1/q² from S³ Green function (flat limit) |
| PR #46 | `hopf_vector_exchange_kernel_probe.py` | **photon propagator Lorentz tensor −η^{μν}/q² from Hopf-bundle U(1) connection** |
| PR #48 | `two_throat_coulomb_probe.py` | inverse-square Coulomb force from the S³ Green response; Gauss law exact |
| PR #49 | `topological_discrete_sector_probe.py` | scaffold B1+B2 promoted to action data (RP³ + spin structure + winding θ-term) |
| PR #50 | `radial_reduction_bridge_probe.py` | scaffold B5 factorized: 5D→4D into three channels; F² not a radial overlap |
| PR #51 | `bulk_boundary_interaction_probe.py` | scaffold B5′: radial (masses) + throat (K) unified by one bulk-boundary cavity |
| PR #51 | `master_integral_probe.py` | **scaffold B5 closed: masses and F²=K²·Q from one C×S³ master functional** |
| PR #52 | `maslov_dimensional_bridge_probe.py` | scaffold B4 audit: irreducible by scale-freeness; Maslov closure-ledger (radial +1 = μ=4) |
| PR #53 | `delta_r_scale_modulus_probe.py` | scaffold B4 anchor: ΔR is a cosmologically-invariant bulk separation |

**Synthesis / release note:** `docs/tree_qed_status.md` collects the
PR #35 → #46 result — all tree-level `2 → 2` QED scalar intensities
(Compton, Breit–Wheeler, pair annihilation, Bhabha, Møller)
reproduced from BAM-geometric primitives.

The Compton derivation rests on the algebraic identity

  x² + 1 − x·sin²θ ≡ (1 − x)² + x · (1 + c²)

which yields two equivalent decompositions:

  F²(x, c) = [2x/(1+x)]² · [x² + x·(1−x)²/(1+c²)]
  |M̄|²_KN/(8e⁴) = (1+c²) + (1−x)²/x

with BAM-geometric interpretation:

  - **P(x) = 2x/(1+x)** = harmonic mean of in/out photon frequencies
    = standard classical bottleneck-flux average through the throat;
    squared because both throat-pair mouths pinch. Uniquely
    polynomial — alternative throat-rates (arithmetic, geometric mean,
    linear x) leave Q non-polynomial at x → −1.
  - **(1+c²)/2 = cos⁴(θ/2) + sin⁴(θ/2)** = sum of squared Wigner-d¹₁,±₁
    matrix elements = Hopf-fibre spin-1 helicity transport through θ.
  - **Q = |a|² + |b|²** = orthogonal sum of helicity-preserving
    (a = x) and helicity-flipping (b = √x(1−x)/√(1+c²)) channels,
    each non-negative across the physical region.
  - The Hopf connection at the BAM lock `A_φ(0) = 1/2` (from
    `geometrodynamics.hopf.connection`) matches the PR #34 perturbative
    coefficient `ξ = −1/2` exactly.
  - Decomposition survives analytic continuation under crossing
    (full Compton ↔ BW ↔ annihilation triangle, PR #37).

The full F² closed form is derived from three foundational
principles via a single BAM throat action functional (PR #41):

  (P1) closure quantum `S = 2π` (BAM `action_base`)
  (P2) S³ antipodal symmetry `σ(p) = −p` (involution swapping mouths)
  (P3) stationary action under the antipodally-symmetric ansatz

Both equal-action postulates (PR #39 energy → K, PR #40 spin/Hopf → Q)
follow as consequences. Alternative principles (broken antipodal
symmetry; wrong closure quantum; wrong action functional) all fail
to reproduce K(x), confirming the principles are necessary.

The thread then extends to 4-fermion tree QED (Bhabha, Møller,
PRs #42–#46): SU(2) Hopf-bundle Pauli traces give the Dirac-trace
diagonal numerators (#43), the non-orientable throat transport
`T = iσ_y = ε` gives the Fermi-statistics interference signs (#44),
and the `S³` Green function (scalar #45, Hopf-bundle vector #46)
gives the photon propagator `1/q²` with full Lorentz tensor
structure. End-to-end Bhabha and Møller `|M̄|²` match QED to machine
precision from BAM-geometric ingredients alone.

See `docs/tree_qed_status.md` for the full synthesis. Per-PR
research plans: `docs/compton_vertex_resummation_research_plan.md`
(#35), `docs/breit_wheeler_cross_process_research_plan.md` (#36),
`docs/pair_annihilation_crossing_research_plan.md` (#37),
`docs/throat_nucleation_caustic_derivation_research_plan.md` (#38),
`docs/two_mouth_flux_action_research_plan.md` (#39),
`docs/hopf_helicity_transport_research_plan.md` (#40),
`docs/throat_action_derivation_research_plan.md` (#41),
`docs/bhabha_moller_interference_research_plan.md` (#42),
`docs/dirac_trace_geometry_research_plan.md` (#43),
`docs/mobius_exchange_sign_research_plan.md` (#44),
`docs/bam_exchange_kernel_research_plan.md` (#45), and
`docs/hopf_vector_exchange_kernel_research_plan.md` (#46).

### BAM effective-action scaffold — barrier closure (PRs #49–#53)

The tree-QED ingredients above were assembled into a single covariant
5D effective-action scaffold and its five mismatch terms (B1–B5) were
worked off one by one. Four are now **closed**:

| barrier | what it was | now |
|---|---|---|
| **B1** closure quantum `∮A = 2πn` | imposed constraint | winding θ-term `S_top = 2π·n` |
| **B2** antipodal `Z₂` (`T = iσ_y`) | imposed identification | `RP³ = S³/Z₂` + non-trivial spin structure |
| **B3** hard-wall throat BC | imposed by hand | single-valuedness under `T² = −I` ⟹ `ψ(throat) = 0` |
| **B5** 5D→4D reduction producing F² | unconstructed | one master functional yields masses **and** `F²=K²·Q` |

B5 is closed by the **master integral**: a single separable functional
on the warped-product internal geometry `M_int = C × S³`
(`C` = radial cavity `[R_MID, R_OUTER]`),

```
ℳ(ω; x, c) = G_C(r, r′; ω) ⊗ 𝒢_{S³}(Ω, Ω′)
```

read three ways from one object —

  - **poles in ω** → the mass spectrum `ω(l,n)` (radial ladder `n` ×
    S³ Casimir `l`, the centrifugal term of the warp);
  - **throat boundary of `G_C`** → `K(x) = 2x/(1+x)` (dwell-time
    impedance `Z(ω)=π/ω` in series);
  - **S³ Hopf reduction of `𝒢_{S³}`** → `Q(x,c) = x²+x(1−x)²/(1+c²)`
    (Hopf-fibre helicity spinor).

The vertex residue reproduces `F²(x,c) = K²·Q` to machine precision
(`2e-14`) while the poles give the masses — **masses and the full
vertex from one functional**. The `F²=K²·Q` factorization is the direct
consequence of the product internal geometry (separation of variables),
not a failure to unify.

The fifth barrier **B4** (the dimensional bridge `ℏ = m_e·R_MID·c`) is
not a gap but a **structural necessity**: the closure-ledger/Maslov
machinery is *scale-free* (rescaling `R_MID → λ·R_MID` leaves every
dimensionless output invariant), so exactly one external dimensionful
anchor is mathematically required — **B4 is irreducible** (#52). That
anchor need not be a particle mass: it can be the **invariant bulk
separation** `ΔR = R_OUTER − R_INNER`, a proper (cosmologically fixed)
length, giving `m_e = f_closure·ℏ/(ΔR·c)` with `f_closure = 0.52` (#53).
The scaffold is therefore complete: four barriers derived, the fifth the
single mandatory dimensionful unit. Full ledger:
`docs/bam_scaffold_status.md`; closure release note:
`docs/scaffold_closure_release_note.md`; per-probe plans:
`docs/topological_discrete_sector_research_plan.md` (#49),
`docs/radial_reduction_bridge_research_plan.md` (#50),
`docs/bulk_boundary_interaction_research_plan.md` and
`docs/master_integral_research_plan.md` (#51),
`docs/maslov_dimensional_bridge_research_plan.md` (#52),
`docs/delta_r_scale_modulus_research_plan.md` (#53).

### Throat-as-particle arc (PRs #55–#74)

With the scaffold closed, the same primitives extend through the
lepton/QCD sector arc:

| arc | PRs | summary |
|---|---|---|
| **Throat as anchor** | #55–#58 | `R_MID` recast as finite-self-energy equilibrium (#55), cohesive `B·R²` = brane tension (#56), bulk-gravity tuning factor √6 (#57), pair-threshold `2 m_e c²` asserted, not derived from the energy minimum (#58; see the validation table). |
| **Throat = relativistic spin-½ particle** | #59–#62 | Moving throat dispersion `E²−(pc)²=(mc²)²` (#59), Hopf-holonomy Wigner rotation (#60), `g = 2` from Pauli/SU(2) + Hopf monopole (#61), one-loop `a = α/2π` reconstructed (#62). |
| **C, CPT, throat Dirac spinor** | #63–#66 | `C` = inner/outer swap `c₁ → −c₁` (#63), CPT on throat histories (#64), explicit `Θ = γ⁰γ¹γ²γ³ = −iγ⁵` on throat spinor (#65), throat 4-spinor from `S_BAM` SUSY factorization (#66). |
| **Even-k absence → QCD shell** | #67–#69 | Even-`k` absence = spin-statistics selection rule (#67), higher excitations transition into QCD shell channel (#68), shell ↔ QCD structural match (#69). |
| **Three generations / `k_5 = 5`** | #70–#74 | Sharp `k ≤ 5` boundary (#70), `β_lepton = k_5²·(2π) = 50π` (#71), `#generations = (k_5+1)/2 = 3` (#72), `k_5 = D_bulk = dim(S³)+2 = 5` (#73), `1/(2π)` in Schwinger anomaly = BAM closure-quantum loop measure (#74). |

### QCD-shell arc (PRs #76–#80) — quarks as cavity wavefronts

The quark sector is reframed via the user's physical insight:
**"Quarks do not pass through the throat; they are the wavefronts
that resolve the cavity itself."** This is the quantitative
development of PRs #68–#69 (throat-to-shell transition + shell ↔ QCD
structural match) that PR #76 identified as the right derivation
route.

| arc | PRs | summary |
|---|---|---|
| **`n_part = 233` diagnosis** | #76 | Extended candidate catalog (Fibonacci, color × flavor × generation, QCD β₀, Tangherlini QCD-shell modes); no enumeration survives §8 drift. v3 Hamiltonian is **lepton-shaped** — wrong machinery for the quark sector. Right derivation route is the QCD shell waveguide. |
| **Shell waveguide scaffold** | #77 | 6-state `(l, n, p)` basis: `l` = S³ Casimir, `n` = shell-saturated radial overtone (≥ 3 for l=1), `p ∈ {+, −}` = Z₂ partition. Operator scaffold `H = H_kin + H_Z2 + H_couple` with `H_kin = ω²(l, n)` cavity-eigenfrequency-squared (NOT lepton `β·k²·(2π)`). 3 × 2 = 6 flavors matches PR #69. |
| **Mass-ordering audit** | #78 | Shell basis structurally better than v3 in 4 ways. Uniform `χ·σ_z` cannot reproduce within-generation inversion (best 2/3 blocks); sign-flipping `χ_n` can (existence proof). Coverage gap: shell kinetic ×2.2 vs observed ×6.4·10⁹; `n_part` not resolved at #78 alone. |
| **Boundary-stress `χ_n`** | #79 | `χ_n = T_odd(n) = (T_inner − T_outer)/2` from Z₂-antisymmetric piece of cavity-mouth stress (PR #63's inner/outer swap). NO free parameter. Uniform-positive sign (no flip), shell-suppressed — 30–100× too small for observed splittings. PR #78 sign-flipping ansatz **overruled** by the structural derivation. |
| **Color algebra** | #80 | **BAM-native color algebra = SU(2) × Z₂** (SU(2) from B2 / Hopf, Z₂ from PR #63). SU(3) NOT derivable from current scaffold (all natural triplets give SO(3)/SU(2)). Pati-Salam SU(4) requires throat↔shell algebra map (open extension). v3 species map revised: `+ = heavier` uniformly. Inter-generation mass hierarchy (~9 orders in mass²) is **outside the scope** of any BAM color algebra on the shell basis. |

**Arc closure summary.** The four-PR arc (#77 → #80) closes
structurally — the shell basis is the right machinery, `χ_n` is
derived without a free parameter, the BAM-native color algebra is
identified, and the v3 species map is settled. What remained open at
#80: the inter-generation mass hierarchy and the Pati-Salam SU(4)
extension.

### Pati-Salam bridge + mass-operator unification (PRs #82–#83)

| arc | PRs | summary |
|---|---|---|
| **Throat ↔ shell `n+3` bridge** | #82 | Each generation has a lepton at `n = g−1` (throat) and a quark-pair at `n = g+2` (shell); shift `+3` = PR #68 shell threshold (no free parameter). Unified 12-state `(l, n, p)` basis + throat-shell Z₂. Full SU(4) PS needs 3 open extensions: BAM-native neutrinos, 3-fold quark color, **lepton-quark mass-operator unification**. |
| **Bohr-Sommerfeld mass-operator unification** | #83 | The third extension is **closed at the structural-form level**: the lepton `β·k²` (PR #71) and quark `ω²(l,n)` (PR #77) mass operators are the SAME Bohr-Sommerfeld operator `m²(k,n) = (k·2π/L_throat)² + ((n+1)·π/L_cavity)²`, `L_throat = √(2π)/k_5`. Cavity `∮√(ω²−V)dr* = (n+1)·π` verified to machine precision; `(2π/L_throat)² = k_5²·(2π) = 50π = β_lepton` recovered. |

**The unification, in one line.** Leptons and quarks are not two kinds
of object with two mass formulas. They are **one Bohr-Sommerfeld
closure operator** `m² = (S/L_eff)²` read in two channels of the
closure ledger (PR #52's `N_total = N_layer1 + N_radial`):

  - **Leptons wind through the throat** — winding number `k ∈ {1,3,5}`,
    closure quantum `2π` (full S³ great circle) → `m² ≈ β·k²`.
  - **Quarks resolve the cavity** — `k = 0` (no throat traversal),
    radial overtone `n ∈ {3,4,5}`, closure quantum `π` (half-cycle
    Bohr-Sommerfeld node) → `m² ≈ ω²(l, n)`.

The user's physical insight — *"quarks do not pass through the throat;
they are the wavefronts that resolve the cavity itself"* — is exactly
`k = 0` in this single operator. The `2π`-vs-`π` distinction between the
two channels is BAM's pervasive full/half-cycle structure (throat dwell
`τ = π/ω`, Hopf holonomy `∮A = π cos χ`, B3 reflection phase `π`).
What remains open: an independent derivation of the two `L_eff` from one
principle, and the inter-generation hierarchy (the cross-channel /
mixed-mode question).

### Neutrino & full-quadrant sector (PRs #85–#87)

With the lepton/quark mass operator unified (PR #83), the `(k, n)`
plane splits into four quadrants, and the chargeless `k = 0` corner
turns out to be the neutrino — the long-open "BAM-native neutrino"
extension of the Pati-Salam bridge (PR #82).

| arc | PRs | summary |
|---|---|---|
| **Four-quadrant map / leptoquark** | #85 | The unified `(k, n)` operator's fourth quadrant (winding **and** shell-saturated, `k≠0, n≥3`) is the **leptoquark** sector, completing the reading: lepton `(k≠0, n<3)`, quark `(k=0, n≥3)`, neutrino `(k=0, n<3)`, leptoquark `(k≠0, n≥3)`. |
| **Neutrino = Majorana seesaw** | #86 | The `(k=0, n<3)` quadrant gives the lightest states but ~10⁵–10⁶ too heavy. The fix is BAM-native: `k=0 ⟹ c₁=0 ⟹ C-invariant` (PR #63) ⟹ the neutrino is its own antiparticle ⟹ **Majorana**, so it admits the seesaw `m_ν = m_D²/M_R`. The seesaw is available **only** to the chargeless sector — charged leptons (`c₁=±1`) are Dirac and keep their full winding mass — which is precisely why only neutrinos are anomalously light. Required `M_R ≈ 0.3–1.8 TeV` was left open (no BAM scale at ~TeV). |
| **`M_R` from throat-nucleation tunnelling** | #87 | The `ΔL=2` Majorana coupling **is** the PR #58 throat↔antithroat (antipodal `Z₂`) transition, and PR #58's `Σc₁=0` applied to a single state **is** PR #86's only-neutrino selection rule (`k=0` flips `0→0`, allowed; `k≠0` gives `Σc₁=∓2`, forbidden). The literal `M_R = `barrier-height hypothesis is **falsified** — with the electron-throat `σ, ρ` the barrier is `E_c ≈ 2.8 keV`, ~10⁸ too small. Instead the suppression is **tunnelling through** the barrier, `m_ν = m_D·e^{−S}`, so `M_R = m_D²/m_ν = m_D·e^{S}`: the ~TeV scale is the keV Dirac floor exponentially lifted, and the open input is recast from a mysterious ~TeV mass to a modest, generation-stable bounce action `S ≈ 15–18` — exactly the instanton-rate follow-on PR #58 flagged. |
| **Bounce action `S` = non-orientable tortoise log** | #88 | A reduced Euclidean bounce `S = √(2 μ E_c)·L*(ε)` for the flip, run along the odd (`c₁→−c₁`) tortoise path. The 5D tortoise coordinate diverges logarithmically at the throat, giving two structural results: a **rigid throat ⟹ exactly massless neutrino** (the boundary compliance `ε` is the mass-generating parameter, and the smallness of `m_ν` is the near-rigidity of the throat), and `S ∝ ln(1/ε)` — naturally `O(10)` and generation-stable, the form PR #87 required. **Honest magnitude:** the EM-throat tension under-produces `S` by ~40× (`S ≲ 1` even near-rigid); matching `S ≈ 15–18` needs a `ΔL=2` (B−L) throat tension `~6–12×` stiffer. The open input is localised once more: ~TeV mass (#86) → `O(15)` action `S` (#87) → `O(10)` B−L/EM tension ratio (#88). |
| **B−L tension ratio bracketed by closure & winding** | #89 | The `ΔL=2` flip reverses orientation (`c₁→−c₁`) — a **global** operation — so `t` is a global-closure enhancement of the **local** EM surface tension. It is bracketed, parameter-free, by the two basic BAM action scales: the **closure quantum `2π`** (a single great-circle orientation reversal, lower) and the **winding action `k_5√(2π) = √β_lepton`** (a full throat winding, upper), giving `t ∈ [2π, k_5√(2π)] ≈ [6.28, 12.53]` — **exactly** PR #88's required `6–12` (the computed `[6.41, 12.05]` sits inside). So the `6–12` band was not a fit but the BAM closure-to-winding window. The residual is "where in the window" = the compliance `ε` (`t=2π ⟹ ε≈6e-7`, `t=√β ⟹ ε≈1.3e-2`); the winding/cavity mass ratio `m_charged/m_D ≈ 11.9 ≈ √β` corroborates the winding edge. |
| **Compliance `ε` from bulk geometry → `m_ν` scale** | #90 | The capstone. `ε` is the chargeless throat's sub-throat **healing length** (`ε = ℓ²/2rs` from the neck warp `f≈2(r−rs)/rs`), sub-throat *for the neutrino* because the `c₁=0` neck has no EM term to prop it open (the charged `c₁=±1` neck is propped open and stays Dirac) — the same chargelessness that makes the neutrino Majorana makes its `ε` tiny, hence its mass tiny. Natural BAM sub-throat scales (`R_c³, Δ³, (m_D/m_ch)²`) land `ε` in the PR #89 window; with the winding-edge tension `t≈√β` (cross-check-favoured) the chain gives `S ≈ 15–19` and **`m_ν ~ few meV`** — the observed scale, with no input outside the throat geometry. At the `2π` edge `S≈4` (too small): the chain closes only at the winding edge. |
| **Generation spread + `PMNS ≫ CKM`** | #91 | Generations are the cavity radial overtones `n`, so the bare prediction is **normal ordering** with `m_ν ∝ m_D` (cavity-floor ratios `1:1.87:2.74`). The spread is widened in the right direction by the overtone-dependent neck coupling — PR #79's boundary stress `χ_n` decreases with `n` (0.304, 0.097, 0.039), so higher-`n` neutrinos are less throat-coupled ⟹ more compliant ⟹ less suppressed ⟹ relatively heavier (lifting `m₃` toward the observed spread). **Headline:** large PMNS vs small CKM is the BAM **cross-channel** (leptons: charged throat-winding `k≠0` × neutrino cavity-resolving `k=0`) vs **intra-channel** (quarks: up & down both cavity-shell `k=0`) distinction — the structural reason `PMNS ≫ CKM`. Precise spectrum (`ε_n(χ_n)` `O(1)`, absolute scale unmeasured) and explicit angles open. |
| **PMNS anarchic vs CKM aligned (quantitative)** | #92 | Computes the cross-channel overlap. A naive radial overlap gives near-permutation (small) mixing — large PMNS is *not* a literal mode overlap. The lepton generation labels live in **different coordinates** (charged: closure-winding `k`; neutrino: radial-overtone `n`), so the map has no preferred alignment ⟹ **anarchic** (Haar-random). Observed PMNS (33.4°, 49°, 8.6°) is **typical** of a Haar `U(3)` (30th/57th/4th percentile); CKM (13°, 2.4°, 0.2°) is **extremely atypical** (joint `p ≈ 0`) = aligned — up & down share the radial-overtone (shell) coordinate. So PMNS ∈ anarchy class (cross-coordinate), CKM ∈ aligned class (intra-coordinate) — a falsifiable separation matching observation. Specific angles not pinned (anarchy is statistical; θ13 at the 4th percentile is the mild tension). |
| **θ13 suppression / residual alignment** | #93 | Resolves the PR #92 θ13 tension. θ13 = `U_e3` is the corner element — it links the lowest winding (`k=1`) to the highest overtone (`n=2`), the most coordinate-distant (**two-hop**) pair — while θ12, θ23 are adjacent (one hop). Since the throat↔shell coupling is **local** in the `(k,n)` lattice (PR #82 `+3` shift, PR #83 operator), the corner is a suppressed two-hop amplitude — a residual **nearest-neighbour** alignment. A structured-anarchy model (corner variance `exp(−μ)`, `μ=0` = pure anarchy) with `μ≈3` shifts the θ13 distribution down (median 33°→~16°), makes θ13 robustly the *smallest* angle (frac 0.50→0.72), and moves observed θ13=8.6° from the 4th to the ~21st percentile — **tension resolved** — while θ12 (~44th) and θ23 (~70th) stay typical. The exact value (μ; θ13 median saturates ~14–16°) is open. |
| **CP / Majorana phases** | #94 | The phase sector. **CP violation is generic**: the winding amplitudes carry the Hopf holonomy `e^{ikχ}` (PR #60), so the cross-channel overlaps are intrinsically complex and `δ_CP ≠ 0, π` with probability 1 (CP conservation is measure-zero). The **Jarlskog invariant** mirrors the angle dichotomy: `|J_PMNS| ≈ 0.026` is typical of anarchy (51st/81st percentile → large CP violation), `|J_CKM| ≈ 3×10⁻⁵` is extremely atypical (~0.1th → aligned/suppressed). And the **two Majorana phases exist** because the neutrino is Majorana (`c₁=0`, PR #86) — CP phases of the ΔL=2 throat↔antithroat sector (PRs #87–#90), observable in 0νββ; a Dirac neutrino would have none. The specific phase values are anarchic (uniform) — not pinned (`δ_CP` is itself poorly measured, consistent with uniform). |
| **0νββ effective mass** | #95 | Turns the whole arc into one falsifiable number-range. The effective Majorana mass `m_ββ = |Σ U_ei² m_i|` combines: 0νββ **occurs** (neutrino Majorana ⟸ `c₁=0`, PR #86; Dirac would forbid it); **normal ordering** (PR #91) selects the NO band (`m_ββ ≈ 1.5–3.7 meV` at zero lightest mass); **anarchic Majorana phases** (PR #94) populate the full band incl. a cancellation trough (`m_ββ → ~0` around `m_lightest ~ 3–5 meV`); and the **light scale** (PR #90, ~few meV) gives `m_ββ ≲ 8 meV`. This sits below the current bound (KamLAND-Zen 28–122 meV — null result expected), largely below next-gen reach (LEGEND-1000 / nEXO ~9–20 meV), and below the inverted-ordering floor (~19 meV). **Sharp falsifier:** a 0νββ discovery with `m_ββ ≳ 19 meV` would imply inverted ordering or a quasi-degenerate scale, contradicting the BAM normal-ordering + light-scale prediction. |
| **Cosmological Σm_ν** | #96 | The cosmological companion to #95: the same light, normal-ordered spectrum fixes `Σm_ν = m1+m2+m3`. The NO floor is `√Δm²_21 + √Δm²_31 ≈ 58.7 meV` (the IO floor ≈ 99 meV), and the light scale (PR #90, ~few meV) keeps the sum pinned near it: **`Σm_ν ≈ 59–65 meV`**. This is consistent with Planck 2018 + BAO (<120 meV), just inside DESI DR1 + CMB (<72 meV), and **right at the DESI DR2 + CMB frontier (~60–64 meV)** — exactly where current cosmology is probing. **Falsifiers:** a robust `Σm_ν < 58.7 meV` excludes normal ordering (and is in tension with the oscillation `Δm²` themselves); a quasi-degenerate `Σm_ν ≳ 100 meV` contradicts the light scale. `Σm_ν` and `m_ββ` (#95) are one spectrum's two observables — a joint, cross-checkable prediction. |

**Where it lands.** The neutrino sector is now structurally complete:
the only-neutrino-Majorana selection rule, the seesaw mechanism, and a
BAM-native home for the seesaw scale (the throat↔antithroat nucleation
tunnelling) are all in place. The headline is the reframing: **`M_R` is
no longer a free ~TeV mass but an instanton action**. Because
`M_R = m_D·e^{S}`, the entire 6-order gap between the keV Dirac floor
and the TeV seesaw scale is carried by a single dimensionless number
`S ≈ 15–18` — the Euclidean bounce/instanton action for the `ΔL=2`
throat↔antithroat tunnelling. PR #88 then builds that bounce explicitly
and shows it is the **non-orientable tortoise logarithm**: a rigid
throat gives an exactly massless neutrino, and `S ∝ ln(1/ε)` is
naturally `O(10)` and generation-stable. PR #89 then constrains the
remaining tension ratio: because the flip reverses orientation it is a
*global* operation, so `t` is bracketed parameter-free by the **closure
quantum `2π`** and the **winding action `k_5√(2π) = √β_lepton`** —
`t ∈ [6.28, 12.53]`, exactly PR #88's required `6–12`. The open input
has now been localised four times — ~TeV mass (#86) → `O(15)` action
(#87) → `O(10)` tension ratio (#88) → the BAM closure-to-winding window
(#89) — leaving a single residual number: *where in that window*, i.e.
the boundary compliance `ε`. PR #90 closes the chain: `ε` is the
chargeless throat's sub-throat **healing length** (`ε = ℓ²/2rs`), tiny
*for the neutrino* precisely because its `c₁=0` neck is not propped open
by charge — the same chargelessness that makes it Majorana. With the
winding-edge tension the natural bulk scales give `S ≈ 15–19` and
**`m_ν ~ few meV`**, the observed scale, with no input outside the
throat geometry. So the whole chain — `~TeV` mass → `O(15)` action →
`O(10)` tension ratio → closure-to-winding window → sub-throat healing
length → `meV` — is closed at order-of-magnitude: **the neutrino mass
scale is geometric, not tuned.** PR #91 then takes up the spread and the
mixing: generations are the cavity overtones, so the bare prediction is
normal ordering with `m_ν ∝ m_D`, widened in the right direction by the
overtone-dependent neck coupling (PR #79's `χ_n` falls with `n`, so
higher-`n` neutrinos are less suppressed, hence heavier). And the
long-standing `PMNS ≫ CKM` puzzle is the **cross-channel vs
intra-channel** distinction: leptons mix across the throat-winding
(`k≠0`) / cavity-resolving (`k=0`) divide — large; quarks mix within the
single cavity-shell channel — small. What remains open is the precise
neutrino spectrum (an `O(1)` coefficient; the absolute scale is
unmeasured — only `Δm²`) and the explicit mixing angles. PR #92 takes up
the angles and finds the cross-channel structure is **anarchic**: because
the charged-lepton generation lives in the closure-winding coordinate and
the neutrino generation in the radial-overtone coordinate — different,
unaligned coordinates — the PMNS matrix is effectively Haar-random, and
the observed angles (33.4°, 49°, 8.6°) are *typical* of that anarchic
distribution, while CKM is *extremely atypical* (aligned, joint
`p ≈ 0`), as expected for up/down quarks sharing the one shell
coordinate. The class-level separation (PMNS anarchic, CKM aligned) is a
firm BAM prediction; the specific angles, being statistical, are not
pinned (θ13 sitting on the small side is the one mild tension). PR #93
resolves that last tension: θ13 = `U_e3` is the corner element — the
lowest winding (`k=1`) × highest overtone (`n=2`), the most
coordinate-distant pair — so it is reached by *two* channel-hops, and a
residual nearest-neighbour alignment (the throat↔shell coupling is local
in the `(k,n)` lattice) suppresses that two-hop amplitude. This makes θ13
robustly the smallest angle and moves the observed value from the 4th to
the ~21st percentile, with θ12, θ23 staying typical — leaving only the
exact value (one residual-alignment parameter) and the CP/Majorana phases.
PR #94 closes that last item structurally: CP violation is **generic**
(the winding amplitudes carry the complex Hopf holonomy `e^{ikχ}`, so the
PMNS is generically complex and CP conservation is measure-zero), the
Jarlskog invariant mirrors the angle dichotomy (`|J_PMNS|` typical of
anarchy, `|J_CKM|` extremely atypical/aligned), and the **two Majorana
phases exist** because the neutrino is Majorana (`c₁=0`, PR #86) —
observable in 0νββ, with none for a Dirac neutrino. The phase *values*,
like the angles beyond the dichotomy, are anarchic and not pinned. With
this, the neutrino arc (#85–#94) closes: the sector's *structure* —
Majorana nature, mass scale, ordering, mixing class, θ13 hierarchy, CP
genericity, Majorana-phase existence — is BAM-native, while the precise
spectrum and the specific phases/angles remain the (statistical /
one-parameter) residuals. PR #95 then collapses that structure into a
single falsifiable observable, the 0νββ effective Majorana mass: 0νββ
*occurs* (Majorana), in *normal ordering*, with *anarchic phases* and a
*light scale*, giving `m_ββ ≲ 8 meV` (with cancellation to ~0) — below
current bounds and the inverted-ordering floor (~19 meV), so a discovery
at `m_ββ ≳ 19 meV` would falsify the prediction. The neutrino sector thus
ends not just structurally complete but with a concrete experimental
target for next-generation tonne-scale 0νββ searches. PR #96 adds the
cosmological companion from the *same* spectrum: `Σm_ν ≈ 59–65 meV`,
pinned at the normal-ordering floor and sitting right at the DESI DR2 +
CMB frontier (~60–64 meV) — so the two flagship neutrino observables,
`m_ββ` (≲ 8 meV) and `Σm_ν` (~60 meV), are a joint, cross-checkable pair
that current and near-term experiments are now testing.

## Research rounds

The round-by-round write-ups (wave routing on S², the throat and shell series,
the 5D Einstein evolution, the Klein handle and the exchange selection rules) are in
[docs/research_rounds.md](docs/research_rounds.md).

## A visualization drawn from a solved model: wave, mouths, throat transition, ledger

![wave, mouth worldlines, throat coordinates and energy ledger](docs/images/wave_mouth_network/wave_mouth_network.png)

Write-up: [wave_mouth_network_visualization.md](docs/wave_mouth_network_visualization.md).
Module `geometrodynamics/viz/wave_mouth_network.py`.

PR #340's drawing moves mouths with axes from a rotor model, but no wave
propagates in it, nothing collapses and no energy is shown. This figure is
integrated from one Hamiltonian: a real wave on a ring, relativistic mouths,
signed throat coordinates with #340's reciprocal coupling, and a support potential.

* **A wave moves mouths.** All three are displaced, at up to `0.25` of the
  wave speed.
* **A wave tips a loaded throat and its stored energy goes into the field.**
  Total scalar-field energy on the ring goes from `0.572` to `3.856`;
  `3.906` of the throat's stored `4` is released. Measured through fixed
  boundaries at `x = 20` and `x = 40`, a net `3.315` flows out of the box
  around the throat by `t = 70`, `5.8` times the packet's energy, through
  both sides; it balances the energy lost inside the box to `1.2e-04`.
  In every control the box is a net absorber.
* **The ledger closes** to `2.8e-05`, term by term.

Controls: no wave, nothing happens; a weaker wave moves the mouths without
a transition; with no stored energy the field only loses energy; a stable
throat that swings below `q = 0.5` and returns is not counted as a collapse.
Against DOP853 over the full run the final state agrees to `7.8e-05`.

**On the sphere with Alice handles.** The same interaction drawn on the 3D
object of #338 and #340, from its own solved model
(`waves/wave_mouth_sphere.py`: #340's Hamiltonian with relativistic pairs, a
loaded throat and a ledger).

![solved wave on the sphere with two Klein handles](docs/images/wave_mouth_sphere/wave_mouth_sphere.png)

A packet refocuses beside the loaded mouth; the throat tips at `t = 3.6`,
field energy goes from `0.600` to `2.258`, and the two pairs move `1.29` and
`0.76` rad. The scalar lives on the round sphere: nothing is solved on the
necks. Through a fixed circle around the loaded mouth, a net `1.167` has
left by `t = 15` (`0.586` entered), balancing the energy inside to
`2.0e-04`; the sphere is closed, so emitted waves return and that curve is
not monotonic.
[Animation](docs/images/wave_mouth_sphere/wave_mouth_sphere.gif).

**What it is not.** A comparator, not a GR solution. The metastable support
that makes collapse possible is assumed, and the repository's own record is
that collapse was not derived. No handle connects the mouths.

```bash
python scripts/render_wave_mouth_network.py
python scripts/render_wave_mouth_sphere.py
python -m pytest -q tests/test_wave_mouth_network.py tests/test_wave_mouth_sphere.py   # 44 tests
```

## Quick Start

### Verify charge quantisation from pure geometry

```python
from geometrodynamics.hopf import compute_c1

result = compute_c1()
print(f"|c₁| = {result['c1_abs']:.10f}  (error: {result['err_abs']:.2e})")
# |c₁| = 1.0000000000  (error: 9.99e-14)
```

### Verify spin-½ from Hopf holonomy

```python
from geometrodynamics.hopf import compute_spinor_monodromy

result = compute_spinor_monodromy()
print(f"⟨ψ₀|U(2π)|ψ₀⟩ = {result['overlap_2pi']:.6f}  (should be −1)")
print(f"⟨ψ₀|U(4π)|ψ₀⟩ = {result['overlap_4pi']:.6f}  (should be +1)")
```

### Check the Coulomb solver with a throat-slope source

```python
from geometrodynamics.tangherlini import solve_radial_modes, solve_maxwell_from_eigenmode

modes = {}
for l in [1, 3, 5]:
    oms, fns, rg = solve_radial_modes(l)
    modes[l] = {"omega": oms, "funcs": fns}

result = solve_maxwell_from_eigenmode(modes)
print(f"Q = {result['Q']:.6f}")
print(f"Relative error vs exact Coulomb: {result['rel_err']:.2e}")
```

### Reproduce the full charged-lepton ladder

```python
from geometrodynamics.tangherlini import (
    solved_lepton_masses_mev, S3_ACTION_BASE, TAU_BETA_50PI, tau_uplift_2pi_quanta,
)

masses = solved_lepton_masses_mev()   # locked baseline, fitted
print(f"m_e  = {masses[0]:.6f} MeV")
print(f"m_mu = {masses[1]:.6f} MeV   (obs 105.658376)")
print(f"m_tau= {masses[2]:.6f} MeV   (obs 1776.860000)")

print(f"action_base = 2π         = {S3_ACTION_BASE:.6f}")
print(f"k_uplift β  = 50π        = {TAU_BETA_50PI:.6f}")
print(f"τ uplift    = 4β = 200π  = {tau_uplift_2pi_quanta(TAU_BETA_50PI):.0f} × (2π)")
```

### Run a QCD meson simulation

```python
import numpy as np
from geometrodynamics.qcd import make_meson_tube, HadronicNetworkSolver

net = make_meson_tube(L=1.0, v=1.0, N=100, dt=0.004)
s = np.linspace(0, 1.0, 100)
net.initialize_fields(psi0={0: 0.5 * np.sin(np.pi * s)})

solver = HadronicNetworkSolver(net, antipodal_coupling=0.05)
history = solver.run(n_steps=1000, record_every=50)
print(f"Energy drift: {np.std(history['energy']) / history['energy'][0]:.4f}")
```

### Build a black-hole condensate and verify entropy

```python
from geometrodynamics.blackhole import (
    build_schwarzschild_condensate, compute_entropy_balance,
    find_horizons, integrate_radial_geodesic,
)

# Schwarzschild BH as a coherent wormhole-throat condensate
bh = build_schwarzschild_condensate(mass=5.0)
bal = compute_entropy_balance(bh)
print(f"N throats: {bh.N}")
print(f"S_BH  = {bal.S_BH:.2f}")
print(f"S_thr = {bal.S_throat:.2f}  (relative error: {bal.relative_error:.2e})")
print(f"Net charge Q = {bh.net_charge}  (neutral)")

# Nonsingular interior: Hayward metric with core scale from throat network
l = bh.core_scale
horizons = find_horizons(bh.mass, l)
print(f"\nCore scale l = {l:.4f}")
print(f"Horizons: {['%.4f' % h for h in horizons]}")

# Infall through the core: report the observed outcome, not completeness
geo = integrate_radial_geodesic(M=bh.mass, l=l, r_start=3*bh.mass, tau_max=100)
print(f"Geodesic outcome: {geo.outcome}  (r_min = {geo.r_min:.2e}, "
      f"first-integral residual = {geo.first_integral_residual:.1e})")
```

## Lineage

This package refactors and unifies three monolithic scripts:

| Original file | Package modules |
|---|---|
| `geometrodynamics_v39.py` | `hopf/`, `tangherlini/`, `transaction/`, `constants.py` |
| `s3_spin2_closure_toy_solver_v22.py` | `tangherlini/` (shared spectral solver) |
| `qcd_topology_solver_v30.py` | `qcd/` (entire subpackage) |
| New in v0.41.0 | `blackhole/` (condensate, interior, entropy, derivation) |
| New in v0.42.0 | `embedding/`, `bell/`, `transaction/cavity.py` |
| New in v0.43.0 | `embedding/transport.py`, `bell/hopf_phases.py`, `history/` |
| New in v0.44.0 | `tangherlini/lepton_spectrum.py` (locked e/μ/τ ladder) + `scripts/` (calibration CLIs) |
| New in v0.45.0 | `qcd/quark_spectrum.py` + `qcd/hadron_spectrum.py` (shell-coupled six-quark ladder; residual sector near Tangherlini eigenmode quantities at one wall offset) |
| New in v0.46.0 | `experiments/closure_ledger/` (closure-ledger sequence; proposes closure-quantum readings for the locked lepton surrogate's parameters). Paper draft in `docs/hbar_origin_note.md`. |
| New in v0.47.0 | BAM effective-action scaffold (PRs #49–#53): five mismatch terms B1–B5; four closed (B1+B2 topological/discrete sector, B3 hard-wall BC, B5 master integral); B4 audited as irreducible-by-dimensional-necessity. Closure release note in `docs/scaffold_closure_release_note.md`. |
| New in v0.48.0 | Throat-as-anchor arc (PRs #55–#58): self-consistent equilibrium `R*`, cohesive brane tension `B·R²`, RS-like √6 brane tuning, pair threshold `2 m_e c²`. |
| New in v0.49.0 | Throat-as-relativistic-spin-½-particle arc (PRs #59–#62): moving-throat covariance, Hopf-holonomy Wigner rotation, `g = 2`, one-loop Schwinger `a = α/2π` reconstructed. |
| New in v0.50.0 | C / CPT / throat Dirac arc (PRs #63–#66): `C` = inner/outer swap, CPT on throat histories, explicit `Θ = −iγ⁵`, throat 4-spinor from `S_BAM` SUSY factorization. |
| New in v0.51.0 | Even-k absence + QCD shell arc (PRs #67–#69): spin-statistics classification of even-`k` absence, throat → QCD-shell transition, shell ↔ QCD structural match. |
| New in v0.52.0 | Three-generation / `k_5 = 5` arc (PRs #70–#74): sharp `k ≤ 5` boundary, `β_lepton = k_5²·(2π) = 50π`, `#gen = (k_5+1)/2 = 3`, `k_5 = D_bulk = dim(S³)+2 = 5`, `1/(2π)` in Schwinger anomaly = BAM closure-quantum loop measure (PR #74). |
| New in v0.53.0 | QCD-shell arc (PRs #76–#80): quark `n_part = 233` diagnosed as phenomenological compensator (PR #76, v3 lepton-shaped Hamiltonian is wrong machinery); quarks reframed as cavity wavefronts that resolve the shell with 6-state `(l, n, p)` basis + 6×6 operator scaffold (PR #77); shell mass-ordering / `n_part` audit identifies structural slots but not closure (PR #78); `χ_n` derived from cavity-mouth boundary stress (Z₂-antisymmetric piece, no free parameter; PR #79); BAM-native color algebra identified as `SU(2) × Z₂` from B2 + Hopf + PR #63 inner/outer swap (PR #80); inter-generation hierarchy outside BAM color scope, `n_part` remains residual compensator with sharply identified scope. |
| New in v0.54.0 | Pati-Salam bridge + mass-operator unification (PRs #82–#83): throat ↔ shell `n+3` Z₂ bridge unifying the lepton (throat) and quark (shell) sectors on a 12-state basis, with 3 open extensions identified for full SU(4) PS (PR #82); **the lepton `β·k²` and quark `ω²(l,n)` mass operators unified as one Bohr-Sommerfeld operator** `m² = (S/L_eff)²` with `L_throat = √(2π)/k_5` recovering `β_lepton = k_5²·(2π) = 50π`, `k = 0` for quarks = "don't pass through the throat", closure quanta `2π` (throat) vs `π` (cavity half-cycle) (PR #83). |

## License

MIT
