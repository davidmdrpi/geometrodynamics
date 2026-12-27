# Can the contracting tip pass its original radius?

Register before evolving beyond the [opening study](vortex_opening.md).
Its verified inward crossings reach 3b. Rejected tails already suggest
continued contraction to around 2b. Neither the first crossing of b nor a
bounce below it has been observed. This is a local continuation experiment.

Reconstruct the four fifth-order incoming replays from the same launches.
At the first inward step below 6b require both integrated and all local
checks of the parent to pass cumulatively. Transfer all eight fields and
velocities to a uniform finite-difference patch, independent of the
global spectral derivatives. Retain the same field equations. No matter
reset or constraint projection. Resolve shrinking intervals with a clock
adapted to the local log rates. Use the proper time at the tip for comparisons.
Test sensitivity to the outer boundary beyond the causal domain.

1. Predict negative dR/dτ continuously through b for both phases, with
   a higher tip Kretschmann scalar at b than at 3b.
2. Predict contraction continues to b/4 with a higher speed and curvature
   than at b. Report smaller radii as exploration, sampling factors of two.
   Look for a sign reversal with subsequent resolved expansion. A missed
   crossing, clock failure or loss of accuracy leaves the outcome open.
3. Measure the local exponent of speed versus radius and compare curvature
   with the lower bound from the sphere curvature. No extrapolation to a
   singularity. A shrinking interval does not prove a finite endpoint.

For each phase require two spatial resolutions with different parent
resolutions and smaller time steps, plus an outer-buffer variation.
First reproduce the parent's 3b inward speed and tip K within 2% and 5%.
Compare subsequent crossings at 2b, b, b/2, b/4 and below. Require 2%
agreement in speed and proper time *between consecutive radii*, and 5% in
tip K. Check the sign on every accepted step. Require the same tolerances
under the buffer change. Stop at the last common contiguous verified event.

On a patch the global energy integral is unavailable. Monitor Hamiltonian
and momentum residuals near the tip, including off evolution nodes, divided
pointwise by D = b⁻² + S_t² + w_t² + 3 r_t². Here S,w,r are log metric
variables in conformal coordinates. Require both below 10⁻⁵ and axis
mismatch and its time derivative divided by √D (rate only) below 10⁻⁵.
Record the old absolute b² residuals too. Express results as conditional
on this local test, never as a continuation of the global constraint verdict.
Disclose failed resolutions. Limit claims to the same round, even sector.

## Follow-up after the finite-difference pilots

The first fixed grid lost accuracy below about 0.1b. An unusable tail
showed a late change of slope. Subdivision without continuing the smooth
static fields inside the background solver's cutoff reached about 0.003b
and suggested a speed exponent q ≈ 1.22 and a = S_t/r_t ≈ −0.389.
These data motivated the following exploratory test before deeper
subdivision. It is conditional on the same numerical checks.

While spatial gradients and extra stresses are small, write primes for
d/dλ = exp(w+3r) d/dt on the axis. The leading magnetic three-form terms
give w'' = −C exp(4w), r'' = C exp(4w) with constant C > 0 and S_t = w_t
by regularity. Thus w'+r' is conserved and w' reverses across a flux
transition. Predict a transition where the flux term becomes important
and S_t changes sign, with continued contraction since 1 + 2a > 0.
Test the reduced prediction r'_out/r'_in = 1+2a and
a_out = −a/(1+2a) to 5% if the flux term subsides. Take the incoming
reference at R/b = 1/16. Use the first subsequent verified dyadic radius
with S_t reversed and N²h/R_factor⁶ divided by r_t² back below 0.001
after exceeding 0.1. Here h is the static squared three-form strength
divided by two. Keep the full coupled fields in the numerical equations.
No adjustment if the electric flux, spatial gradients or other stresses
invalidate this simple prediction.
