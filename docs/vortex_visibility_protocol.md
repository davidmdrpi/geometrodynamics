# Can a late signal from the collapsing axis reach the equator?

The [review of #465](https://github.com/davidmdrpi/geometrodynamics/pull/465#pullrequestreview-6580449522)
estimates about 0.095 conformal time left at the equator in the
original runs after their last output. It extrapolates the area.
The predictions below are informed by that result. Register before
running an independent exterior evolution. Earlier tip histories
and their 6b checkpoints are available.

## Numerical question for the original launches

Evolve an equatorial patch of the same constrained, round, contracting
packet from the [6b handoff](vortex_focus.md), without any data after
handoff from the collapsing tip. Use both phases and the same parent
pairs (80, 96 and 112, 128). Keep the full field equations. Shorten
the distance in time advanced away from the equator on spacelike
slices to avoid following the earlier interior collapse. Require
the outer buffer to be outside the causal past and vary the slicing
as well as refining the grid. Use the existing incoming error gates.

1. Predict that the equatorial orbit area W R³ falls by a further
   factor of 100 from handoff within 0.20 conformal time in both
   phases, with both equatorial expansions negative throughout.
2. Predict that at this crossing the retarded time still samples
   the growing tip with R/b between 11 and 13 and b⁴K below 150.
   Check both endpoints and the intervening sampled emissions for the
   maximum curvature. Use the optical distance of the original
   solution and record lapse ratios and elapsed receiver proper time.
   Do not extrapolate an arrival beyond the computed history.

At each halving through 1/64 and at 1/100 require finite data,
absolute Hamiltonian and momentum residuals divided by
b⁻² + s_t² + w_t² + 3r_t² below 0.0001 at the equator and its
two closest interior grid points, monitored throughout. Require
agreement of the arrival coordinate times within 0.002, the
retarded emission radii within 1%, and the frequency ratios and
emission curvatures within 5% between resolutions and on changing
the slicing. Report failures and any refinements. These are
finite numerical tests. The sampling does not prove a singularity
or a bound on arbitrarily late reception.

## Separate analytic questions

For the exactly constructed [closed data](vortex_closed.md), exploit
the spatially constant belt about the equator, including the slower
[extensions](vortex_enclosure.md). Try to bound the lifetime by
the homogeneous field equations and finite propagation. Separately
test what the outgoing null constraint alone allows at a receiver
whose symmetry orbits remain bounded away from zero. Distinguish a
regular receiver, a collapsing receiver and the original launches.
These derivations are not blind numerical predictions.
