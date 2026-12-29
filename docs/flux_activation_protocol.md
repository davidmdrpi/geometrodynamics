# Can the packet background have two static states?

First test of fixed-topology activation. Use the closed vortex packet
background of #435, with its two axes, reflection, positive winding-one
amplitude on the open half, and no packet in either equilibrium.
Take b₀ = 0.1, q²/b₀⁴ = 0.70, part = 0.520, M b₀ = 3 for the reference.
Keep dimensional q, Λ, M and v fixed. Coupling F of the sphere field
and the Maxwell period must BOTH return to their reference values.
Allow the equatorial radius and proper length to move. Neither a
dimensionless tip fraction nor a magnetic integration constant is a
substitute for the period. Keep the packet couplings unchanged.

1. Determine the flux pairing on the cover and quotient. Separate
   conservation, integrality and what these numbers count. Look for
   a static lower bound on b at fixed periods.
2. Continue static solutions in both directions from b₀. Use b as
   initial parameter, allowing F and the Maxwell period to vary together.
   Aim for 0.5 to 2 times b₀ in steps at most 0.02 b₀, reporting any
   earlier loss of regularity, solver failure or fold. Check the unused
   Einstein constraint, integrated support and a first variation of the
   static action. Repeat the reference and any candidate with tighter
   collocation tolerance and smaller axis cutoff.
3. Look for a second state separated by at least 10% in b. Refine all
   sampled period crossings, and inspect extrema for tangencies. Require
   relative period and F errors below 1e-6 and normalized constraint
   and support errors below 1e-5 on both checks. A near miss below the
   numerical uncertainty stays unresolved. Check the low radial spectrum
   on two grids at each candidate and at the reference. Growth above
   0.001 below frequency 12 on both grids disqualifies a static latch.
   Check for an intervening unstable branch if two survivors exist.

I expect the first variation to exclude a nearby second state along a
monotone period branch. Whether the curve returns elsewhere is open.
A failed continuation cannot exclude disconnected branches. Report any
extra scans as exploratory. Only after identifying a viable second
state should a wave be credited with switching between these equilibria.
A persistent oscillating state is a separate possible mechanism.

## Follow-up after the first scan

The period returned near b = 0.09885705, only about 1.14% below the
reference. The required F was about 4.4e-8 too large, with a growing
radial mode near rate 0.02084. This fails the registered latch test.
The following is a new exploratory question prompted by that miss.

Reset F to its reference value at this second geometry. Keep q, the
Maxwell period and the geometry fixed. Set all geometric rates to zero.
Try two packet data sets with the same pointwise energy and zero
momentum. Use a pure scalar rate, or replace a fraction of its tip
energy by constant dual electric displacement Π with zero rate.
Predict contraction in the former and expansion in the latter at
fraction 0.9, if the remaining scalar rate is real throughout the
slice. Test the predicted change of sign on intermediate fractions
and check the constraints and radial acceleration independently.
If feasible follow the short-time response at two resolutions.
This is a comparison of initial data, not a transition from the
original equilibrium. No retention or post-collapse claim is at issue.
