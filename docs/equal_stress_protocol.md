# Can phase alone change the late exit?

Register before new evolutions. [#461](neck_transmission.md) found 11 switches
with different initial stresses and none in the shorter equal-stress comparison.
The latter lost constraint control near t = 4. Use the same matched #457
launch at X = 150, with the scalar unchanged, zero initial electric displacement
and opposite displacement rates. Verify pointwise equality of the other data
and of the initial sources for the geometry. Keep the existing neck, clock,
meridian, detector pair and passive probe.

## Decision

Predict at least one **resolved opposite exit** in the original 4,001-ray
fan from x = 0.30, q = 0.96 to 1.04 by 0.00002, through t = 6. Separately
score the stronger #461 width criterion of five consecutive such rays. I
expect the latter to fail because the matched driver has less freedom.
Use the #461 late score unchanged (two grids, exit agreement within 0.002,
0.005 end buffer, energy residual below 1e-5). Require the independent
velocity solver to recover both sides and times within 0.0001 for the
lower middle of the longest run, first in a tie. Report all groups, pending
counts and first pole crossings. A ray without an exit stays unclassified. A null on this
grid leaves narrower bands and later times open.

## Numerical safeguards

Use centered high-order finite differences with parity ghosts on midpoints,
starting at 1536/2048 points and 4/5 RK4 steps per 0.001. Use spectral
differentiation on a separate grid for the constraints. Retain #461 launch
checks, sample every 0.005, both scaled constraints and axis defect below
1e-6, tip and equator log differences below 0.001 throughout. Try without
explicit damping first. If necessary refine or use a disclosed high-order
velocity filter, reporting failures. Choose grids on background checks
before tracing. If the pair cannot reach t = 6, withhold both scores.
Cross-check against the earlier cosine solver over the common trusted
interval. Repeat the X = 175 unequal-stress q = 0.99448 example as a
positive control. At zero scalar-electric coupling the opposite rates
must give identical optical histories (max absolute difference below 1e-10
on the coarse grid). A failed control withholds interpretation.

This tests a finite-time ray destination. It cannot demonstrate wave energy
transfer, nonlinear stability or a change of topology.
