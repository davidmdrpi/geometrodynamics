# Can transport arrive before trapping?

The [#471 review](https://github.com/davidmdrpi/geometrodynamics/pull/471#pullrequestreview-6586468539)
already saw re-expansion, an unstable fixed radius and an early dependence
on the value at the equator. Here the equator and an open band around it
start isometric, including all velocities. This is registered before the
new inhomogeneous evolutions. The pressure and short-time estimates below
inform case selection.

## Model and cases

Use the Einstein limit with a canonical massless scalar, cosmological
constant 10, magnetic internal three-form of initial density 3 and
a dynamical Maxwell two-form on the external sphere. Internal radius
starts at 1/2 with zero rate and is free thereafter. These choices
give the external Einstein-frame potential
V(s) = exp(-6s) [10 - 12 exp(-2s) + 3 exp(-6s)]
for log internal radius s. They put the vacuum at a local minimum.
This isolates the two fluxes and moving sphere. It omits the vortex,
wound field and detector and changes the vacuum parameters. It is
neither the old launch nor a continuation at positive Born–Infeld
coupling.

Use the area coordinate of #471, z=0 at the equator, 1 at the north
pole. Reflect evenly. Initial expansion H=0.06 in both external
directions, uniform normal dual Maxwell velocity b=0.35, vanishing
scalar and dual field gradients. Initial scalar normal velocity is
P times a profile. Use P=1.54, 1.62, 1.70, 1.78. Leave the profile
one except on four cells from z=0.04 to 0.96, of width 0.23.
Cell A is one. Cell B falls smoothly from one to 0.1 on its first
quarter by the beta(6,6) cumulative function, stays there for half
the cell and returns symmetrically. Compare BAAB (near relief) with
ABBA (late relief). Solve the Hamiltonian constraint in each.
The permutations preserve the histogram and first area moment of
squared velocity, hence also the equatorial circumference. No
external switching or adjustment during evolution.

## Predictions and failure criteria

1. In at least one pair the late case traps before its first signal
   from cell B, while the near case stays clear through conformal
   time 1.65. For a split require a minimum larger future expansion
   below -0.005 in the late run and above +0.005 in the near run.
   Use all round orbits off the axes. Follow both runs through
   1.65, reporting re-expansion separately. The observable is first
   trapping, irrespective of subsequent recovery.
2. For the nominated P=1.70 pair the near pressure relief should
   arrive before the late first zero. Require positive net outward
   scalar energy current through the original band edge by the late
   zero, a lower integrated equatorial scalar kinetic term than in
   the late run at equal external Einstein-frame proper time, and
   agreement of the equatorial expansions before causal contact.
   Compare times of first possible influence using the initial
   null distance in conformal coordinates. The local homogeneous
   estimate for the zero is H/((P²+b²)/2-1).
3. Check complete pair classifications at 384, 768 and 1536
   pole-to-pole intervals with fourth-order time integration. Require
   last two minima and any first zeros within 0.002. Check charge,
   Maxwell flux, axis regularity, Hamiltonian and momentum constraints,
   equatorial pressure balance and actual radius motion. Require
   finest absolute errors below 0.0001 for charges (per 4 pi), axis,
   pressure integral and pre-contact expansion difference, and
   decreasing constraint errors under refinement. A failed numerical
   check leaves the claim unresolved. Any further schemes or parameters
   are exploratory.

A small-H family shrinking both cell width and band width in proportion
to H suggests a local analytic comparison. Its conclusions must be
kept separate from late-time numerical evidence.
