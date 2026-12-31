# Do opposite local focusing signs give opposite changes of a light bundle?

Registration on #459 at 8cb2c5f. Its [review](https://github.com/davidmdrpi/geometrodynamics/pull/459#pullrequestreview-6568559391)
already reports the strong local sign switch at energy ratio X=175, maxima at 172
and 178, estimates of both thresholds, and weak radial angular rays. Those are
prior information. The new observables are the optical transfer of an initially
parallel beam and its relation to the sign switch. No new runs yet.

## Geometry and runs

Use both signs of the inward pair on D with the #459 magnetic adjustment. Match
the initial packet energy to X times the registered weak value, positive exterior
compensator. Scan X = 172, 174, 175, 176, 178. Compute maxima of C on the common
axis clock u in [0,.8] and resolve positive durations by interpolation. Bracket
the two zeros in X and report linear interpolation within each bracket only.
At 175 also evolve to conformal t=1.5. Report the subsequent tip radius and the
circle at the equator. No inference about later survival or stability.

At X=175 choose the ray through the axis at u of the plus phase's maximum C.
Use that **same u** for the minus phase. Also test shifts of −.02 and +.02 in u.
The radial geodesic in signed conformal distance is x=t−t_axis. Normalize the
affine parameter λ to unit local photon frequency at the pole, λ=0 there.
Write s=λ/b. Use a parallel, twist-free pencil with each independent Jacobi
length 1 and derivative 0 at s=−.5 and propagate to s=+.5. This choice
distinguishes the beam from the angular coordinate congruence WR³ that vanishes
at the pole. In a parallel orthonormal basis the three sphere directions share
one optical tidal eigenvalue, the circle has the other. Compute the 4D section
as well as the full 6D screen. Record exit log area ratio and expansion, integral
of Ricci, squared shear and expansion squared divided by screen dimension.
Stop optical scoring at any conjugate point. Never integrate a divergent
coordinate expansion through the axis.

## Tests

1. Replication. Both C maxima negative at 172, both positive at 178, positive
   for plus and negative for minus at 175. Require opposite signs at a common
   u at 175 as well. Expect distinct ordered thresholds with the plus zero first.
2. Prediction. Despite opposite local signs, the 4D parallel beam gains area and
   exits expanding in **both** phases at the central time. Its integrated Ricci
   contraction is negative in each.
3. Prediction. The full 6D beam exits smaller and contracting in both phases
   there. This is primarily a null energy and consistency test. Predict that
   integrated shear squared exceeds 5% of the total expansion decrease in each.
4. Prediction. At the central time the minus phase has the larger exit area
   in the section. Test separately whether this ordering holds in the full
   metric and at both shifted times. No choice among times after the run.
5. Prediction. At t=1.5 both phases still have tip radius within 10% of b
   and |log(W_eq/W_eq,initial)| below .05. A short numerical continuation only.

## Numerical gates

Use 384 and 512 cosines, RK4 steps at most .00025 and .0002 respectively.
Sample the tip at least every .001 in the encounter, check the #459 constraints
at least every .005. Require relative energy error below 1e−8, supporting flux
error below 1e−10, positive magnetic reserve, scaled constraint and axis errors
below 1e−7, and scaled H discrepancy below 1e−5. Score the continuation separately
if later errors exceed the gates. Require peak C change below .0001 and signs
resolved by five times their changes with a floor of 1e−5. For optics require
complete finite coverage, reconstruction of the signed coordinate Jacobi fields
R/b and W/b within 1e−4, centre C from the ray within 1e−4 of the axis value,
and integrated Raychaudhuri residual below 1e−5. Compare log areas and expansions
between grids within 1e−4. Require sign margins above five times the refinement
change with floor 1e−7 for optical differences. For the late radius and circle
require agreement within .001 in logs. Leave unresolved comparisons unscored.
Keep failed grids if refining. These are sampled numerical checks.
