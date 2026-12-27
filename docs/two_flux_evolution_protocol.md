# Can the opposite-energy pair grow in the nonlinear radial equations?

Follow-up to #431 (8b121dc). No nonlinear field evolution has been run for this test.
Use the two-flux background with b = 0.1 and Q = 0.5454907412548661, no added matter.
Keep both charges and the couplings fixed. Preserve round S³, circle symmetry and equal halves.
Use the same equatorial units as #431. The two amplitudes refer to complex coefficients of
the fractional equatorial circle displacement, so a real turning displacement is 2A.

## Prediction before evolution

Launch the slow mode at a positive turning displacement and the fast mode in velocity
quadrature. Solve the nonlinear constraints, allowing the fast velocity to adjust. Reverse
all velocities for the other phase. At time 1/(2 G A) with G = 131.70656 from #431, the
resonant cubic approximation predicts slow gains 2 and 2/3. Test A = 10⁻⁶ and 5·10⁻⁷.
Predict both gains within 20% of those values at each amplitude. Compare changes of
the fast amplitude to the same factors. The window point Q = 0.54550 is a detuned
control at the larger amplitude. Expect both slow gains there within 10% of one.

## Numerical checks

Use the nonlinear radial PDE, with no filtering down to the two oscillations. Report the
local Hamiltonian and momentum residuals, regularity at the axis, flux conservation and
integrated quadratic and nonlinear energy balances. Compare spatial resolutions and halve
the time step. Require the signs of growth and decay to persist and the resonant slow gains
to change by less than 5% on refinement. Require local residuals in neck units below 10⁻⁸
and the initial integrated constraint defect below 1% of one mode energy. Report any failed
checks and distinguish exploratory refinements. Check the static background against the
unused equation separately. A finite-time calculation cannot establish collapse, all-sector
stability, or the effect of a detector or radiation bath.
