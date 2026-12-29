# Can incoming packets select opposite neck motions?

Protocol before the first evolution. Keep #456 separate from the
#455 continuum work. Use the round, fixed-flux #435 static vortex
background with b=0.1 and part=0.52 and the original packet mass.
Coordinates and time are conformal, with x=0 at the tip and x=X
at the equator. Reflect the half-slice as in #432.

## Launch and controls

Put no packet or geometric perturbation in x < 0.15. Set Π = 0
everywhere. In the shell |z| < 1, z = (x−0.45)/0.30, take

    φ = 0.30 A (1−z²)^10,   φ_t = φ_x,   Π_t = ± m R³ φ_x.

Zero outside. Use A=0.004 and half amplitude. Thus the scalar is
initially inward in its principal part and the electric velocity
splits both ways. The signs have identical initial packet energies,
momentum and stresses. Check actual inward flux and tip arrival.
The two supporting fluxes are to be kept fixed. Pay the local energy
cost with a perturbation of the supporting magnetic field, satisfy
momentum with the radial metric rate, and restore its total flux with
a compensating geometric motion starting at x=0.95 or later. Repeat
with only the packet coupling h set to zero, re-solving the constraints
if necessary. The neck must never be driven or reset during evolution.

## Measurements and predictions

Use at least two resolutions. Sample every 0.005 through 0.8.
Use the full log sphere radius at the axis minus its launch value,
and its rate. Record the electric field combination Π−hφ and scalar
rate there. Before t=0.12 require absolute log displacement and
rate below 1e−9, and each packet field there below 1e−8. Check
the off-grid Hamiltonian and momentum times b², and the axis
mismatch, below 1e−7. Compare the signed responses across resolutions.
Show failures and any refinements. These are numerical checks.

1. I expect a detectable difference in log radius between signs over
   [0.15,0.8], peak above 1e−10 and 20 times the maximum change of
   the difference on refinement. Expect below 1e−12 at zero coupling
   and a factor between 3.5 and 4.5 between the two nonzero amplitudes.
2. Stronger test at full amplitude. Look for at least five consecutive
   samples in [0.30,0.75] with opposite **total** log displacements,
   each magnitude exceeding 1e−10 and five times its change on
   refinement. Test rates separately using 1e−9 and the same margins.
   I suspect common gravitational forcing will prevent a robust
   displacement split. A difference alone cannot pass this test.
3. Follow both full-amplitude signs through 2X+0.8 if resolved.
   Compare the same observables one null circuit later. Record loss
   of control if necessary. Later differences can include the exterior
   compensator. A crossing or short-lived split is not retention.

Report the numerical static background error separately. The protocol
fixes the physical data and gates. The integrator, time step and grid
may be refined. Any new launch shapes will be labeled exploratory.

## Separate test after reading the #456 review

This addition follows the first incoming runs. It concerns the original
#435 exchange packets. They are distinct from the localized shells above.
Before running these exchanges, compare D (flux parameter 0.70, part
0.520) with the reviewer's proposed 0.80, 0.3353 at the same b=0.10
and vortex mass 30. Recompute T for each. Use phase 0, both compensating
velocity signs, J/b³ = 0.0001 and 0.001, at 48 and 60 modes.

Measure the net log radius change since launch at T and 2T, and
its mean over [1.75T,2.25T]. Report current wave energy share,
changes of both radial mode amplitudes and the circle displacement.
Compare the static estimate J* = N₀ δ I / (2 κ W_E ω) against the
reviewer's values using an independently continued equal-period
neighbor, with ω the mean split frequency. This is a consistency
check on known estimates. Predict less peak equatorial circle motion
over 2T on the 0.80 space at J/b³ = 0.001 for both signs. Require
the difference to exceed five times the larger change upon refinement.
Use #436 error checks. No inference of long-term stability from 2T.
Report exploratory follow-ups separately.
