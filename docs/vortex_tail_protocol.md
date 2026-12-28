# How much of the radial series can feed back from beyond degree eight?

The [previous calculation](vortex_regularity.md) and its degree-six
and degree-eight fine-grid coefficients have been inspected. Register
the following checks before extending either launch to higher order.
The handoff data and late trajectories are shared.

* Start the **estimate** at the inward crossing of 2⁻¹⁹ b, using the
  clock T normalized at b/16. Use y = x²/(ρT), ρ = 0.001. For all
  nonconstant orders weight the eight fields by (3,1,1,1,1,1,2,1).
  Divide the electric displacement and its scaled velocity by T.
  Test ceilings 2δ/n³ for position and δ/n² for scaled velocity after
  division by the weights, δ = 1/4000.
* Derive the exact map from omitted order nine into order eight. Seek a
  uniform inward derivative on the faces of the entire higher-order
  box from the full equations, using rational upper estimates. Allow
  hypotheses on the axis, the first eight orders and the initial tail.
  A fit to the decay rate of the measured coefficients would not
  establish the bound.
* Extend the two fine incoming grids from 3b to degrees ten and twelve.
  Use both original step caps 0.05 and 0.025 at degree twelve. Predict
  that all four late crossings in every run fit the ceilings, that the
  first omitted spatial order drives the weighted eighth-order scaled
  acceleration by less than 10⁻¹⁶, and that the two step caps agree
  within 1% in the maximum normalized occupancy of orders 9–12 over
  these crossings. Require the same relative agreement in the peak
  ninth-order occupancy between degrees ten and twelve at cap 0.05.
  Record any loss of precision. Check the map against direct insertion
  of a known next coefficient, including mixed metric and matter terms.
* Keep separate the truncation error in the instantaneous force,
  propagated bounds on the high coefficients, and errors in the
  integrated low trajectory. Finite tests cannot certify an initial
  analytic class or continuum validity.
