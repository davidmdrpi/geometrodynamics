# Vortex energy signs and finite radial pushes

Registered before computing the vortex energy signs or evolving the vortex. The linear
windows in [the earlier scan](second_flux.md) and the two-flux growth in
[#432](two_flux_evolution.md) are known. The quoted exploratory 0.002% is a reference
scale only. Its original launch and time convention have not been established here.

1. At the following interior values of the tip-normalized second flux fraction in
   second_flux_vortex_probe, predict a negative slow and positive fast quadratic
   kinetic coefficient for unit equatorial log-circle displacement. Use the complete
   radial kinetic form including the moving vortex magnitude. Compare both frequencies
   with the earlier Maxwell flux variable calculation and compare spatial and kinetic
   energies on each mode. Require agreement within 1% and unchanged signs under refinement.

   | b | q²/b⁴ | mass times b | fraction |
   |---|---|---|---|
   | .05 | .70 | 3 | .520 |
   | .10 | .70 | 3 | .520 |
   | .15 | .70 | 3 | .520 |
   | .10 | .70 | 5 | .490 |
   | .10 | .70 | 10 | .477 |
   | .10 | .80 | 3 | .352 |

2. For the second row, compare .520 with the 2:1 resonance found from the **linear**
   frequencies in that window. Launch slow displacement d = 2A and fast velocity
   with either sign as in #432, solving the nonlinear constraints including the vortex.
   Predict that .520 tolerates d = 0.00002 for eight slow periods. Predict a smaller
   tolerance at resonance. Report the frequency ratio even if .520 is near resonance.
3. Try d = 0.00002 times powers of two through 0.02048, stopping at the first
   doubling of either projected amplitude relative to its own initial value, in
   either phase, or at failure to construct or resolve the data. If the first point
   doubles, halve until one passes or d < 0.0000001. Refine the first pass/doubling
   bracket with two arithmetic midpoints. Report the largest contiguous tested pass,
   never infer monotonicity. Record the actual circle change exp(d)−1 and both gains.
   This is a time-limited screen for co-growth, with a conservative single-mode trigger.
   A solver failure or failed check leaves a point unresolved.
4. Check both bracket endpoints with finer spatial and temporal resolution.
   Require the same classifications for a resolved bracket, sampled background-subtracted
   constraints in neck units and axis mismatch below 1e−7, and integrated energy residual
   below 2% of initial kinetic energy through the trigger or end. Report disagreements.
   Use at least 48 steps per fast period. Shorter, longer or further parameter trials
   are exploratory. No fit of a growth law.

The reflection rule is imposed. Only round, untwisted perturbations with fixed winding
are evolved. This does not measure a detector packet, prove stability or determine a
late-time endpoint.
