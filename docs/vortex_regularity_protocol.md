# Can radial derivatives be carried from 3b through the transverse reversal?

Register before extracting the 3b profiles. The trajectories, reversal radii
and the estimates obtained by extrapolating under a grid cell are already
known from [the release](releases/bam-1.4.39.md). This is a cross-check
of a new representation, with no new launch or held-out trajectory.

1. Start at the inward crossing of 3b in both phases, on the final fine
   and coarse grids of #436. Fit regular fields and velocities in powers
   of conformal distance squared across the disk of #438. Evolve the
   coupled equations in this basis through 2⁻²² b. Use degrees 4 and 6
   on both grids and degree 8 on fine. Halve the maximum harmonic step
   at degree 6 on fine. Keep failures. Compare the original solver while
   the disk still spans about 18 fine spacings at 2b.
2. Require relative errors below 1% for the reversal radius and below 1%
   in the Euclidean norm of the scaled second derivatives of log(W/x),
   log R and the packet scalar at 2b against an independent fit to the
   original solver. Require the Hamiltonian and momentum residuals
   normalized by the local rate scale of #436 below 10⁻⁴ at the axis
   and inside the central tenth of the evolving disk, sampled at crossings.
3. At 2⁻¹⁹ b check the initial electric norm of #438. Through the final
   three halvings check its coefficient and drive bounds and the spatial
   budget of #437, using the evolved coefficients. Predict they pass.
   Report the variation from changing order, incoming grid and time step.
   Seek agreement within 5% in the initial norm and the maxima of C and
   T L over the late crossings. A tiny absolute norm does not excuse a
   disagreement. Check the time normalization at b/16 in each evolution.
4. Test a mechanism for the late curvature. If nearby shells follow the
   same solution with a quadratic clock delay, then the three curvatures
   above should be parallel to the velocities. Infer the delay from log R
   alone at b/16. Predict the three scaled curvatures at each of the last
   four crossings with relative vector error below 5%, including both
   branches of the transverse reversal for the evolution as a whole.

All cutoffs are numerical diagnostics. Polynomial closure discards higher
coefficients which the wave operator can feed back into lower orders.
No calculation here certifies the infinite hierarchy, resolves initial
data below all scales or controls evolution after the final crossing.
