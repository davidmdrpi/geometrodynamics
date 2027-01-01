# Does a second encounter undo the first?

Register before any new Maxwell runs. Generation of longer metric
histories is underway. The [review of #464](https://github.com/davidmdrpi/geometrodynamics/pull/464#pullrequestreview-6579086890)
found that even on the closed meridian the first response can reverse
when the wave starts later. Keep both original zero-time launches.
Do not reset the wave or the geometry between encounters.

## Time and signs

Use the [same periodic section and data](meridian_protocol.md) at
X = 100, both phases. Use X = 99, 101 at plus phase as energy
controls. Use the static carrier circuit 11.067 and exterior transit
8.641 calculated in #464. Read at 4, 15.067 and 26.134. Also record
the contrasts one unit either side to check timing sensitivity.
At the last readout only use the earlier neighbor. Include t = 8
as a replay check. These windows are fixed clocks. Do not count a
later window as a new encounter unless both phases receive at least
0.01 additional energy in the collar through the sum of the two
inward currents during that interval, and report which cut receives it.
This cannot assign individual paths to overlapping waves.

Use the **cumulative net energy out of the left cut** at −0.30
as in #464, minus phase less plus phase. Subtract inward flux even
when there is much circulation. Also measure signed leftward energy
at x = 0. As a work-independent comparison use the conserved
quadrature current of the same wave, with density −Im(u* u_t)
and leftward flux −Im(u* u_x). Divide by its initial integral.
It is a signed symplectic charge, not photon number. Report net
transport of this charge at both surfaces, global energy, work
and charge conservation. Check the change of charge between the
two poles against the fluxes there. Report both interval increments
and totals. Multiple crossings can count more than one initial unit.

For each cumulative phase contrast D relative to D(4) use the
following ratios, independently at each center. Predict a reversal
at one or both centers after the first return and no common pattern
of sustained amplification over both returns. Apply these predictions
to the energy at the left cut. The other observables are diagnostics.

| Ratio | Classification |
|---|---|
| below −0.25 | reversed |
| −0.25 to 0.25 | largely canceled |
| 0.25 to 0.75 | partly canceled |
| 0.75 to 1.25 | preserved |
| above 1.25 | amplified |

Require a resolved initial contrast above 0.0001. Withhold a class
if a boundary D(t) − b D(4) is within 0.00002 of zero, five times
its change on refinement or five times the sum of the corresponding
fine conservation errors weighted by 1 and |b|. Report reversals
even if they amplify magnitude. Sustained amplification means both
later values exceed 1.25 times the preceding one with the original
sign and the same margins. Distinguish energy from charge if they disagree.

## Numerical controls

Keep #464's launch and background checks, 384 and 512 modes, filter
20, through each time used. Stop at a failed constraint or axis
check (1e−6 every 0.005) or 0.001 log-radius mismatch. Only score
completed windows. If needed, refine the metric histories with the
same thresholds and report the original failure. No substitution of
a frozen geometry for a failed dynamical run.

Use an independent high-order uniform periodic wave solver with at
least 6000 and 8000 sites, resolving both quadratures. Require agreement
with #464 for net left energy at 4 and 8 within 0.0001, and agreement
between grids within 0.0005 in each cumulative energy and charge
transport and energy/work readout. Require global energy including work,
total charge and half-ring charge balance errors below 0.00015 at
sampled readouts. Retain indeterminate outcomes. Check a known traveling
solution, static work, direction and the sign of the conserved current.
No inference about trapping at infinite time, nonlinear backreaction
of the probe or topology change.
