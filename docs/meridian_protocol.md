# Maxwell flux across interior cuts of the evolving meridian

Register after starting the loaded delay scan, before running the closed
wave. The [review](https://github.com/davidmdrpi/geometrodynamics/pull/463#pullrequestreview-6576929999)
showed that attaching free lines repeats the unit-load problem. Remove
the loads completely. Reflect the evolved optical potential across the
equator and both poles on the section cover. For conformal distance L
from pole to equator the circle has length 4L. Take periodic Cauchy
data, with no subsequent injection or absorbing boundary. This is
the full meridian of the section on the cover, not an antipodal
projection of the radiation. The initial pulse breaks reflection symmetry.

## Launch and observable

Use the same 128 harmonic, q = 0.99350 and carrier frequency ω as in the
[delay test](delayed_maxwell_protocol.md). Center a packet at x = 0.50
and separately 0.85. In each case the support is center ±0.20,
with A = cos⁴(π(x−center)/0.4) inside and zero outside. Use

    k² = ω² − 128·129 F_static²,    phase = −∫ k dx,
    u = A exp(i phase),    u_t = (k A'/ω − i ω A) exp(i phase).

This is an initial prescription for inward motion. It need not be a pure
traveling eigenstate. Normalize once to unit initial canonical energy.
The metric perturbations entering F vanish at launch. Use identical data
between phases. The change in center alters propagation and arrival time.
It is not equivalent to delaying the port waveform.

Use both background grids, X = 100 plus and minus, X = 101 plus,
and static. Track signed Maxwell energy flux across ±0.30, with positive
out of the collar on each side. Integrate its positive and negative
parts separately after summing quadratures. These are net flow according to
the sign of the current, not an incoherent mode decomposition.
Record total and collar energy, with work on each. Read at t = 4, 6, 8.
Before t = 4 no light from the launch can have reached the left cut by
the long exterior route (distance at least 4L − 1.05 − 0.30).
After returns, flux through the left cut is no longer one-way transmission.

## Tests

Predict a resolved change in cumulative **net** left flux at t = 4
for at least one center, and opposite signs of that phase change at
the two centers. Compare to the +1% energy control. Predict at least
0.01 units of reverse flow through the left cut by t = 8 for both
centers and signs. Also report how the phase shifts change by t = 8.

Use #463's degree-eight elements and RK4, 80/120 cells in the collar
and 192/288 additional cells to each equator, mirrored on the other
half. Use 16/24 steps per 0.001. Require the original background gates,
global and collar energy residuals below 0.00015 sampled every 0.001,
and grid differences below 0.0005 in each energy, work and integrated
flux at the readouts. Resolve a phase sign only if the fine contrast
exceeds 0.0001, five times its grid change and five times the sum of
the two fine peak budget errors. Treat unresolved signs as undecided.
Require reverse flow to clear its threshold by five times the grid change.
No inference of indefinite capture, exterior universes or bulk confinement.
