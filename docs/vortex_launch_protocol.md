# Original launches and the b/2 target

Start with the #445 launches at the finer grid for each phase. Check
the continuum meaning of their initial data, including the axis and
reflection. Distinguish exact tests of a particular representation
from a test of the intended continuum limit. Check what is needed to
lift the numerical packet data to a smooth constrained slice.

Independently halve the whole-space time step ceilings, keeping the
packet, spatial grid and local continuation fixed. Compare the degree
four and six transfers to the padded #446 intervals. Keep the clock
convention and do not recenter on the new results. Report misses.
If necessary, test wider intervals separately with the continuous
verifier. Treat all fits and finite-resolution comparisons as diagnostics.

A full pass requires regular initial data satisfying both constraints,
a continuous bound on the evolution from zero and an analytic tail
at b/2, together with entry in a certified low-order box. An initial
obstruction or a numerical miss must be reported separately from a
continuum counterexample.
