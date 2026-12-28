# Energy estimate for the incoming packet evolution

Start with the #447 results including its failed half steps. Before
running the new solver, require a spatial wave-energy identity with
no uncontrolled boundary term. Keep all eight coupled fields, both
original phases, signs and actions. Keep the slow launch prescription.
Probe the spatial spectrum without time damping at three or more
resolutions. Look for the high-frequency positive-real-part branch
seen on the previous grid and verify that the slow pair survives.
Check constraints away from the evolution nodes. Attempt the incoming
interval for both phases with no added time filter. Record failures
and changes of method, including any change in how the constraints are
sampled or the fields transferred.

Derive a propagated error inequality for the actual coupled system.
Distinguish spatial consistency, time defects, initial discrepancies
and any truncated tail. State exactly which terms are enclosed and
whether the result implies the #446 or expanded #447 handoff. Numerical
agreement across steps or absence of growing eigenvalues alone does
not certify the original continuum evolution.
