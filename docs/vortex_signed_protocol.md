# Signed characteristic response

Use both exact #447 launches, the #452 affine comparison and the
complex strip. Retain the signed, coupled first variation on both
families of characteristics. Separate nonlinear forcing, coefficient
and cell errors, and arithmetic error. Include arbitrary variation of
the data inside each cell. A signed evolution of just the cell averages
cannot establish a continuum bound.

Test half-width 3/128, the better of the two #452 widths at 1/8.
Compare signed path sums to componentwise absolute transport on the
same mesh. Require a matched refinement and report whether the
whole-slice continuum bound reaches 1/8, 1/4 and then 1/2. Report
the first failed target and all changes to the controls. Compare the
log radius and axis sign against #452. No inference of a later
crossing without continuous coverage and the incoming tail checks.
