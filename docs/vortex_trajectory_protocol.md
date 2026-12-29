# Signed launch and computed reference test

Keep both #447 launches and the #454 half-width 3/128. Enclose a
spatially resolved signed correction to the launch, including the
momentum correction and speed. Replace the affine packet and separate
quadratic response by one computed trajectory of all eight coupled
fields. Check its off-grid residual, the launch discrepancy and mixed
terms. Retain both characteristic families. No cancellation at the
axis may be assumed between independently evolved parts.

Compare at #454 mesh/window pairs 1024/80 and 1536/120. Check the
axis sign, whole-slice log radius error and coverage at 1/4, 5/16,
3/8 and 1/2. Use the same explicit affine comparison for physical
reporting when possible, and also report error about the computed
reference. A finite-grid run or samples without an interpolation
bound cannot pass. Report failed trials and any additional meshes.
Test the #454 quadratic subtraction after scaling the predictor.
