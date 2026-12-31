# Solver change before evaluating the equal-stress exits

The first [protocol](equal_stress_protocol.md) pair failed the constraint
test at t = 3.250 and 3.215 on 1536 points, and at 2.290 and 2.345 on
2048. Refining to 2560 and 3072 made the earliest failure even earlier.
With a high-frequency filter (rates 100 and 600 at 1536) the plus run
still failed at 4.030. These are failed numerical trials, not evidence of
a physical instability.

A pilot on the plus background with compensated updates, 32nd-order
differences, the eighth-order DOP853 formula and a velocity filter reached
t = 6 at 1280 points. Production backgrounds have started. No new rays
have been traced. This is a supplementary numerical test because the
integrator and stencils have changed.

1. Freeze 1280 and 1536 points, respectively 1 and 2 fixed DOP853 steps
   per 0.001, radius 16, velocity damping rate
   40 sin(k Δx/2)^16 for both, including both controls on 1280.
   Use the original ray steps and gates. For the positive control
   require the two #461 exits at q = 0.99448 within 0.002 of 4.57479
   and 3.15708 respectively, with the original sides.
2. Keep the same predictions and score. Neither initial-stress launches,
   energy, detectors, time window, nor incidence grid changes.
3. If we obtain a passing background pair, also check sensitivity to
   removing the velocity filter at 1280. Report separately whether
   that run passes the constraints and whether any classifications
   change. Keep this separate from the two-grid result.
