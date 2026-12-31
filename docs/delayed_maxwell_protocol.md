# Distinguishing phase, driving energy and the pulse clock

Register before new runs. The [#463 review](https://github.com/davidmdrpi/geometrodynamics/pull/463#pullrequestreview-6576929999)
found sign reversals with launch delay, about 0.15 percentage points rms
for both perturbations and a correlation of 0.63 on twelve delays. Ten
individual times were given. The two undisclosed times could overlap
this scan. The reversal is already known. We test shape and prediction
on a fixed grid. Use the [#463](finite_width_protocol.md) equal-stress
X = 100 pair, X = 101 plus, and also X = 99 plus for a symmetric
sensitivity estimate. Reuse its 384/512 backgrounds through t = 8.
Require its launch and background gates. Run a static control.

## Loaded collar

Keep ℓ = 128, q = 0.99350, D = 0.4, Z = 1. Shift the whole incoming
pulse including the carrier. Use starts 0 through 2.4 in steps of 0.1.
Read out at t = 8 and also at fixed age 5. Use the original two element
grids or an equivalent optimized implementation. Require absolute
grid differences below 0.0002 for T, reflected energy, E and W, and
peak sampled energy imbalance below 0.00005 throughout. Reproduce
the three original t = 6 start-zero T values and static control within
0.00002. Report changes of detected share and the energy budget.

Use minus less plus for phase y, plus at 101 less plus at 100 for e.
For each readout report means, rms and Pearson correlation over all
starts. Count a sign as resolved only above 0.0001, five times the
change in the contrast on refinement and five times the summed fine
peak energy residuals for its pair.

1. Predict both signs resolve and rms phase exceeds 0.001 at t = 8.
2. Can one small energy change mimic the phase response? Fit y = a e
   by least squares on the 13 even-index starts, without an intercept.
   Predict rms residual on the 12 odd-index starts exceeds half the
   rms of y on those starts. Report also the independent local
   control replacing e by (T101 − T99)/2.
3. Stronger alternative. On interior indices 1 through 23 fit y to
   a constant, that centered energy response and the centered delay
   derivative of T100 (step 0.1). Use even indices to fit and odd to
   evaluate. Predict the same relative residual exceeds 0.4 at t = 8
   and repeat this test at age 5. These are discrete templates, not
   bounds on arbitrary changes of energy, timing or spectrum.

Require full rank, rms phase on the evaluation set above 0.0001,
and ratios agreeing within 0.02 across grids. Withhold a threshold
decision within five times the grid change. Interpret fits as numerical
diagnostics on interlaced samples, not independent statistical data.

## Removing the loads

Separately test propagation on the complete reflected meridian of
the induced section, with its real time-dependent optical potential.
Use interior flux surfaces, including ±0.30, and account for energy
returning through them. Specify a source, time cuts and gates in a
second protocol before calculating that observable. No claim of
six-dimensional confinement, asymptotic transmission or topology change.
