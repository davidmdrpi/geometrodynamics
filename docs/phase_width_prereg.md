# Phase-plane widths and frequency mixing in the returning-wave detector

Registered 22 December 2026 against #418 at fca887d. This is the first probe in a
sequence on classical phase geometry and the conditions for Fock quantization.

## Prior information

An exploratory calculation already used a = 0.10, cutoffs 2/b through 8/b, a timing
control and removal of the counterterm. At cutoff 8/b with 80 steps per pulse width,
the normalized squared-width excess was 0.003565, against 0.48029 at spacing π/2
and 0.87054 without the counterterm. A fit at 0.10, cutoff 4/b and 40 steps
gave a counterterm multiplier 1.106394 for duration 2b. The preferred multiplier
changed with duration. Exploratory work also included 0.06 and 0.08.
These results motivated the thresholds. None counts as a prospective prediction.

## Mathematical input

Fix the free oscillator complex structure in normalized canonical coordinates.
Include the detector and **all** field inputs and outputs in the simulated sector.
For each input j run its unit phase circle through the full real symplectic map.
In output plane i let W_ij be the perimeter of the resulting ellipse divided by 2π
(the [arithmetic tensor geometry width](https://github.com/openai/math/blob/main/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L520-L557)
divided by π, extended by polygonal approximation). A segment is traversed twice.
Write D_ij for the signed determinant of that real block and β for the conjugate
block in z' = αz + β conjugate(z). Measure

- X = sum over i,j of (W_ij² − D_ij), equal to sum W_ij² − N for N canonical pairs,
- B = sum |β_ij|², and E = the worst detector response error of #418.

The derived inequality 1.5 B ≤ X ≤ 2 B is a check on implementation. Its
infinite-dimensional version assumes a fixed bounded symplectic automorphism
and sums nonnegative terms. A finite sequence of discretizations cannot prove
implementability of a continuum map.

## Prospective cases and predictions

Hold out mouth angles a = 0.09 and 0.12. Use the k = 0 flux coupling of
[neck launch](neck_launch.md), duration 2b, frequency 5/2, three contacts with
angle π/4, spacing π, counterterm multiplier 1, cutoff 4/b, order 12, original
mesh and 40 steps per pulse width unless varied below. Each prediction must hold
at **both** angles. All variations change one setting at a time.

- W1. X < 0.01 and X/B < 1.51 with B positive.
- W2. Each control (spacing π/2, multiplier 0) gives more than 50 times the baseline X.
- W3. At the frozen multiplier 1.106394, X falls below half its baseline value
  **and** E does not increase. Report the two parts separately. No refitting.
- W4. At fixed 40 steps the relative change in X from cutoff 5/b to 6/b
  is below 2% of the 5/b value. This tests a finite range only.

## Numerical gates and decision

- G1. Every registered map has max-entry symplectic defect below 1e-8 and
  each block obeys the inequality within absolute 1e-10.
- G2. At both baseline points, independently integrate projected radii over
  256 equally spaced directions in [0, π). The resulting X must agree with
  the elliptic integral to absolute 1e-7.
- G3. At each baseline, mesh bisection and time-step halving separately change
  X and B by less than 5% relative to baseline.

A failed gate means unresolved. Otherwise report every failed prediction, even
if the mathematical bound holds. W3 tests transfer of an empirical parameter.
The experiment supplies the contact schedule, flux, complex structure and
counterterm. It cannot establish a variational law, Born outcome frequencies,
the scale of action or emergence of interacting QFT.
