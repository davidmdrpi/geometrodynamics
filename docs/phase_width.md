# Phase-plane widths bound frequency mixing

22 December 2026 · [Protocol](phase_width_prereg.md) · [Measurements](../experiments/closure_ledger/runs/20261222T192845Z_phase_width_probe/probe.json) · [Code](../geometrodynamics/waves/phase_width.py)

**The half-perimeters of classical phase ellipses give a two-sided bound on
Bogoliubov mixing.** For a fixed bounded symplectic automorphism, summability of
the geometric excess defined below is equivalent to unitary implementability on
the corresponding bosonic Fock space. This is a reformulation of a criterion for
quantizing a given map. It assumes a compatible complex structure.

In the [returning-wave detector](neck_launch.md) a counterterm multiplier fitted
at mouth angle 0.10 reduced the excess by factors of **6.62 and 9.41** at two
held-out angles. The detector's worst response error improved more modestly.
All four predictions and three numerical gates passed at both angles.

## From cuts to a phase circle

The [cut integral in Arithmetic tensor geometry](https://github.com/openai/math/blob/main/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L520-L557)
assigns a planar point set the half-perimeter of its convex hull. Take polygonal
approximations to the image of a unit circle. Write $W$ for this half-perimeter
divided by $\pi$. Equivalently, $W$ is the mean projected radius over directions.
A unit circle has $W=1$. This application borrows the width functional. The
arithmetic lower bound on tensor restrictions and the discrete rank argument
are separate results. Squaring the normalized width is an additional choice here.

Use normalized canonical pairs $(q_j,p_j)$ with $z_j=q_j+i p_j$. The
[antipodal construction](antipodal_complex_structure.md) recovers the free
complex structure on round $S^4$. The handle probe uses the free oscillator
coordinates of #418. Antipodal return on a finite handle is only approximate.

Vary the phase of one unit input $j$ and set every other input to zero. Under a
real-linear map $z'=\alpha z+\beta\bar z$, output $i$ traces the ellipse

$$
z'_i(\theta)=\alpha_{ij}e^{i\theta}+\beta_{ij}e^{-i\theta}.
$$

When $\beta_{ij}=0$ this circle has radius $|\alpha_{ij}|$. Its area divided by
$\pi$ is $W_{ij}^2=|\alpha_{ij}|^2$. For a projection with amplitude
$\langle v,f\rangle$ this gives the squared overlap. A passive splitter with
angle $\pi/4$ also contributes the efficiency factor $1/2$ in the detector target.
Area conservation alone gives no rule that selects one outcome in each trial.

## The bound

For a single block put $a=|\alpha_{ij}|$, $b=|\beta_{ij}|$ and
$D=a^2-b^2$. This signed determinant is the oriented area divided by $\pi$.
The perimeter is the integral of the speed around the phase circle, so after
a shift and doubling of the angular variable,

$$
W=\frac{1}{2\pi}\int_0^{2\pi}|a+b e^{it}|\,dt.
$$

The mean square bounds the square of the mean, giving $W^2\le a^2+b^2$.
For the other direction let $u=\max(a,b)>0$, $r=\min(a,b)/u$. For $r<1$,
expand the two conjugate square roots in $|1+r e^{it}|$ and average.
Only equal powers survive,

$$
W/u=\sum_{k\ge0}\binom{1/2}{k}^{\!2}r^{2k}\ \ge\ 1+r^2/4 .
$$

Continuity of the integral gives the same bound at $r=1$. The zero block is
trivial. Thus $W^2\ge u^2+\min(a,b)^2/2\ge a^2+b^2/2$, even for reversed
orientation. Subtract $D$ to obtain the blockwise inequality

$$
\frac32|\beta_{ij}|^2\le W_{ij}^2-D_{ij}\le2|\beta_{ij}|^2.
$$

The lower constant is approached for weak mixing at fixed nonzero $a$.
Pure conjugation attains the upper bound on a real block. Small mixing relative
to the direct coefficient therefore helps explain ratios near 1.5.

For a symplectic map each input's canonical pair has total signed output area
$\sum_i D_{ij}=1$ by preservation of the symplectic form. Summing over all
input and output pairs, **including the detector**, gives

$$
\frac32 B\le X\le 2B,\qquad
B=\|\beta\|_{\mathrm{HS}}^2,\qquad
X=\sum_{ij}(W_{ij}^2-D_{ij}).
$$

For $N$ canonical pairs this equals $X=\sum W_{ij}^2-N$. In infinite dimension
use the nonnegative block sum directly. On a separable one-particle space,
for a bounded invertible symplectic map with bounded inverse in the chosen
polarization, comparison of sums gives $X<\infty$ exactly when $\beta$ is
Hilbert–Schmidt. This is the [bosonic Shale criterion](https://arxiv.org/abs/2208.03487)
for implementing the transformation on ordinary Fock space. The numerical value
of $X$ can depend on the mode basis even though its finiteness is invariant
under unitary basis changes. No minimization law follows from implementability.

## Registered probe

[Registration 7a1dd9e](https://github.com/davidmdrpi/geometrodynamics/commit/7a1dd9ec70c0bc5effa682de0cf782494df22c0d)
preceded these two cases. Earlier exploration at 0.10 selected the multiplier
1.106394. Its preferred value changed with duration. We kept the same duration
$2b$ and froze the multiplier for both tests. Here $b$ is the neck radius.
The baseline uses a scalar flux, zonal sector $k=0$, detector frequency 5/2,
spacing $\pi$, cutoff $4/b$ and 40 steps per pulse width.

| Quantity | 0.09 | 0.12 |
|---|---:|---:|
| Canonical pairs | 248 | 140 |
| W1 baseline $X$ | 0.003409 | 0.004048 |
| Baseline $B$ | 0.002272 | 0.002698 |
| Baseline $X/B$ | 1.50045 | 1.50035 |
| W2 spacing $\pi/2$, $X$ | 0.48762 | 0.46264 |
| W2 counterterm removed, $X$ | 0.79483 | 1.04093 |
| W3 frozen multiplier, $X$ | 0.000515 | 0.000430 |
| W3 response error, baseline → frozen | 0.05769 → 0.05524 | 0.08990 → 0.08038 |
| W4 relative change in $X$, cutoff $5/b$ to $6/b$ | 0.00244% | 0.00292% |

Every symplectic defect was below $3\times10^{-13}$ and the largest blockwise
bound violation was below $7\times10^{-16}$. The direct average of projected
radii in 256 directions agreed with the elliptic-integral calculation of $X$
within $10^{-13}$ at both baselines. Mesh bisection changed baseline $X$ and
$B$ by less than 0.00001% and time-step halving by less than 0.6%.
The time-step effect exceeds the last cutoff change. W4 establishes stability
over a finite cutoff range at fixed time step.

## What would advance the physics

1. Derive the slow mode, restoring term and coupling from a dynamical throat
   action. Compare its predictions with these data without tuning to $X$.
2. Test additional angular sectors including their multiplicities. Establish a
   limiting canonical map and control the high-frequency tail before applying
   the infinite-dimensional criterion to the physical model.
3. Test a detector with discrete, exclusive records and a dynamically selected
   ensemble. The linear calculation leaves Born frequencies, the scale of
   action and interacting particle sectors open.

## Reproduce

~~~sh
OPENBLAS_NUM_THREADS=1 python -m experiments.closure_ledger.phase_width_probe
python -m pytest -q tests/test_phase_width.py tests/test_neck_launch.py
python scripts/check_probe_verdicts.py --only phase_width_probe --jobs 1
~~~
