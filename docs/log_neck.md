# Do the sharp peaks survive when their stresses drive the motion?

[Protocol before the runs](https://github.com/davidmdrpi/geometrodynamics/commit/6845117de9083ff805a28da8d96da4c66e1a3de2) · [Solver](../experiments/closure_ledger/antipodal_network/log_neck.inc) · [Trajectories](../experiments/closure_ledger/runs/20261220_log_neck/evolution.json) · [Peak traces](../experiments/closure_ledger/runs/20261220_log_neck/peaks.csv) · [Force comparison](../experiments/closure_ledger/runs/20261220_log_neck/traction.json)

**With the matched angular trigger, live feedback changes the early radial impulse by at most 0.016% of the control peak on the 64- and 128-panel grids.** At 128 panels the largest node share changes from 9.195% to 9.203% in N and from 17.740% to 17.729% in D. With a free scalar at the waist (N), the largest early node energy occurs at the waist on all three axial grids. With a fixed scalar (D), it occurs about a sixth of the way to the rim. The sharpest local angular layer has little effect on the early radial impulse at fixed refinement schedule. When refinement starts matters more. Late impulses remain sensitive to the timestep. The [temporal study](temporal_neck.md) separates integration error from the timing of angular refinement.

The model is the [supported square-root neck](canonical_neck.md) with a linear exterior. The radial waist is free in both cases. There are five cosine harmonics per field, even windings 0–8 for radius and odd windings 1–9 for the scalar. The same four-cycle level-one rim force acts from rest with amplitude 0.744780 in N and 0.779821 in D. The force and supports are prescribed. This experiment tests the evolution of a conditional throat model.

![Largest node energy versus time and temporal mean energy inside four shrinking waist intervals, for both boundary conditions and three axial grids](../experiments/closure_ledger/runs/20261220_log_neck/localization.png)

The top curves follow the largest angularly integrated node at each output, wherever it is located. The lower curves use fixed waist intervals and average over the entire plotted time range, 4 to 5.30. The figure uses the earlier angular refinement described below.

## Why the force can be much better resolved than the density

At one angle let $x=(r_Z,\Phi_Z)^T$, $y=(r_\phi,\Phi_\phi)^T/r$, $v=(r_t,\Phi_t)^T$ and define

$$
G=I+xx^T+yy^T,\qquad D=\det G,\qquad Q=\det(G-vv^T)=D(1-v^TG^{-1}v).
$$

For $L=-r\sqrt Q$ the local momentum and the axial derivative at fixed velocity are

$$
p_{\rm loc}=\frac{rD}{\sqrt Q}G^{-1}v,\qquad
L_x=-r\sqrt Q\,(G-vv^T)^{-1}x
=-r\sqrt Q\,G^{-1}x-(v^TG^{-1}x)p_{\rm loc}.
$$

The second equality follows by inverting the rank-one update. It also applies with $y$ in place of $x$. At the symmetry axis $y=0$. The singular part of the axial traction is thus a smooth factor times the momentum density. The solve already fixes integrals of that density against the retained modes. The factor varies with angle and axial side, so the projected force can still change. This helps explain why sampling a spike poorly at fixed velocity can give a large energy discrepancy while re-solving at fixed momentum gives nearly the same load.

On the six [saved states](../experiments/closure_ledger/runs/20261220_canonical_neck/layers.json) the [independent check](../experiments/closure_ledger/antipodal_network/log_traction.py) uses the earlier high-resolution velocity solution. It differentiates the full three-coordinate metric determinant by complex step, integrates in log angle down to $\log(2\phi/\pi)=-240$ and includes the adjacent-node fluxes. The comparison is for the selected node's contribution to the three nodal load vectors, before rest subtraction. Each error is the infinity norm of the difference divided by the reference infinity norm.

| Angular solve at fixed projected momentum | Largest relative force error |
|---|---:|
| Previous 160-panel cap | $9.60\times10^{-5}$ |
| Live logarithmic rule | $1.76\times10^{-8}$ |
| Half core width and 16 Gauss points | $4.40\times10^{-9}$ |

The live log margins agree with the earlier independent solves to $4.3\times10^{-6}$ absolute and node excess energies to $2.5\times10^{-9}$ relative. These checks address the six local inversions. Trajectory errors require separate tests.

## What changes during a step

Positions and projected momenta remain the state. At each RK4 stage a node starts with its current angular rule. The initial rule uses 10 panels per quadrant. If the sampled minimum of $Q/D$ falls below $\tau(10/P)^2$ at panel count $P$, retry the step after doubling that node's resolution. The matched setting is $\tau=0.06$. At the last promotion, ordinarily from 80 to 160, switch permanently to the composite rule. The uniform rule remains available for a Newton predictor and between-angle probes. A failed logarithmic solve stops the run.

For every incident axial half-element $s$ add an unknown $\ell_s$ and impose

$$
q_s=D_s(0)e^{\ell_s},\qquad Q_s(0)-q_s=0,\qquad
p=M_b v_{\rm modes}+\sum_{s,j} w_{sj} T_j^T p_{{\rm loc},sj}.
$$

Here $T_j$ evaluates free Fourier velocities, $M_b$ is the rim's band mass where applicable, and $w$ includes axial and angular weights. The two one-sided slopes share velocities. The fixed components are eliminated. Newton with backtracking requires a maximum momentum residual below $2\times10^{-9}$ per unit axial spacing and an absolute axis residual below $2\times10^{-13}D_s(0)$. Extremely small margins are inferred from the integrated momentum constraints. They cannot be measured to relative precision by subtracting two rounded velocity terms.

Evaluate $Q_s(\phi)$ as $q_s+[Q_s(\phi)-Q_s(0)]$, expanding the difference with $\cos(m\phi)-1=-2\sin^2(m\phi/2)$. Direct subtraction in a prototype stalled Newton on three of the four standard long runs. This difference formula removes the cancellation without raising the acceptance tolerances.

In the core $0\le\phi\le c=5\times10^{-5}$ radians approximate $Q=q+b(\phi/c)^2$ with $b=Q(c)-Q(0)$. The mean inverse root is

$$
I=\int_0^1\frac{du}{\sqrt{q+b u^2}}=
\frac{\operatorname{asinh}\sqrt{b/q}}{\sqrt b}\quad(b>0).
$$

Use the arcsine continuation for negative $b$ and a series near zero. The Newton derivatives are $I_\ell=-1/(2\sqrt{q+b})$ and $I_b=(1/\sqrt{q+b}-I)/(2b)$. This core approximation freezes smooth numerators at zero and uses $1/I$ for the regular root terms. It introduces a small consistency error. Outside the core, use 10-point Gauss integration on log-angle panels through 0.16 radians, then 16 equal panels to $\pi/2$. The same reconstructed velocities and samples set both $\dot q$ for the position modes and $\dot p$ through the radial load and axial and angular stresses. No high harmonics are added to the state.

At every stage check uniform probes at twice the current panel count, with eight times that count at outputs. On promoted nodes also double the composite panels at outputs. This tests residuals and energy at fixed velocity, sharing the core approximation. The separate half-core run tests that approximation. The code guards against nonpositive sampled determinants and radii, failed inversions and a log margin below −640. A finite set of probes cannot exclude a missed off-axis zero.

## First window and refinement sensitivity

Let $h$ be the axial distance from the waist to the rim. Sum $r(D/\sqrt Q-\sqrt{G_{11}})$ with the angular and axial endpoint weights. This measures excess above the static surface at the **current** shape, excluding the exterior. It is a localization diagnostic. It does not include all the terms in the Hamiltonian. A node gets both incident half-element weights where present. The old saved states were picked by peak pointwise density. Here the peak maximizes **integrated node energy** over space and output times through 5.30. Divide by the actual rim work $W=\int F\,\dot\Phi_1\,dt$ through that window. The pulse ends at about 1.89. At 256 panels the work is 0.08797 (N) and 0.08966 (D).

For radial impulse use $I_r(t)=\sum_{i=0}^{n-1}p_{r,0,i}(t)$. Initially zero, this is the time integral of the summed free mean-radius forces, including the model's equilibrium correction. The fixed rim is excluded. This generalized impulse does not measure translational mouth recoil. The archive also records winding two and the two waist-only components. For trajectories $a,b$ the reported change is $\max_t|I_a-I_b|/\max_t|I_b|$ over the stated common window. Radius differences are absolute sup differences of the sampled minimum-radius histories.

* **Matched control.** Keeping the standard promotion threshold and replacing only the last rule changes the impulse through 5.30 by 0.00088% and 0.0121% (64 N and D), then 0.00413% and 0.0159% (128 N and D). The largest radius-history difference is $4.0\times10^{-5}$. Through time 25 on 128 panels the discrepancy between excess energy and its finer re-evaluation at fixed velocity drops from about 7.6% and 15.7% of work in the old runs to 1.1% and 1.2% in the standard-step live runs.
* **Inside the layer.** Halving $c$ and increasing the Gauss order to 16 changes the early impulse by less than $1.4\times10^{-9}$ relative across those four live runs. Changing only the last promotion depth on 64 panels leaves the large angular discrepancy in place. Depths 1–4 can move the D log minimum from about −45 to −64.
* **Before the layer.** As an exploratory follow-up, increase $\tau$ from 0.06 to 0.24 and 0.60. This acts at every level, including nodes that never reach the composite rule. At 128 panels, changing 0.06 to 0.60 moves the impulse by 1.31% (N) and 2.25% (D). Changing 0.24 to 0.60 moves it by 0.22% and 0.39%. With 0.60, the early angular re-evaluation discrepancy is below 0.013% of work on all three grids. That diagnostic measures quadrature consistency at fixed velocity. It is not a trajectory error bound.

At the matched threshold 0.06, 256 panels give 10.18% at time 5.07 in N and 20.00% at $Z/h=0.164$ in D. Earlier promotion changes which N pulse wins. The smallest log margins progress from −41 to −78 to −178 in N and from −64 to −115 to −242 in D as the grid doubles. The inferred determinant fraction approaches the velocity boundary extremely rapidly. This trend alone cannot establish a continuum zero.

The following exploratory early results use $\tau=0.60$ and the standard step. The smallest log margin covers the run through 5.30, so it need not occur at the node-energy maximum.

| Sector | Panels per piece | Peak time | $Z/h$ | Peak / work | Smallest $\ell$ | Minimum radius |
|---|---:|---:|---:|---:|---:|---:|
| N | 64 | 4.79 | 0 | 11.40% | −37.1 | 0.65862 |
| N | 128 | 5.08 | 0 | 9.07% | −77.6 | 0.65931 |
| N | 256 | 4.78 | 0 | 10.23% | −171.4 | 0.65949 |
| D | 64 | 4.97 | 0.17188 | 22.77% | −68.7 | 0.65838 |
| D | 128 | 4.95 | 0.17188 | 17.42% | −99.6 | 0.65741 |
| D | 256 | 4.97 | 0.16797 | 21.98% | −270.1 | 0.65702 |

On 128 panels halving the timestep gives 9.05% and 17.74% at the same locations and sampled times, with impulse changes of 0.015% and 0.123%. These changes are smaller than the axial-grid spread. Peak heights are nonmonotone and the larger of two N pulses switches with resolution.

### How much stays close to the waist?

To avoid picking different peaks, also average the waist excess over $4\le t\le5.30$ by the trapezoidal rule. This time window and the following diagnostic were selected after examining the traces. For each width $\delta$ use the mean energy $E_\delta$ in $[0,\delta]$. The last column gives $\log_2(E_{h/32}/E_{h/64})$. A smooth nonzero limiting density would give one at small widths. For an atom dominating both intervals it would approach zero.

| Sector | Panels | $h/8$ | $h/16$ | $h/32$ | $h/64$ | Inner slope |
|---|---:|---:|---:|---:|---:|---:|
| N | 64 | 9.64% | 6.31% | 4.27% | 2.98% | 0.515 |
| N | 128 | 10.06% | 6.69% | 4.73% | 3.53% | 0.423 |
| N | 256 | 10.31% | 6.92% | 5.00% | 3.89% | 0.362 |
| D | 64 | 5.99% | 3.07% | 1.60% | 0.82% | 0.968 |
| D | 128 | 6.06% | 3.05% | 1.57% | 0.80% | 0.968 |
| D | 256 | 6.20% | 3.09% | 1.59% | 0.81% | 0.970 |

At 256 panels halving the width retains 78% in N and 51% in D. The D spike lies outside all four waist intervals. This comparison says nothing about the regularity at that off-waist spike. In N the innermost interval contains only one, two or four elements. A narrow smooth profile, an integrable cusp and a limiting point mass remain distinguishable only with additional resolution. No continuum concentration follows from these data.

## How far can the dynamics be trusted?

Use the matched threshold 0.06 here. The standard timestep is $0.01/\lceil n/18\rceil$ and outputs are spaced by 0.01. At each promotion re-solve at identical canonical state on the old and new rules and accumulate the signed change in Hamiltonian $J$. Raw and adjusted errors are $\max|H-W|/W_{\rm end}$ and $\max|H-W-J|/W_{\rm end}$, respectively. The adjusted error measures the remaining numerical imbalance. Rule changes are themselves a numerical error source. Subtracting their contribution can increase the measured error when other errors have the opposite sign.

| Sector | Panels | Step | Min radius to 25 | Raw | Final $J/W$ | Adjusted | Impulse change vs matched uniform cap |
|---|---:|---:|---:|---:|---:|---:|---:|
| N | 64 | 1 | 0.64726 | 2.360% | 0.262% | 2.621% | 0.037% |
| D | 64 | 1 | 0.65499 | 3.389% | 0.326% | 3.715% | 0.232% |
| N | 128 | 1 | 0.64189 | 1.438% | 0.306% | 1.744% | 0.195% |
| D | 128 | 1 | 0.65331 | 2.404% | 0.326% | 2.729% | 1.084% |
| N | 128 | 1/2 | 0.64209 | 0.271% | 0.306% | 0.413% | 1.438% |
| D | 128 | 1/2 | 0.65357 | 0.263% | 0.295% | 0.482% | 1.576% |

At the half step the 128-panel N and D runs perform 521,509 and 1,121,900 logarithmic solves including outputs and retries. The maximum sampled residual per unit axial spacing on the doubled composite rule is below $2\times10^{-9}$ in both. These small local errors coexist with strong late timestep dependence.

| 128 panels, live rule | N impulse change | D impulse change |
|---|---:|---:|
| Standard to half through 5.30 | 0.016% | 0.240% |
| Standard to half through 8 | 2.513% | 4.852% |
| Half to quarter through 8 | 0.242% | 2.037% |
| Standard to half through 25 | 19.749% | 38.001% |

Each row normalizes by the coarser run's peak over that interval. Comparing standard and half steps with the full-interval normalization, the first sampled differences above 1% occur at 7.56 (N) and 6.55 (D). The minimum-radius histories differ by as much as 0.00948 and 0.02164 through time 25. The quarter-step check was extended to 8 after seeing the drift and does not cover 25.

**Interpretation.** The localized energy and its dependence on the scalar boundary condition persist in this truncation. The comparison gives no evidence of pinch-off over the sampled interval. The log margin measures approach to a velocity limit. Radius is measured separately. The next discriminating test is to control the timestep locally through the secondary pulses, repeat the earlier angular refinement over the full history, and vary the harmonic cutoff. A continuum claim also needs axial convergence at fixed physical widths before taking the widths to zero.

## Reproduction

Run the following from the repository root with the scientific Python dependencies and a C++17 compiler. The [driver](../experiments/closure_ledger/antipodal_network/log_neck.py) compiles the shared solver once, then runs six trials concurrently. The 40 trajectories include 12 long runs with matched controls, two quarter-step runs to 8 and 26 first-window runs. The force check uses the six states already archived in the preceding study.

~~~sh
python -m experiments.closure_ledger.antipodal_network.log_traction
python -m experiments.closure_ledger.antipodal_network.log_neck
python -m experiments.closure_ledger.antipodal_network.plot_log_neck
python -m pytest -q tests/test_log_neck.py tests/test_canonical_neck.py
~~~

In the JSON, order zero denotes the uniform cap, refine is the timestep divisor, and depth counts doublings. Early, through_8 and whole cover the available data through 5.30, 8 and 25 respectively. A nonzero stop records a failed run. Statuses 1–5 are inherited from the canonical solver, 6 is the constrained logarithmic inversion and 7 the doubled-rule audit. The force and impulse arrays retain the radial mean and quadrupole separately. The CSV contains the plotted traces, with fixed equal to 1 for D and 0 for N.
