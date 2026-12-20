# Can a momentum solver resolve the energy at the waist?

[Protocol before the runs](https://github.com/davidmdrpi/geometrodynamics/commit/eb73beb2ae8a04f9916757b6617c5b83c381a5b6) · [Canonical integrator](../experiments/closure_ledger/antipodal_network/canonical_neck.cpp) · [Run summaries](../experiments/closure_ledger/runs/20261220_canonical_neck/momentum.json)

**With adaptive angular quadrature both sectors reach time 25 at nominal level one. At fixed quadrature the refined free-waist runs reproduce the violation near 16.855.** The six saved peaks sit numerically at the velocity limit of the truncated model. Re-solving at fixed momentum checks the inversion. The trajectories have not shown convergence in axial spacing, angular quadrature or Fourier cutoff. Even after resolving a very narrow angular layer, a single axial node carries roughly 9–10% of delivered work at the free waist and 17–23% off the fixed waist. These are projected, grid-dependent states. The [follow-up evolution](log_neck.md) feeds the sharper reconstruction into the velocities and stresses at every stage on promoted nodes.

![Energy in the peak axial node at fixed velocity and fixed momentum, density versus angular resolution, and reconstructed velocity margins](../experiments/closure_ledger/runs/20261220_canonical_neck/canonical.png)

The upper bars compare three evaluations at the same saved node and time. The first uses the evolution rule. The second reintegrates its velocity at much finer resolution. The third solves again for the same momentum. The lower left holds the axial grid at 64 panels and changes the angular cap. The lower right shows the dimensionless distance to the velocity boundary after the local re-solve. The dotted line marks the scale where direct subtraction from unity loses precision.

See [what this implies for the two-time history](throat_closure_status.md).

## What is being tested

In [the previous experiment](stress_limit.md) the level-one free-waist reconstruction reached $X<-1$ between integration angles at time 16.86. The square-root action then has no real value there. The evolution had passed the checks at the integration angles, with a small global work error. That leaves two distinct questions. Can one evolve through this interval while keeping the sampled velocities admissible? Does the resulting energy distribution converge?

Use the same supported catenoid, linear scalar exterior, fixed rim and four-cycle winding-one drive from rest. N and D mean free and fixed scalar data at the waist. The radial waist is free. All strong runs use the original level-one force in each sector. The square-root action remains a conditional model chosen by requiring coincident wave cones. The rim support, exterior and forcing remain prescribed.

## Inverting the actual momentum map

On an axial element endpoint write the two spatial gradients as $a=(r_Z,r_\phi/r)$ and $b=(\Phi_Z,\Phi_\phi/r)$ and put

$$
A=1+a\cdot a,\quad B=1+b\cdot b,\quad C=a\cdot b,\quad D=AB-C^2,
\qquad M=\begin{pmatrix} B&-C\\-C&A\end{pmatrix}.
$$

Let $v$ be the vector of free Fourier velocities at this axial node. At angular sample j, $T_jv=(U,W)$ evaluates radial and scalar velocities. Set $G_j=T_j^T M_j T_j$. The determinant of the extended induced metric, divided by $-r^2$, is

$$
Q_j=D_j-v^TG_jv=(A_j-U^2)(1+X_j).
$$

For positive r the timelike domain is $Q_j>0$. It implies $A_j-U^2>0$ by completing the square in W. Each angular constraint cuts out a convex set in v. At fixed positions the velocity-dependent terms in the Lagrangian at this node are

$$
L(v)=-\sum_j w_j\sqrt{Q_j}+\tfrac12 v^T M_b v ,
$$

where $w_j$ includes radius and the angular and axial weights. The sum includes both one-sided gradients at interior nodes. At the rim $M_b$ contains the exterior half-element scalar mass. The band interior has a diagonal linear inversion.

The canonical variable stored at the node is $p=L_v$. For each right-hand-side evaluation we minimize $L(v)-p^Tv$ over the common domain. Its Hessian is

$$
M_b+\sum_j w_j\left(\frac{G_j}{\sqrt{Q_j}}
+\frac{(G_jv)(G_jv)^T}{Q_j^{3/2}}\right).
$$

The angular evaluation maps together see every free coefficient, making the Hessian positive definite. The sampled domain is bounded in those coordinates. At its boundary a small radial step toward zero decreases the objective by order $\sqrt{\epsilon}$ from the active samples, dominating the other order-$\epsilon$ changes. Hence each finite p has a unique interior solution on a regular finite grid. Inverting the momentum at each angle independently would generally give velocities outside the retained Fourier space.

A damped Newton solve bounds the step using the positive roots of the constraints along the search direction. If the solve takes 14 iterations, use a second formulation for a new initial guess. The identity $2\sqrt Q=\min_{\lambda>0}(\lambda Q+1/\lambda)$ gives the dual objective

$$
\min_{\lambda_j>0}\left[
\sum_j w_j(D_j\lambda_j+1/\lambda_j)
+p^T\left(M_b+\sum_j w_j\lambda_jG_j\right)^{-1}p
\right].
$$

At the solution $\lambda_j=1/\sqrt{Q_j}$. A Schur complement keeps the linear solve at the size of the free velocity vector. The original momentum equation and domain checks still determine acceptance. The maximum component residual is scaled by $\max(\Delta Z,\|p\|_\infty)$. The tolerance is $2\times10^{-10}$ initially and $2\times10^{-8}$ after the restart. The integrator never clips a returned velocity.

Use $\dot q=v$ and $\dot p=L_q+f$ with the same rest-area correction as before. In $L_q$ the recovered velocity is held fixed because the Legendre transform cancels its derivative. RK4 integrates the drive work $\int f(t)W_1(t)\,dt$ using the same stages.

## Angular refinement and energy accounting

K retains K shape harmonics and K scalar harmonics in the [original reflection sector](quadrupole.md). K is fixed within a trajectory. The adaptive variable is the number P of quadrature panels per quadrant at each axial node. Start at $P=2K$. At each RK stage inspect twice the current angular resolution. Every 0.01 also inspect eight times the current resolution. Double the local rule if the minimum sampled $Q/D$ falls below $0.06(2K/P)^2$ and the cap allows it. The threshold is a numerical choice motivated by the quadratic variation near a smooth minimum. Never coarsen. The main adaptive cap is $32K$. At the cap a nonpositive sample stops the calculation. The test checks neither every angle nor the interiors of axial elements.

Retry the whole step from the saved $q,p$ after a rule change. Compute $\Delta H$ from the two projected Legendre transforms at that same starting state. The archive records the signed sum, total absolute change, raw energy imbalance and the remaining error $H-H_0-W-\sum\Delta H$. The latter alone cannot validate the angular reconstruction.

At each output, measure the energy above instantaneous spatial area per $dZ\,d\phi/\pi$,

$$
e=r\left(\frac{D}{\sqrt Q}-\sqrt A\right)\ge0 .
$$

It includes wave energy and motion of the surface. Integrate e on the neck and in $0\le Z\le h/m$ for $m=8,16,32,64$, where h is the axial half-length. Normalize by actual delivered work. Reintegrate the **same positions and velocities** on the eightfold angular check grid. The discrepancy measures how well the numerical rule integrates this reconstructed field. It is distinct from changing the rule at fixed momentum, which changes the velocity itself. Neither rule is an exact reference.

## What survives refinement

Use 128 axial panels per piece and K = 5. The default step is 0.00125 here. The previous velocity solver first reported an invalid sample at 16.86 on its finer time grid. The **fixed** ten-panel momentum solver finishes at the default step, but halving and quartering that step detects an invalid mid-angle at the waist at 16.85469 and 16.85547. Its last regular sample is 16.85 in both cases. The finest fixed control has a global balance error of only 0.0073% of work through that sample. This is an angular reconstruction failure that persists across time integrators.

The **adaptive** runs below all reach 25. Columns after the radius are percentages of delivered work. The jump column gives the signed cumulative change from refining the integration rule. Balance is the largest absolute error after accounting for that change. The final column is the largest absolute discrepancy when reintegrating the same fields on the denser grid.

| Sector | Step | Least sampled radius | Jump | Balance | Angular discrepancy |
|---|---:|---:|---:|---:|---:|
| N | 0.00125 | 0.641879 | 0.305% | 1.745% | 7.57% |
| N | 0.000625 | 0.641904 | 0.326% | 0.413% | 7.60% |
| D | 0.00125 | 0.653345 | 0.335% | 2.737% | 15.68% |
| D | 0.000625 | 0.653609 | 0.310% | 0.479% | 15.67% |

Relative to the rest radius 0.708073, the smaller step gives about 9.35% local narrowing in N and 7.69% in D. These minima span the whole adaptive run. The original fixed control terminates early on the smaller step. Through the common time 16.85 the N minimum is 0.641904 with refinement and 0.640714 without. The small difference in radius does not resolve the energy discrepancy.

### Evidence for localization

Take the maximum in each axial neighborhood separately through 5.30, which includes the first sharp peaks. Use the adaptive evolution rule, K = 5 and the default timestep at each resolution. Percentages refer to excess energy divided by work.

| Sector | Panels | Within h/8 | Within h/16 | Within h/32 | Within h/64 |
|---|---:|---:|---:|---:|---:|
| N | 64 | 20.58% | 17.77% | 14.04% | 12.45% |
| N | 128 | 20.70% | 18.09% | 15.07% | 12.68% |
| N | 256 | 21.45% | 18.42% | 15.75% | 13.66% |
| D | 64 | 20.46% | 12.39% | 6.87% | 3.78% |
| D | 128 | 20.39% | 12.38% | 6.80% | 3.68% |
| D | 256 | 20.38% | 12.37% | 6.88% | 3.78% |

The N peak is at the waist. The D peak is at $Z/h=0.164$–0.172 inside the neck. The D waist contains progressively less energy in narrower neighborhoods. The axial grid changes the peak density in both sectors. At 64 axial panels, increasing the cap from 40 to 160 to 320 angular panels gives peaks of 99.6, 372.6 and 717.3 in N and 219.1, 824.1 and 1589.8 in D. Simply plotting a larger maximum would be misleading.

Changing the field truncation matters as well. At 64 axial panels, the largest sampled fraction within h/64 over the full run is 6.81%, 12.45% and 14.38% in N for K = 3, 5 and 7. In D it is 4.68%, 3.78% and 4.08%. The cap also scales with K. Neither a unique localized fraction nor a continuum limit follows.

## A sharper test at fixed momentum

This exploratory check asks whether the sampled energy spike disappears when the actual momentum constraints are preserved. For each sector and axial grid, select the largest sampled excess density through 5.30 at K = 5 with cap 160. Save the node positions, both one-sided gradients where applicable, the ten integrated momenta and the reconstructed velocities. All six peaks lie on the drive axis. The [local solver](../experiments/closure_ledger/antipodal_network/canonical_layer.py) uses all angles in the quadrant with a logarithmic change of variables. The output [includes the six states](../experiments/closure_ledger/runs/20261220_canonical_neck/layers.json) so this test can run without replaying the trajectories.

Near a quadratic minimum $Q\simeq\epsilon+c\phi^2$, the height grows as $1/\sqrt{\epsilon}$ but the integral grows only logarithmically in $1/\epsilon$. A trapezoidal endpoint contributes in proportion to $1/(P\sqrt{\epsilon})$. Near-linear peak growth with P can therefore coexist with almost unchanged integrated energy. For bounded smooth coefficients and fixed nonzero axial weight, positive radius and finite energy actually exclude a zero at an angular minimum. A uniform upper curvature bound gives $Q\le\epsilon+C\phi^2$ nearby, so the energy integral diverges at least logarithmically as $\epsilon\to0$. This argument is not uniform as the axial cell size goes to zero.

Solve for nine direction ratios and the log of $Q(0)/D(0)$ on the most constrained side. The missing velocity scale follows from this last variable. First match the momentum component on the old velocity ray. Then solve all ten equations. To keep the small gap, expand $R=r^2Q$ as a finite cosine polynomial and evaluate

$$
R(\phi)=R(0)-2\sum_{m\ge1}c_m\sin^2(m\phi).
$$

Multiplication by $r^2$ cancels the angular denominators. At K = 5 the largest possible winding is 50, so 32 cosine intervals on the quadrant suffice. The axis term is computed from the log gap directly. Integrate in $\log(2\phi/\pi)$ with Gauss quadrature. Extending the lower limit from −300 to −360, increasing the order from 16 to 24 and the cosine intervals to 48 changes the log gaps by less than $10^{-8}$. Direct evaluation of the original graph momenta with 120-digit arithmetic, without the cosine subtraction, gives maximum absolute residual divided by $\Delta Z$ below $4\times10^{-14}$. The inputs remain double-precision trajectory data.

| Sector | Panels | Time | Reconstructed Q/D on axis | Peak node excess / work |
|---|---:|---:|---:|---:|
| N | 64 | 5.06 | $1.08\times10^{-18}$ | 10.36% |
| N | 128 | 5.08 | $1.02\times10^{-33}$ | 9.19% |
| N | 256 | 5.10 | $4.90\times10^{-74}$ | 9.97% |
| D | 64 | 4.96 | $9.97\times10^{-20}$ | 22.95% |
| D | 128 | 5.02 | $2.93\times10^{-50}$ | 17.66% |
| D | 256 | 4.95 | $2.76\times10^{-89}$ | 17.31% |

These are normalized determinant margins, distinct from the previous $1+X=Q/(A-U^2)$. The small numbers describe the inversion of **these saved momenta**. They are not estimates of a universal physical scale. A node carries the quadrature weights of its adjacent half-elements, just one at the waist. Its energy is a different measurement from the integral over an axial interval above.

Holding velocity fixed on the finer rule retains about 10–33% of the original nodal excess. Re-solving at fixed momentum changes each velocity coefficient by less than $3.4\times10^{-5}$ and recovers the original nodal energy to within 0.002%. The large angular discrepancies thus diagnose sensitivity of the inverse map. Agreement at isolated nodes gives no guarantee about accumulated force or phase errors.

**Next test.** Put the logarithmic solve inside the evolution where the angular quadrature loses accuracy. Compare the resulting integrated traction, momenta and active region on jointly refined axial, angular and time grids. Until then the evidence supports localization in the projected model. It cannot distinguish a continuum concentration from energy confined to a shrinking numerical cell, and there is no demonstrated pinch-off.

## Reproduction

The [driver](../experiments/closure_ledger/antipodal_network/canonical_neck.py) runs 14 primary cases, four additional timestep comparisons and 12 shorter checks. The protocol fixed the primary setup and diagnostics. The refinement threshold, specific follow-up grids and peak reconstruction are numerical choices. The CSV files retain every tenth output plus samples with peak density above 5. The summary uses all 0.01 outputs. All times are dimensionless proper times. The timestep is $0.01/(\lceil n/18\rceil\,\mathrm{refine})$.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLBACKEND=Agg
python -m experiments.closure_ledger.antipodal_network.canonical_neck
python -m experiments.closure_ledger.antipodal_network.canonical_layer
python -m experiments.closure_ledger.antipodal_network.plot_canonical_neck
python -m pytest -q tests/test_canonical_neck.py tests/test_quadrupole.py tests/test_stress_limit.py
~~~

The tests also differentiate the extended metric determinant directly, recover the prescribed velocities from those momenta and compare the momentum rates with the independent spatial variation. The weak trajectories agree with the velocity solver within $4\times10^{-9}$ on the test interval.
