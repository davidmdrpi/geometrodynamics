# The warm and cold standing-shell handoffs

**Both finite handoffs reproduce the transmitted mass and the center trajectory.** The warm test ran first, with the cold comparison conditional on its agreement. The protocol was committed at `76ee771` before running the experiment. The additional cold run past label 8 is exploratory. The loaded bounce gate remains open.

## What changes in the exterior

The numerical matter region employs the outgoing ray label $u$ as a spatial coordinate and $T=v-h(u)$ as time. Its radial line element on a cut is $-\Omega^2 h'(u)du^2$, positive everywhere in the strip. Across the initially populated shell $h(u)=-u$ gives the original #373 slice. The inner end of that cut bends inside the known, still empty electrovac diamond. Radius, scalar gradients and expansions there follow from the exact vacuum solution. The field and the metric initial data elsewhere agree with #373, including the 0.5% standing load.

Beyond the last outgoing shell ray the portion needed for this feed is exactly electrovac. Write $v_s$ and $u_s$ for static null labels, $A=(dr_I/dp)_e/F_e$ and $y=1-\exp[-\kappa_c(v_s-v_{s,e}(T))]$, with $v_{s,e}(T)=v_{s,e}(0)+AT$. Extend each spacelike cut into this collar by
$$
u_s-u_{s,e}=-\frac{y}{\kappa_c(1+Ty)},\qquad
V_c=-e^{-\kappa_c AT}(1-y).
$$
At the edge the static slope is $du_s/dv_s=-1$. At $y=1$ the cut reaches the future cosmological horizon, with a finite outgoing label and a positive coordinate determinant $e^{-\kappa_c AT}/[\kappa_c(1+T)^2]$. The formulas continue locally to $y>1$. The run records the determinant and both null labels on each side as a chart check. The numerical matter strip ends at the outgoing shell ray. Its exact boundary is obtained by integrating $d\log(r_c-r_e)/dT=-AF(r_e)/[2(r_c-r_e)]$ with the root factor cancelled analytically. The numerical time step is controlled by the spacelike strip CFL condition. It contains no $\Delta V_c$. The interior traces still cover a finite interval on which $r_u<0$.

Use #377's notation $r_u=\nu$, $r_v=kF$, $\zeta=r^{3/2}\psi_u$, $\theta=r^{3/2}\psi_v$. The outgoing evolution of radius, mass, $\log(-\nu)$ and $\zeta$ becomes ordinary $T$ evolution at fixed $u$. The two ingoing constraints become transport equations in the strip. For $b=\log k$, for example,
$$
b_T=\big[\partial_u b|_T-\zeta^2/(3r^2\nu)\big]/h'.
$$
The corresponding $\theta_T$ source is $(\partial_u\theta|_T+3kF\zeta/(2r))/h'$. The method uses upwind spatial differences in the interior and RK4 in $T$. The transmitted fields on one extraction ray and the exact odd reflection on the transverse ray supply #377's independent interior solver. The CSV archives contain both ray traces. The replay reads only those traces and the geometric parameters.

## Matched proper times

Associate a point on the extraction ray to each center clock using the same incoming null label. For each solver use its own computed central clock. Integrate $\int\theta^2/(3k)\,dv$ between the two extraction events and compare with the endpoint mass difference. The comparison column below comes from a separate #377 characteristic exterior evolution and interior replay at density 256, including a fresh run on the warm geometry.

| Preparation | Center clocks | Spacelike-feed increment | Characteristic increment | Relative difference | Final signed velocity | Final center mass gain |
|---|---:|---:|---:|---:|---:|---:|
| Warm | 0.75 to 1.4000 | 3.114728e−8 | 3.114740e−8 | 0.000391% | −0.0043546 | 6.0615e−7 |
| Cold | 0.780512 to 1.1200 | 3.214737e−9 | 3.214746e−9 | 0.000270% | −0.00249727 | 2.682e−8 |

The warm #376 comparison velocity was −0.00435454. Cold #377 gave approximately −0.002497258. At 192 cells moving both initial extraction labels 20% inward changes the matched velocity by 3.82e−8 warm and 5.11e−9 cold. The maximum signed-velocity errors against the exact vacuum orbit at the three requested clocks were 2.94e−7 and 3.53e−8 respectively. The endpoint and quadrature mass increments agree within 4e−11 relative on both finest runs. Their shared field data make the separate characteristic calculation the more stringent comparison.

## Lapse and radius-to-null conversion

For $H=\log\Omega^2$ evaluate the unused $H_{uv}$ equation by interpolating $H_v=(\log k)_T+kF_{,r}|_\mu$ and the state from successive spacelike cuts onto the incoming cone at the requested proper clock. Difference across that cone, excluding two nodes at either edge. Report the undivided residual in the #377 advanced-time normalization and the residual converted to an areal derivative by dividing locally by $\nu$ before taking the maximum. The two maxima can lie at different radii.

| Strip cells | Warm undivided | Warm divided | Cold undivided | Cold divided |
|---:|---:|---:|---:|---:|
| 48 | 1.279 | 0.4574 | 1.345 | 10775 |
| 96 | 0.4252 | 0.1469 | 0.4039 | 2448 |
| 192 | 0.1157 | 0.03923 | 0.1513 | 360.2 |
| 384 | 0.02957 | 0.01018 | 0.03902 | 50.91 |

The table gives raw 384-cell velocities. Second-order Richardson extrapolation gives −0.00435454 warm and −0.00249726 cold, consistent with the characteristic solvers in #376 and #377. Across those solvers the cold center mass is 2.682×10⁻⁸ at the precision supported by the roughly 5×10⁻¹² absolute spread. At 192 cells the vacuum undivided residuals are 0.118 warm and 0.217 cold, comparable to the loaded residuals. This diagnostic includes the error from discretizing the background. In the #377 review, removing the $1/\nu$ conversion also removed the apparent residual increase at 1.13. Its $p=8$ stop was a requested label cutoff. This distinction applies especially strongly to the exploratory run here. At $p=8.25$ the cold undivided maxima are 0.0644, 0.0132 and 0.00189 on 96, 192 and 384 cells. The finest divided maximum is 9.83e6. At that label the center is still contracting at about −0.0024485, with $\tau\simeq1.13185$. Increasing the label to 8.5 advances the finest clock only to 1.13194. The horizon-penetrating electrovac collar and the finite interior domain are distinct. These data give no continuation across a zero of the interior ingoing expansion and no sign at the cold vacuum turnaround clock 1.561023.

## Reproduction

Run from the repository root, in order.

~~~sh
export OPENBLAS_NUM_THREADS=1
python -m experiments.closure_ledger.gravity.hyperboloidal_probe warm
python -m experiments.closure_ledger.gravity.hyperboloidal_probe warm --replay
python -m experiments.closure_ledger.gravity.hyperboloidal_probe cold
python -m experiments.closure_ledger.gravity.hyperboloidal_probe cold --replay
python -m experiments.closure_ledger.gravity.hyperboloidal_probe cold --extension
python -m unittest discover -s tests -p 'test_hyperboloidal_handoff.py'
~~~
