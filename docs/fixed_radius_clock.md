# Two advanced times and the 99% proper-clock test

The comparison uses the #373 standing shell, with scalar mass loading 0.005 of the cold gap at fixed charge. The target is 99% of each reference electrovac turnaround clock, sampled in the **loaded** observer's proper time. This is a follow-up to the registered #378 handoff. The fixed-radius experiment itself was exploratory.

## Which clock stalled in #378?

The old feed used the last outgoing shell ray as its boundary. After the shell edge its static exterior advanced label obeys $v_s-v_{s,e}=A(p-\sqrt3)$ with $A=(dr_I/dp)_e/F_e$. At fixed $u$ the spacelike strip used $p=T+h(u)$. Hence $d v_s/dp=A$ and $d p/dT=1$. In the cold run $A=24.1000359$. The time from $p=8$ to 8.25 and again to 8.50 is 6.02501 in **each** interval. The corresponding central proper-time increments are 0.00039095 and 0.00009103, a factor of 4.29 apart. The latter ratio describes the central lapse.

| Cold label | Edge-referenced advanced time | Center proper time | $d\tau/dp$ | $k$ at center | $k$ on extraction ray |
|---:|---:|---:|---:|---:|---:|
| 8.00 | 151.058 | 1.131458 | 0.0029405 | 0.6001 | 0.6023 |
| 8.25 | 157.083 | 1.131848 | 0.0006949 | 0.1419 | 0.1424 |
| 8.50 | 163.108 | 1.131940 | 0.0001594 | 0.03256 | 0.03268 |

Here $k$ is the expansion ratio in $r_p=kF$; $k_e=A/2=12.0500$ stays constant at the edge. The reduction is already present on the ray that feeds the interior. At the reflection center $d\tau/dp=\sqrt{-4k\nu}$. This traces the compression to the edge-normalized null time as delivered to the inner geometry. It does not determine an asymptotic clock or diagnose a physical singularity. The old implementation carries the logarithmic distance to the cosmological horizon, so rounding an areal radius to $r_c$ does not cap the advanced label. The number $e^{-161}$ itself is representable in binary64; subtracting a distance that small from an order-one radius loses it.

The two lapse-residual maxima are separate norms. Their quotient can give a pointwise $|r_u|$ only if their extrema are collocated. On the cold $p=8.25$ cone the undivided maximum occurs at node 24 with $r_u=-2.6622\times10^{-10}$. The divided maximum occurs at node 17 with $r_u=-1.0332\times10^{-10}$. Both are close to the cosmological horizon.

For warm data the old 384-cell feed reaches edge-referenced advances 116 and 120. The loaded center is near 1.44606 at both. The old vacuum control reaches 1.50889 at 120. The vacuum clock-to-label estimate does not transfer to the loaded feed. For the new experiment below we change the location and normalization of the clock.

## Fixed exterior sphere and spacelike slices

Use areal coordinates in the exterior with radial metric
$$
ds^2=-N^2dT^2+G^{-2}(dr+Nw\,dT)^2+r^2d\Omega_3^2,\quad
G^2=F(r,\mu)+w(r)^2 .
$$
The signed function $w$ is time independent. It is positive near the outer black-hole horizon, zero across the initial shell and negative at the cosmological horizon. The two initial vacuum collars are exact tilted electrovac slices. The scalar shell itself retains the original time-symmetric data. The inner boundary is in the trapped band, with both characteristics directed to smaller radii. The outer boundary is beyond the cosmological horizon with both directed to larger radii. The solver checks these outflow conditions and $G^2>0$. The far end of the tilted cut must also see empty data on the opposite side of the cosmological bifurcation. Starting at the end of the unchanged static slice, integrate the regular retarded-height derivative $-1/[G(G-w)]$ to the outer boundary. There the opposite initial foot satisfies $r_*(r_{foot})=u_s+2r_*(r_{out})$. This exceeds $r_*(r_{shell,end})$ by 22.02 warm and 43.95 cold, placing the foot in the outer electrovac collar. No exterior wave profile, cosmological Kruskal time, or small initial-foot distance is supplied at either boundary.

At the fixed sphere $R^2=b+0.18(b-a)$ set $N/G=1$. Define ingoing null time $v_R=T$ **on this sphere**, so it increments linearly there by construction. Elsewhere $T$ labels a spacelike slice. To assign a tube reading to a center event, locate its incoming cone on the extraction ray, then integrate the incoming characteristic back to $R$ using the saved metric. This distinguishes the tube reading from the time of emission of the numerical trace row. The additive origins and normalizations differ from the old static shell-edge clock.

Let $X=n\psi$, $Y=G\partial_r\psi$, $\Phi=\partial_r\psi$, and $P=r^3 X/G$. Put $n_\pm=n\pm G\partial_r$. The equations used here follow from the spherical wave equation, the 5D null mass transports, and the normal-normal Hessian of $r$:
$$
\Phi_T=\partial_r[N(X+w\Phi)],\quad P_T=\partial_r[N(r^3Y+wP)],
$$
$$
\mu_r=\frac{r^3}{3}(X^2+Y^2+2wXY/G),\qquad
\mu_T=\frac{Nr^3}{6G}[(G+w)^2(X+Y)^2-(G-w)^2(X-Y)^2],
$$
$$
\partial_r\log(N/G)=\frac{\mu_r/(2r^2)+r(X^2+Y^2)/6}{G^2}.
$$
Mass is evolved with its time equation; integrating the radial constraint gives a second estimate on the final exterior slice. The lapse is obtained by integrating the last equation about the fixed sphere. The matter solver uses RK4, fourth-order interior differences, second-order edge stencils, and sixth-difference dissipation. The radius grid concentrates points near the inner horizon.

The outgoing extraction ray starts at the intersection of the original reflection orbit and the tilted inner vacuum slice. In the initial electrovac region the regular advanced height has $H'=1/[G(G+w)]$ and matches $r_*$ where $w=0$. Solving $H(r)=r_*(r)$ determines the corner with static reflection time zero. On the evolving outgoing ray use $k=N/(G+w)$, $dr/dT=kF$, and $d\log(-\nu)/dT=kF_{,r}|_\mu$. Its two scalar derivatives follow from $X\pm Y$. Reflection supplies the transverse segment. The #377 characteristic rectangle then integrates the interior in the new ray labels. The published traces permit an independent replay from their corner.

## Results at 99% of the vacuum turnaround clock

| Geometry | Loaded proper clock | Fixed clock radius | Tube reading on incoming ray | Signed velocity, finest grid | Center mass gain, finest grid |
|---|---:|---:|---:|---:|---:|
| Warm | 1.50755815 | 0.6352952 | 145.30 | −0.00054017 | 6.0615e−7 |
| Cold | 1.54541306 | 0.6330245 | 795.99 | −0.00010042 | 2.6764e−8 |

These are finite-grid values. The three loaded warm velocities at 384, 768 and 1536 cells are −5.40650e−4, −5.40215e−4 and −5.40169e−4. The corresponding cold values are −1.00773e−4, −1.00519e−4 and −1.00421e−4. At 768 cells moving the clock sphere to $R^2=b+0.22(b-a)$ gives −5.40189e−4 and −1.00470e−4. At the target clock the 768-cell vacuum velocity differs from an independent exact geodesic integration by 7.83e−9 warm and 5.40e−10 cold.

In the overlap the finest fixed-radius calculation gives warm $U=-0.00435453$ at 1.4 and cold $U=-0.00249725$ at 1.12. These agree with the #378 review's extrapolated −0.00435454 and −0.00249726 to about 1e−8. At the new target the center mass gain is more sensitive to resolution than the velocity. From 768 to 1536 cells the warm gain changes by 0.14% of the finest result, and the cold gain by 3.23%. Across the final exterior slice, the maximum absolute mass-constraint defect falls from 2.06e−8 to 1.90e−9 to 1.18e−10 warm, and from 5.62e−9 to 1.01e−9 to 1.00e−10 cold. The short radial and timelike integral checks within the characteristic replay share its exterior data. Their close agreement does not eliminate the feed error.

The radius and flux on the original outgoing shell ray remain useful over their verified interval. The fixed sphere advances the interior to 99% of each reference clock while keeping the same initial shell. Both centers are contracting there. The runs end at finite tube times 165 and 880 (finest terminal center clocks 1.51149 and 1.54782); neither reaches the reference turning event. No critical amplitude, loaded sign change, or inner-horizon extension follows from these data.

## Loaded velocity correction at the 99% clock

Ledger label: `EXPLORATORY_FIXED_CLOCK_HANDOFF`, following #378's registered comparison. The vacuum contributes most of the contraction. Subtract its exact radial velocity at the same proper time to isolate the matter signal.

| Geometry | Exact vacuum velocity | Loaded minus vacuum, 384 / 768 / 1536 cells | #375 leading order |
|---|---:|---:|---:|
| Warm | −5.4595891e−4 | +5.309 / +5.743 / +5.790 × 10⁻⁶ | Cold geometry only |
| Cold | −1.0121255e−4 | +4.391 / +6.936 / +7.911 × 10⁻⁷ | +8.03 × 10⁻⁷ |

The finest cold correction is 1.5% below #375's prediction. Shifting the sphere moves the 768-cell correction by 7%. The refinement and sphere checks support roughly 10% precision on this small cold correction in this archive. The 3.23% last-grid difference in the center mass is a separate observable. The sign of the full velocity alone is a weak test of backreaction here.

## Replay

~~~sh
export OPENBLAS_NUM_THREADS=1
python -m experiments.closure_ledger.gravity.fixed_tube_probe audit
python -m experiments.closure_ledger.gravity.fixed_tube_probe warm
python -m experiments.closure_ledger.gravity.fixed_tube_probe warm --replay
python -m experiments.closure_ledger.gravity.fixed_tube_probe cold
python -m experiments.closure_ledger.gravity.fixed_tube_probe cold --replay
python -m unittest discover -s tests -p 'test_fixed_tube.py'
~~~
