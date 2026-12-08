# A constrained mass evolution for the charged neck

The experiment follows the standing shell of #373 on its time-oriented cover. The protocol fixes the load at 0.005 of the fixed-charge cold gap and tests the warmer geometry first. The change from #375 is the treatment of the metric. #375 already transported mass on characteristic diamonds, but also evolved the lapse by a wave equation. Here the central mass is an evolution variable and the mass on every incoming cone obeys a radial null constraint. The lapse wave equation is available as a check.

## Five-dimensional equations

Write the radial metric as $-\Omega^2 du\,dv$, with $\Omega^2=e^{2\sigma}$. Define

$$
F=1-\mu/r^2+Q^2/r^4-r^2/2,\quad
\nu=r_u,\quad k=-\Omega^2/(4\nu),\quad r_v=k F.
$$

Use $r$ as a radial coordinate on each incoming cone where $\nu<0$. The metric is then $4k\,dr\,dv-4k^2F\,dv^2+r^2d\Omega_3^2$. A simple zero of $F$ costs no division in the radial field equations. With $D=\partial_v|_r+kF\partial_r$, $\xi=r^{3/2}\partial_r\psi|_v$, and $\theta=r^{3/2}D\psi$, those equations are

$$
(\log k)_r=\frac{\xi^2}{3r^2},\qquad
\mu_r=\frac{F\xi^2}{3},\qquad
D\mu=\frac{\theta^2}{3k},
$$
$$
\theta_r=-\frac{3 kF\xi}{2r},\qquad
D\xi=-\frac{3\theta}{2r}-k F_{,r}|_\mu\,\xi .
$$

These follow from the 5D null flux and focusing equations with the normalization in #373. In particular, differentiating $kF$ at fixed cone label cancels the two matter terms and gives $\partial_r(kF)=k F_{,r}|_\mu$. The scalar has shift symmetry. Its derivatives suffice for the stress and the geometry.

On the reflection orbit the two expansions agree in symmetric double-null labels and the scalar is odd up to a constant. Thus $r_u=r_v=kF$ and $\theta=-kF\xi$ there. Evolve

$$
\frac{dr_C}{dv}=2k_CF_C,\qquad
\frac{d\tau}{dv}=2k_C\sqrt{-F_C},\qquad
\frac{d\Delta\mu_C}{dv}=\frac{2\theta_C^2}{3k_C}.
$$

The last expression has a fixed sign. On a whole cone $\mu_r$ has the sign of $F$, so there is no general numerical or physical monotonicity in both radial directions. No mass clipping is applied.

Let $F_0=F(r;\mu_0)$. The radial constraint in integrating-factor form is $(k\Delta\mu)_r=kF_0\xi^2/3$. Integrate outward from the transported center mass. A second estimate integrates the same cone flux inward from the independently prescribed mass on the initial slice. Its difference at the center is precisely the foot mass mismatch multiplied by $k_I/k_C$. Both estimates use the same evolved scalar. The independent velocity quadrature uses the timelike radial acceleration of #375. At the reflection center its close agreement also follows in the continuum by differentiating $U^2=-F_C$ and using the center flux. It checks numerical consistency but cannot validate a poorly resolved exterior.

## Data, mesh and residual

The initial slice, shell support in squared radius, beta(9,9) cumulative mass profile and zero scalar momentum agree with #373. At the inner edge of the shell the entire incoming cone is still inner electrovac. Match the central starting radius using the common real tortoise coordinate and integrate the initial proper time on the vacuum orbit. Set $k_I=1/2$ on the initial slice and evolve its radial foot by $dR_I/dv=F_I$. At the foot with initial orthonormal spatial scalar derivative $f$, use $\xi_I=R_I^{3/2} f/\sqrt{F_I}$ and $\theta_I=F_I\xi_I/2$. The shell ends strictly before the loaded cosmological radius. Beyond the shell both data vanish and a factored exterior potential evolves the logarithmic foot distance.

Each incoming null cone has a moving areal grid. A normalized logistic map clusters points near both the neck and the approaching cosmological foot. The front-to-back stretch varies with the log foot distance and is capped at 14. The mesh velocity is included in the scalar advection. The solver uses fourth-order Runge–Kutta, third-order upwind differences in the interior, second-order edges and corrected-trapezoid constraint integrals. The two center boundary relations are solved iteratively on every stage. Velocity samples at requested proper times use cubic Hermite interpolation within accepted RK steps.

The unused Einstein equation is evaluated on the interior of each sampled cone. With $C=1/2+3\mu/r^4-10Q^2/r^6$ it reads

$$
\partial_r\big[D\log k+kF_{,r}|_\mu\big]+2kC+\xi\theta/r^3=0.
$$

The probe differences neighboring states in the direction of the evolution and includes the mesh-motion term. It subtracts the analytic vacuum contribution before the radial difference. The archive gives the unweighted grid-point RMS, the maximum with two endpoint points removed, the radius of that maximum, and the maximum inside the original outer black-hole radius. These are absolute residuals in the stated areal gauge.

## Domain of the test

The initial trapped region has $U=-\sqrt{-F_C}$. The center boundary implementation requires $F_C<0$. Continuing it with a positive square root would insert a new branch by hand. The vacuum control includes a separate timelike integration through the known analytic electrovac extension. For the loaded evolution neither center mass positivity nor passage through the vacuum inner radius would give the missing outgoing sign. The new coordinates regularize the radial evolution at simple zeros of $F$ away from the reflection boundary. They provide no global order-unity bound on a double-null conformal factor.

## Results on matched proper clocks

The original #375 stencil audit reproduces its cold endpoint at 1.06929595. At step 0.0015 the first rejected predictor sits at $t=0.624$, $x=-9.888$, $r=0.769322$. Its scaled lapse derivative is 0.080289 against a limit of 0.08. Its fields are finite and it passes the radius and lapse-amplitude guards. The rejected cell whose causal cone first reaches the center is at $x=-9.8835$. The archive includes the same audit at steps 0.006 and 0.003. Here $t$ is a null-grid label and the quoted endpoint is the central proper time.

The warm cold gap is $1.06448\times10^{-4}$, 26.3 times the cold gap of $4.05031\times10^{-6}$. The corresponding initial shell increments are $5.32240\times10^{-7}$ and $2.02515\times10^{-8}$. The late cold increment near $2.68\times10^{-8}$ is the center response. All loaded rows use the same 0.5% standing preparation.

| Geometry | Proper time | Center velocity | Center mass gain | Mass from initial foot | Path discrepancy | Max lapse residual |
|---|---:|---:|---:|---:|---:|---:|
| Warm | 1.3000 | −0.00768464 | 6.06069e−7 | 6.05860e−7 | 0.035% | 0.00736 |
| Warm | 1.4000 | −0.00435454 | 6.06169e−7 | 6.05224e−7 | 0.156% | 0.0449 |
| Warm | 1.4450 | −0.00277648 | 6.06181e−7 | 5.96877e−7 | 1.54% | 3.59e6 |
| Cold | 0.936614 | −0.00305146 | 2.31186e−8 | 2.31093e−8 | 0.040% | 0.0129 |
| Cold | 1.0693 | −0.00268924 | 2.68142e−8 | 2.67678e−8 | 0.173% | 0.0130 |
| Cold | 1.1200 | −0.00249726 | 2.68152e−8 | 2.67280e−8 | 0.325% | 1.04e6 |

At warm proper time 1.4000 the mass discrepancy falls from 4.83% to 1.28% to 0.156% on 768, 1536 and 3072 cells. The lapse residual falls from 3.44 to 0.368 to 0.0449. At cold time 1.0693 the mass discrepancies are 4.03%, 1.06% and 0.173%. Changing the mesh stretch from 7 to 6 on 1536 cells gives 1.96% warm and 3.48% cold at those same clocks. The resolution and mesh dependence matter if using the mass as a precision observable.

The late residual peak moves to the cosmological foot (warm radius 1.10454, cold 1.09727). At cold time 1.12 its peak on the whole cone exceeds one million while the maximum inside the original outer black-hole radius is 0.00718. The final 3072-cell samples reach proper times 1.44704 and 1.13133 at the chosen advanced-time cutoffs. The two mass paths disagree by factors of about 6 and 872 respectively (inward estimate divided by center estimate). Neither terminal cone gives evidence for mass inflation or a loaded turnaround. Increasing the initial gap removes the specific cold mass scale while retaining the loss of exterior resolution.

Vacuum areal-cone radii match the independent timelike integration to within 1.1e−13 on sampled events, and velocities to within 1.0e−12. Continuing the vacuum geodesic in its known analytic extension gives a negative then positive velocity on either side of 1.52278601 (warm) and 1.56102329 (cold). Only the vacuum has this sign-change control. For the loaded shell a continuation must carry both null fluxes through a regular patch and pass the unused Einstein equation in the exterior before a signed crossing can be assessed.

## Replay

~~~sh
OPENBLAS_NUM_THREADS=1 python -m experiments.closure_ledger.gravity.characteristic_mass_probe --workers 4
OPENBLAS_NUM_THREADS=1 python -m unittest discover -s tests -p 'test_characteristic_mass.py'
~~~
