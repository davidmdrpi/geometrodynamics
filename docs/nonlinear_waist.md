# A wave squeezes the throat and the throat changes the wave

**The waist rebounds in both winding-one sectors.** With a four-cycle pulse calibrated to the geometric barrier energy, the minimum radius falls by 4.79% in N and 3.90% in D. The moving surface takes at most 2.18% of the delivered work in those two runs. Yet allowing the neck to move changes the returning scalar signal substantially. A weak-field calculation identifies a near resonance between scalar beats and radial motion. No run establishes collapse. The strongest pulses reach a limit of the equations before the observation window ends on refined grids.

[Protocol frozen before the runs](https://github.com/davidmdrpi/geometrodynamics/commit/ea9c79f918252ae8a9991909d84f0b457ff326f1) · [Numerical results](../experiments/closure_ledger/runs/20261219_nonlinear_waist/response.json) · [Beat calculation](../experiments/closure_ledger/runs/20261219_nonlinear_waist/beats.json) · [Traces](../experiments/closure_ledger/runs/20261219_nonlinear_waist/)

![Waist contraction and rebound, energy exchange, returning scalar signal and a separate weak-drive prediction](../experiments/closure_ledger/runs/20261219_nonlinear_waist/nonlinear_waist.png)

The shaded interval is the drive. The first three panels use the nominal barrier pulse on the 256-panel grid. The lower right compares an independent weak-field prediction against the nonlinear calculation at force amplitude 0.005 on the 128-panel grid.

## What moves

Keep the [scalar stress model](distributed_traction.md) with zero background. In the same dimensionless proper units let $a=\sin^2(1)=0.70807342$, $L=\operatorname{atanh}(\cos 1)$, $h=aL$ and $R=\sin 1$. On the half-neck $0\le Z\le h$ evolve the full radial graph $r(Z,t)$ from $r_0=a\cosh(Z/a)$. The waist is at zero, with reflection symmetry. The rim at h has fixed radius R. The band stays fixed out to the equator. Each sector uses one real scalar $v(Z,t)\cos\phi$ or $v(Z,t)\sin\phi$, with Neumann (N) or Dirichlet (D) data respectively at the waist and a free equator.

This truncation retains axisymmetric stress and suppresses the quadrupole. The two halves obey the same symmetry reduction as before. Energy units are $\pi\sigma\ell^2$ per half, with bare tension σ and inherited length ℓ. Time is in units of ℓ in the local rest frame. No support work is allowed at the fixed rims. This is a material model, with no gravitational junction law or topological surgery.

Write $A=r_Z$, $B=v_Z$, $U=r_t$, $W=v_t$, $d^2=1+A^2-U^2$, $k=AW-UB$. Integrating the area and scalar actions over azimuth gives the Lagrangian density

$$
\mathcal L=-C d+\frac{r}{2d}(W^2-B^2+k^2),\qquad
C=2r+\frac{v^2}{2r}.
$$

The term $-2AWUB$ inside $k^2$ is required by the moving metric. On the band, in arc length θ from 1 to $\pi/2$, the scalar density is $[\sin\theta(W^2-v_\theta^2)-v^2/\sin\theta]/2$. Use a shared scalar trace at the join. The applied work comes from adding $J(t)v_{\rm rim}$ to the Lagrangian. The two coupled equations in the neck are

$$
\partial_t \mathcal L_U+\partial_Z\mathcal L_A=\mathcal L_r,\qquad
\partial_t \mathcal L_W+\partial_Z\mathcal L_B=\mathcal L_v.
$$

The scalar flux jump follows from the same variation. In particular the wave feels both the changing radius and its velocity. The [solver](../experiments/closure_ledger/antipodal_network/waist_step.cpp) assembles the two-by-two velocity Hessian at each free node and solves for both accelerations at every Runge–Kutta stage.

## An energy obstruction independent of the shape ansatz

Energy minus the initial rest energy changes by $\int J W_{\rm rim}\,dt$. To see how much narrowing is possible, write $l=\sqrt{1+A^2}$, $p=\mathcal L_W$ and $P=\mathcal L_U$. Legendre transformation gives

$$
\mathcal H=\sqrt{\left(Cl+\frac{p^2/r+r B^2}{2l}\right)^2
+l^2\left(P+\frac{A p B}{l^2}\right)^2}
\ \ge 2rl .
$$

For any instantaneous minimum radius $c=\min_Z r$, Cauchy–Schwarz gives

$$
r\sqrt{1+r_Z^2}\ge c+\sqrt{r^2-c^2}\,|r_Z|.
$$

Integrate over the half-neck. Even if the minimum moves away from the waist, the path from that minimum to the rim covers every radius between c and R. Thus a lower bound on the neck energy is

$$
F(c)=2hc+R\sqrt{R^2-c^2}-c^2\operatorname{arccosh}(R/c).
$$

Equality holds for static catenoids with $h=c\operatorname{arccosh}(R/c)$. The two roots are a and $c_b=0.20463806$. Since $F'(c)=2[h-c\operatorname{arccosh}(R/c)]$, F increases as c falls from a to the thin root. Before a continuous graph can pinch it must pass this radius. Its energy above the initial value must then be at least

$$
\Delta=F(c_b)-F(a)=0.08872724 .
$$

**If cumulative work stays below Δ, the neck cannot reach the thin radius while this conservative graph model holds.** At half the barrier the minimum must stay above about 0.461. This is a necessary crossing condition. Work can remain in the scalar or return to the driver. This continuum inequality does not certify the numerical work samples.

## The finite pulse

Take $z=13.3227972$ from the frozen encounter and $T=8\pi/z=1.88645$. Starting from rest with no wave, drive the rim with

$$
J(t)=j\sin^4(\pi t/T)\cos(zt),\qquad 0<t<T .
$$

Set it to zero otherwise. The scalar remains in the compact handle. The immobile 512-panel calculation gives unit-amplitude work $W_1=0.15995637$ for N and $0.14590400$ for D. At nominal level b choose $j=\sqrt{b\Delta/W_1}$ and keep it fixed across grids. The actual work of the coupled run can differ. These drives probe energy scales. No conversion from the source-only history's field amplitude is assumed.

| Sector | Nominal b | Final work / Δ | Minimum radius | Peak material excess / final work | Relative change of rim signal |
|---|---:|---:|---:|---:|---:|
| N | 0.01 | 0.010001 | 0.706807 | 0.262% | 2.13% |
| N | 0.10 | 0.100005 | 0.698124 | 1.938% | 18.54% |
| N | 0.50 | 0.499986 | 0.685389 | 1.853% | 46.96% |
| N | 1 | 0.999873 | 0.674146 | 2.175% | 74.29% |
| D | 0.01 | 0.010001 | 0.707274 | 0.107% | 0.71% |
| D | 0.10 | 0.100011 | 0.701806 | 0.830% | 7.16% |
| D | 0.50 | 0.500097 | 0.692670 | 1.377% | 36.01% |
| D | 1 | 1.000293 | 0.680428 | 1.729% | 76.52% |

These are the 256-panel runs to $t=25$. The material excess uses $2r(1+A^2)/d$ minus its resting value, with the small mesh correction below. The signal change is $\|v_{\rm moving}-v_{\rm fixed}\|_2/\|v_{\rm fixed}\|_2$ at the rim over $2\le t\le25$. A phase shift contributes directly to that number. It is not a fraction of energy. Peak cumulative work matters for the barrier test. At nominal 1 the D run reaches $1.01437\Delta$ before returning some work. The N run lies close enough to threshold that grid refinement changes which side it is on.

In all eight runs the waist rises above its initial radius after the sampled minimum. For nominal 1 the waist ranges from 0.67441 to 0.71677 in N and from 0.68708 to 0.70333 in D during the final five time units. The D oscillations remain displaced inward in that window. There is no late-time damping assumption.

### Strong-drive numerical stops depend on the mesh

The scalar changes the principal part of the surface equations. In a local orthonormal tangent frame, write $D_\phi$ and $S_\phi$ for the scalar time and meridional derivatives, so $D_\phi^2-S_\phi^2=(W^2-B^2+k^2)/d^2$. The normal principal form has diagonal coefficients $C+r(D_\phi^2+S_\phi^2)/2$ and $-C+r(D_\phi^2+S_\phi^2)/2$ and off-diagonal magnitude $r|D_\phi S_\phi|$. This follows by varying the surface in its normal direction, where the derivative part of the metric change starts at second order. Its determinant is $-C^2+r^2(D_\phi^2-S_\phi^2)^2/4$. Stop if it ceases to be negative, if $d^2$ or r ceases to be positive, or if the velocity solve loses positive definiteness.

| Panels per piece | Last N sample, b = 2 | Last D sample, b = 2 |
|---:|---:|---:|
| 64 | 25, completed | 25, completed |
| 128 | 10.76 | 12.84 |
| 256 | 10.75 | 12.84 |
| 512 | 12.81 | 19.02 |
| 1,024 | 12.81 | 18.24 |

Every interrupted run hit the determinant guard at a numerical stage. The stopping time is sensitive to spatial resolution. We do not infer a continuum singularity or extrapolate past these stops. The 1,024-panel runs deliver about twice the barrier energy. Their smallest recorded radii are 0.64219 and 0.63834. Peak material excess reaches only 13.85% and 13.67% of Δ before the stops. Neither run tests the subsequent fate of the throat.

## Why a short pulse drives a long oscillation

This spectral diagnostic was added after the pulse runs. Use conformal meridional distance $s=Z/a$, $\rho=a\cosh s$ and the normal displacement $\xi=(r-r_0)\operatorname{sech}s$ at first order. One advantage of a normal variation of the minimal neck is that its spatial area variation vanishes locally. The two metric variations are $\delta h_{ss}=-2a\xi$ and $\delta h_{\phi\phi}=2a\xi$. Thus at leading nonzero order the wave drives the radial Jacobi equation

$$
\rho^2\xi_{tt}-\xi_{ss}-2\operatorname{sech}^2s\,\xi
=\frac{a}{2\rho^2}(v^2-v_s^2).
$$

The factor of two in the denominator comes from the angular integral for a real winding-one wave relative to the material. The fixed-rim trial shape reproduces the previous cycle-averaged [waist forces](distributed_traction.md) by projecting this stress. Here we solve the free eigenproblem with $\xi_s(0)=0$ and $\xi(L)=0$. Its fundamental frequency is **3.032239** in dimensionless proper time, about **0.2276 carrier**.

The [independent calculation](../experiments/closure_ledger/antipodal_network/waist_beats.py) constructs the linear scalar on the fixed handle by convolving the pulse with the free modes. Normalize the radial fundamental F by $\int\rho^2 F^2ds=1$. With scalar modes $V_i$ mass-normalized on the whole reduced handle and scalar coefficients $b_i(t)$, the fundamental amplitude Q obeys

$$
\ddot Q+\omega_b^2 Q=\sum_{ij}G_{ij} b_i b_j,\qquad
G_{ij}=\frac a2\int_0^L\frac F{\rho^2}(V_iV_j-V_i'V_j')ds .
$$

The right side contains differences of frequencies as well as their sums. After the source ends, adjacent scalar frequencies differ by almost one radial frequency. Examples in N, numbered from zero, are

| Modes | Gap | Gap minus $\omega_b$ | Absolute difference-force amplitude for unit drive |
|---|---:|---:|---:|
| 2, 3 | 3.032391 | +0.000152 | 0.00362 |
| 3, 4 | 3.039689 | +0.007450 | 0.02187 |
| 4, 5 | 3.054454 | +0.022215 | 0.05374 |

The nearest pair couples more weakly than the pair straddling the carrier. To measure the collective effect, integrate the forcing against $e^{-i\omega_b t}$ from 2 to 25. This gives the complex increment in $(\dot Q+i\omega_b Q)e^{-i\omega_b t}$. Keeping only adjacent difference terms changes that increment by **4.42% in N and 7.47% in D** relative to the full weak-field value. These are complex amplitude errors. No energy fractions are assigned to interfering pairs.

For an independent comparison with the full nonlinear evolution, start the predicted oscillator from rest and include the entire pulse. Compare $Q/j^2$ projected from the nonlinear solution with the unit-drive prediction on the same time samples. At $j=0.005$ the relative time-series errors are

| Panels per piece in nonlinear solver | N | D |
|---|---:|---:|
| 64 | 6.35% | 3.91% |
| 128 | 1.59% | 0.97% |
| 256 | 0.40% | 0.24% |

Changing the scalar expansion from 16 modes and 2,048 panels to 32 modes and 4,096 panels while halving the convolution step changes the prediction by 0.042% and 0.130%. At 128 panels, halving j from 0.02 to 0.01 and again to 0.005 reduces the maximum absolute waist displacement by a factor of about four and the norm of the moving-minus-frozen rim signal by about eight. The leading backreaction is cubic in wave amplitude. This is a finite-time near resonance. It supplies no linear converter pole at 4.002632 carriers and establishes no secular growth at arbitrarily late times.

## Checks and reproduction

- Use linear elements and endpoint quadrature on the neck and band. Subtract the first variation of the discretized rest area at the sampled catenoid, a time-independent linear potential correction that vanishes in the continuum limit. Include that correction in the reported energy. An unforced rest run stays at its initial profile. The [tests](../tests/test_nonlinear_waist.py) also differentiate the discrete action built directly from metric determinants at nontrivial positions and velocities, independently of the evolution formulas.
- Time stepping uses fourth-order Runge–Kutta with $\Delta t=0.01/\lceil n/10\rceil$ at n panels per piece. Track the minimum radius every step. Sample energy and waist diagnostics every 0.01 and archive waveforms every 0.05. At nominal 1 the 256 to 512 changes in minimum radius are below 0.000021 for N and 0.000006 for D. Halving the step at 128 panels changes the sampled waist minima by less than $10^{-7}$ for the four completed levels.
- On the eight completed 256-panel trials the largest sampled energy residual divided by delivered work is below $2\times10^{-10}$. At nominal 0.1 reverse both velocities at 25 and evolve freely back to the state corresponding to time 2. The largest position or velocity discrepancy after reversing signs again is below $5\times10^{-11}$. This checks reversibility of the discrete dynamics at those settings.
- The contact-normalized applied pulse and the fixed band are experimental assumptions. The results apply to a supported, axisymmetric neck and a single scalar parity at a time. They give no mouth translation, two-time closure or GR singularity test. The next physical issue is whether the omitted quadrupole diverts the beat energy away from the waist or reinforces local narrowing.

The driver compiles a temporary C++17 kernel with g++. The full grid sweep includes the exploratory higher resolutions. The beat calculation runs separately.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLBACKEND=Agg
python -m experiments.closure_ledger.antipodal_network.nonlinear_waist
python -m experiments.closure_ledger.antipodal_network.waist_beats
python -m experiments.closure_ledger.antipodal_network.plot_nonlinear_waist
python -m pytest -q tests/test_nonlinear_waist.py tests/test_distributed_traction.py
~~~
