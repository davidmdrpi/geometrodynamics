# The wave narrows the waist along one axis

**Releasing circular symmetry increases the deepest local contraction by 39% in N and 67% in D at the half-barrier pulse.** The angular mean stays close to the circular control. In both sectors the shortest radius subsequently exceeds its resting value. The stronger pulses hit a local stress limit before the end of the run. We see no pinch or evidence of sustained collapse.

[Protocol frozen before the runs](https://github.com/davidmdrpi/geometrodynamics/commit/7a122bdfdaaaa14848747cb03a2a334513f4fc2a) · [Angular solver](../experiments/closure_ledger/antipodal_network/quadrupole_step.cpp) · [All comparisons](../experiments/closure_ledger/runs/20261219_quadrupole/response.json) · [Weak-drive check](../experiments/closure_ledger/runs/20261219_quadrupole/weak.json)

![The minimum waist radius oscillates below the mean in both sectors. Angular maps show opposing displacements along and across the drive.](../experiments/closure_ledger/runs/20261219_quadrupole/quadrupole.png)

The plots use 128 axial panels per piece at nominal level 0.5. The upper panels show the higher angular resolution calculation through radius winding eight. The shaded region is the applied pulse. The lower panels isolate the quadrupole in the original two-mode calculation. Angles 0° and 180° follow the imposed polarization.

## Matched comparison

Use the same four-cycle scalar force, rigid rims, fixed spherical band, tension and time units as the [circular neck calculation](nonlinear_waist.md). The unperturbed throat is empty and at rest. N and D denote free and fixed scalar data at the waist, respectively. Rotate the azimuthal origin to the polarization for each separate run. The applied source drives winding one at the rim only. Keep the full radial graph along the neck and allow angular variation.

For each scalar sector, set the force amplitude by the work of the same pulse on a frozen neck. Nominal level b means frozen work $b\Delta$, where $\Delta=0.08872724$ is the circular barrier. The coupled work is measured separately. Compare runs through the earlier of their two last valid samples. We sampled the spatial minima every 0.01 through proper time 25 in units of the handle length. We do not infer a continuous-time extremum between samples.

| Sector | Circular control | Mean and quadrupole | Through winding eight | Minimum angular mean in the last model |
|---|---:|---:|---:|---:|
| N | 3.20% | 4.32% | 4.44% | 3.30% |
| D | 2.18% | 3.59% | 3.63% | 2.22% |

Entries give maximum fractional narrowing from the rest waist radius $a=\sin^2(1)=0.70807342$ at $b=0.5$ with 256 panels per piece. Each column takes its own extremum. The 39% and 67% increases compare the depth in the higher resolution angular model with the depth in the circular control. In absolute terms these are increases of **1.24 and 1.45 percentage points**.

The highest resolution N run reaches 0.676605 at $t=14.19$, with simultaneous mean 0.685884. D reaches 0.682380 at $t=8.11$, with mean 0.692501. Both minima occur at the waist. The subsequent maxima of the shortest radius are 0.716530 and 0.710253. Peak surface energy above rest is 1.95% and 1.13% of the delivered work. The wave still holds most of the energy. The time norm of the generated third harmonic at the rim is 3.99% and 2.93% of the first harmonic's norm. These amplitude ratios are not energy fractions.

## Why a quadrupole appears

Use $s=Z/a$ on the initial catenoid, $\rho=a\cosh s$, and write the leading scalar as $\Phi=v(s,t)\cos\phi$. A normal displacement ξ changes the two spatial metric components by $-2a\xi$ and $+2a\xi$. The local leading normal force from the scalar stress is

$$
\frac{a}{\rho^2}\left(\Phi_\phi^2-\Phi_s^2\right)
=\frac{a}{2\rho^2}\left[v^2-v_s^2-(v^2+v_s^2)\cos(2\phi)\right].
$$

It points inward along the drive and outward across it, with zeros allowed. The instantaneous force has this sign structure even when the scalar field changes sign. Inertia and wave propagation allow the displacement to reverse. The mean force agrees with the circular calculation. For the quadrupole coefficient of normal displacement,

$$
\rho^2\xi_{2,tt}-\xi_{2,ss}+(4-2\operatorname{sech}^2s)\xi_2
=-\frac{a}{2\rho^2}(v^2+v_s^2).
$$

The free waist and fixed rim give a lowest quadrupole frequency of **4.09765** in dimensionless proper units. The carrier is 13.3228 in these units. At the waist the normal and radial displacements agree to first order.

The [independent weak calculation](../experiments/closure_ledger/antipodal_network/quadrupole_weak.py) forms v from fixed-handle eigenmodes and convolves this source with the free quadrupole modes. It uses no nonlinear trajectory to set a parameter. For drive amplitude 0.01 the relative time-series errors in the waist quadrupole fall as follows.

| Axial panels per piece | N | D |
|---|---:|---:|
| 64 | 7.55% | 6.39% |
| 128 | 2.01% | 1.71% |
| 256 | 0.57% | 0.49% |

Doubling the prediction grid to 2,048 panels per piece, the scalar basis to 32 modes and the normal basis to 48 while halving the convolution step changes the prediction by 0.26% and 0.38%. The numerical differences above include that uncertainty. Halving the drive from 0.04 to 0.02 and again to 0.01 on the 64-panel grid reduces the peak quadrupole about fourfold and the peak third scalar harmonic about eightfold. The product of a quadratic shape change with the incident wave supplies a cubic scalar response.

## Reciprocal nonlinear evolution

The embedding is $(r\cos\phi,r\sin\phi,Z)$ in the local rest frame. The induced metric for coordinates $(t,Z,\phi)$ is $\operatorname{diag}(-1,1,r^2)+dr\otimes dr$. Define

$$
A=(r_Z,r_\phi/r),\quad B=(\Phi_Z,\Phi_\phi/r),\quad U=r_t,\quad W=\Phi_t,
$$

$$
d^2=1+|A|^2-U^2,\qquad J=(A\cdot B-UW)/d^2,\qquad
X=|B|^2-W^2-d^2J^2 .
$$

Direct inversion gives $X=h^{ab}\Phi_a\Phi_b$. The neck Lagrangian density is $-rd(1+X/2)$ integrated with measure $dt\,dZ\,d\phi/\pi$. In particular, the canonical momenta for the scalar and radius are

$$
p=rd(W-JU),\qquad P=r(1+X/2)U/d-Jp .
$$

Vary this common action after substituting the Fourier series

$$
r=\sum_{j=0}^{K-1} r_{2j}\cos(2j\phi),\qquad
\Phi=\sum_{j=0}^{K-1} v_{2j+1}\cos((2j+1)\phi).
$$

K = 1 recovers circular dynamics. K = 2 releases the quadrupole and also propagates the third harmonic. The registered extra pair gives K = 3. We extended the resolution checks to K = 4 and 5. All sectors keep reflection symmetry through the drive axis and half-turn symmetry of the shape. Neither arbitrary mixtures of polarizations nor odd shape harmonics are tested.

At the waist the radial modes have free ends. At the rim all radius coefficients are fixed, and each scalar coefficient is shared with the band. The band carries the angular gradient energy for every retained scalar harmonic. Angular integration uses a periodic trapezoidal rule reduced by symmetry to $2K$ panels per quadrant by default. The velocity Hessian is assembled at each axial node and solved on its free coordinates. As in the circular solver, a linear correction cancels the residual first variation of the sampled rest area. The surface energy diagnostic integrates $r(1+|A|^2)/d$ above the corrected rest reference. Total energy uses $UP+Wp-\mathcal L$, and the driver supplies work only through the first scalar mode.

A linear axial element attains its smallest radius at an endpoint for fixed angle. At each node the angular shape is a polynomial of degree at most four in $\cos(2\phi)$. We compare endpoints and interior minima of that polynomial. This avoids relying on an angular sampling point to coincide with the narrowest direction.

## What remains of the energy barrier

The original barrier still bounds loss of **enclosed area**. At each axial position let $S=\tfrac12\int r^2d\phi$, $c=\sqrt{S/\pi}$ and let P denote the perimeter here. For a smooth positive radial graph, the triangle inequality followed by planar isoperimetry gives

$$
\int\sqrt{r^2+r_\phi^2+r^2r_Z^2}\,d\phi
\ \ge\sqrt{P^2+S_Z^2}
\ \ge 2\pi c\sqrt{1+c_Z^2}.
$$

The first inequality integrates the two-vector $(\sqrt{r^2+r_\phi^2},rr_Z)$. For the full surface plus scalar, the canonical energy density is at least the spatial area density. One way to see this is to write $l=\sqrt{1+|A|^2}$ and use the scalar momentum p. At fixed p the lapse multiplies the positive rest energy density

$$
D=rl+\frac{p^2}{2rl}+\frac{rl}{2}\left(|B|^2-\frac{(A\cdot B)^2}{l^2}\right).
$$

The full Hamiltonian is $\sqrt{D^2+l^2(P_r+p A\cdot B/l^2)^2}$ with radial momentum $P_r$. Hence it is at least $rl$. Integrating over Z and dividing by π gives exactly the old one-dimensional lower bound applied to c. If the minimum area radius crosses 0.204638, cumulative work must have reached Δ. The two finest half-level runs peak at 0.5000 and 0.5074 times Δ in sampled work. The continuum inequality alone gives no lower bound of that form for the shortest individual radius. A local indentation can coexist with a wide cross-section. This argument does not establish numerical work bounds between samples.

## Resolution and interrupted runs

The [follow-up stress study](stress_limit.md) identifies which wave loses
stiffness, tracks the sign of the limiting gradient and tests a second law.

The [archive](../experiments/closure_ledger/runs/20261219_quadrupole/response.json) contains 112 trials and shared-interval comparisons. These are the primary angular results, K = 2 with 128 panels per piece. Entries are the smallest sampled radii in each paired interval.

| Level | N circular | N released | N through t | D circular | D released | D through t |
|---:|---:|---:|---:|---:|---:|---:|
| 0.01 | 0.706804 | 0.706718 | 25 | 0.707273 | 0.707241 | 25 |
| 0.1 | 0.698081 | 0.697462 | 25 | 0.701796 | 0.700471 | 25 |
| 0.5 | 0.685317 | 0.677362 | 25 | 0.692659 | 0.682672 | 25 |
| 1 | 0.674074 | 0.646163 | 10.72 | 0.680408 | 0.652007 | 12.37 |
| 2 | 0.655840 | 0.631349 | 5.55 | 0.649951 | 0.622696 | 2.53 |

In normal coordinates the principal form for surface motion is proportional to $(1+X/2)h^{ab}-\Phi^a\Phi^b$. Its determinant relative to the inverse metric contains $(1+X/2)^2(1-X/2)$. Require $|X|<2$ at the angular quadrature nodes, a positive radius and $d^2>0$, and a positive kinetic solve. This checks the parent surface equation locally, including for the circular control. It is stricter than the angularly averaged test in the earlier circular study. It does not certify stability at unresolved angles.

All four shortened intervals in the table ended at a sampled local stress guard. Increasing K to 5 at level 1 stopped the 128-panel runs at last samples 7.79 and 7.77. At 256 panels the corresponding times were 8.92 and 7.77. Neither the stopping times nor the later fate of these strong pulses are determined. In particular, the different terminal radii of interrupted runs cannot establish a collapse threshold.

At level 0.5, increasing K from 2 to 3 to 4 to 5 at 128 panels gives minimum radii 0.677362, 0.676412, 0.676444, 0.676471 in N and 0.682672, 0.682310, 0.682399, 0.682406 in D. Doubling the axial grid at K = 5 changes them by less than 0.00014. Doubling angular quadrature alone changes the K = 2 minima at 128 panels and K = 5 minima at 64 panels by less than $10^{-9}$. Halving the timestep at K = 2, 128 panels changes them by less than $10^{-8}$.

The [tests](../tests/test_quadrupole.py) independently differentiate the three-dimensional metric determinant and inverse, compare K = 1 with the prior solver on the same timestep and check the angular minimization against polynomial roots. The two finest K = 5 half-level runs have maximum sampled energy errors below $3\times10^{-9}$ of delivered work. Reversing all velocities at 25 and integrating back to the state corresponding to time 2 gives maximum component error below $2\times10^{-7}$ for the K = 2 reversal checks at level 0.1 on 64 panels.

This study holds the rim locations fixed. It demonstrates localized compression and harmonic generation in the supported material model. It does not establish a two-time history or an Einstein solution.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLBACKEND=Agg
python -m experiments.closure_ledger.antipodal_network.quadrupole
python -m experiments.closure_ledger.antipodal_network.quadrupole_weak
python -m experiments.closure_ledger.antipodal_network.plot_quadrupole
python -m pytest -q tests/test_quadrupole.py tests/test_nonlinear_waist.py
~~~

The solver uses a temporary C++17 shared library built by g++. CSV files contain every fifth diagnostic sample. The first number after the sector label in the pulse filenames is K.
