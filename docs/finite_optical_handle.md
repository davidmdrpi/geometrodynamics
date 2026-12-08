# Finite optical length and directional recoil at the boomerang mouths

The short return is the limiting leg of [#391](https://github.com/davidmdrpi/geometrodynamics/pull/391). A finite flat handle readily gives reciprocal sub-$\pi$ flights, with a calculable angular momentum at each mouth. Its primary return requires conformal normal length $L\leq0.0012713$ to retain 99% of the original angular momentum per unit energy at the archived spatial endpoints. A warped handle can carry the full ratio at both mouths on one direct passage. A single stationary direct branch with that ratio still cannot reproduce the two different archived flight times.

**Registered replacement criterion: FAILED.** At full axial projection a finite static handle in the axisymmetric optical class tested here cannot reproduce #391's direct, monotone flights. Its transit time is fixed by the radial profile and |b|, whereas #391's sliding ports on a one-dimensional arm give two unequal flight times. Angular motion of ports at fixed radial ends is already included in the finite-strip test. Changing the radial endpoints, optical geometry, or branch would change the test. Even at the smallest positive length tested, L = 0.001, the primary return takes 0.008978 instead of 0.008922 (about 0.63% longer at fixed spatial destinations).

## The metric and the measured quantity

Take the effective metric on a handle to be
$$
ds^2=a^2(\eta)\left[-d\eta^2+dz^2+R(z)^2(d\chi+A(z)dz)^2\right],\qquad 0\le z\le L .
$$
Spectator dimensions can be held fixed. Use the same $a=1-\cos\eta$ as #391. On setting $y=\chi+\int_0^z A(s)ds$, the accumulated offset is $d$ at the far mouth; use the exchanged attachment for the conjugate arm. The twist can be removed inside the strip. Its observable effect here comes from **specifying the relative gluing to the two exterior mouths**. The model does not determine $d$. Neither support for a traversable neck nor smooth matching to a solution of the exterior Einstein equations is assumed to follow from the optical calculation.

For $R=1$ a direct null ray between fixed spatial endpoints with signed lifted difference $D$ has elapsed time $T=\sqrt{L^2+D^2}$, signed axial momentum $p_\chi/E=D/T$, and unsigned normal momentum $|p_z|/E=L/T$, where $E$ is the conformal ray energy. The physical energy measured by a comoving frame is $E/a$. The derivative $\partial T/\partial D$ independently gives the tangential endpoint momentum per energy. Exchanging endpoints leaves $T$ unchanged and reverses the signed momentum. Here $L$ is the normal optical separation between ports and is distinct from a mouth aperture radius.

## Test at the archived events

Reconstruct all four null legs of each of the three positive #391 geometries and verify the archived event times first. For each leg, calculate the optical length between its archived positions. Separately launch at the original event and solve the null intersection with its receiving mouth continuing on the pre-contact geodesic. The second calculation allows the arrival position to move; each leg starts afresh, so the four retimed flights do not constitute a new cycle.

| Primary expanding leg at $L=0.005$ | Archived $\Delta\eta$ | Fixed-position $T$ | $p_\chi/E$ | Moving-receiver $T$ | Moving-receiver $p_\chi/E$ |
|---|---:|---:|---:|---:|---:|
| A to reflecting B | 0.311255 | 0.311295 | +0.999871 | 0.311276 | +0.999871 |
| B back to catching A | 0.008922 | 0.010227 | −0.872350 | 0.009650 | −0.855283 |

At the fixed return endpoints 0.489 of the ray momentum magnitude lies in the normal direction. An absorber confined to an end surface must also account for this component through normal recoil or support; it cannot simply deliver the whole ray energy as exterior angular impulse. Specular reflection at a homogeneous fixed-$z$ wall preserves $p_\chi$ and reverses $p_z$, giving the wall normal impulse only. To realize #391's angular reflection the mouth must exchange angular momentum, for example by localized backscattering. The propagation metric alone supplies the incoming momentum and does not specify that scattering law.

The lengths tested are 0 (control), 0.001, 0.005 and 0.010. All 48 moving-receiver flights took less than 0.396 in conformal time. None of the positive lengths preserved both the original times and unit signed axial fractions within $10^{-8}$. The worst finite-difference gradient error was $1.6\times10^{-11}$; the moving-intersection null residual was below $2.5\times10^{-15}$. At fixed destinations the 99% upper lengths for the primary, short and long geometries respectively are 0.0012713, 0.0009616 and 0.0013640. They follow from $L\le |D|\sqrt{0.99^{-2}-1}$.

Even a common retuning of $d$ cannot fit both primary expanding times on this flat branch. For an archived time $T_i=|D_i|$, the necessary change is $\sqrt{T_i^2-L^2}-T_i$ on the lift preserving the registered direction. At $L=0.005$ the outbound leg needs $-0.00004016$ and the return needs $-0.00153270$. At $L=0.010$ the entire archived return time is shorter than the minimum possible normal crossing. The contraction-side fixed-position tests give the exchanged values. Retiming separate moving receivers with fixed launch times is a different operation from reversing a complete ray and both worldlines.

## What a flare can recover

For a monotone pass in the metric above, let $b=p_\chi/E$ and orient $z$ along the pass. With $y$ the untwisted angle, Hamilton's equations give
$$
\dot y=b/R^2,\quad |\dot z|=\sqrt{1-b^2/R^2},\qquad
T-bD=\int_0^L\sqrt{1-b^2/R^2}\,dz .
$$
Dots denote conformal time derivatives. For a transmitting branch crossing finite width the integral is positive. With the original gluing, demanding both $|b|=1$ and #391's $T=|D|$ fails even for a varying radius. More generally the direct transit time is $\int_0^L dz/\sqrt{1-b^2/R^2}$. For fixed $R$ and fixed $|b|$ this time is the same in either direction, even if the twist is recalibrated. This excludes fitting both unequal expanding legs at $|b|=1$ on that single direct branch. It leaves open time-dependent optical structure, different branches or dwell intervals, and cycles with reshot vertices or different ray energies.

A concrete illustration, added after the flat-strip run, uses $R^2=1+4h(z/L)(1-z/L)$ with $h=1$ and $L=0.005$. Both mouths have unit angular radius. For $b=1$ the ray is tangent at launch, bends into the flared interior and arrives tangent at the other mouth. The nonzero one-sided radius gradients at the ports are essential to this example. For a uniform collar a ray launched exactly tangent stays in the collar. Substituting $z/L=(1-\cos\theta)/2$ gives $T=L\,\mathrm{E}(-h)/\sqrt h$ and $D=L\,\mathrm{K}(-h)/\sqrt h$, with complete elliptic integrals in the parameter convention. Numerically,
$$
T=0.00955049,\qquad D=0.00655514,\qquad p_\chi/E=1 .
$$
An independent Hamiltonian integration arrives at $z=L$, $y=D$ and zero normal momentum with a largest endpoint error below $3\times10^{-14}$. Reversing the ray gives the reciprocal trajectory. This illustrates finite transport with full endpoint projection. It does not fit the archived two-leg schedule or produce reflection without a mouth interaction.

## Replay

~~~sh
python -m experiments.closure_ledger.antipodal_network.finite_optical_handle
python -m unittest discover -s tests -p test_finite_optical_handle.py
~~~

[Frozen protocol](finite_optical_handle_protocol.md) · [Full fixed-endpoint and moving-receiver results](../experiments/closure_ledger/runs/20261203_finite_optical_handle/result.json)
