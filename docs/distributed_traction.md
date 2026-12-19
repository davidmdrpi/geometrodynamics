# Distributed traction from the scalar field

**The winding-one wave squeezes the waist at the design frequency. Its transverse force on the original surface is exactly zero.** A uniform time derivative of the scalar can turn on a linear transverse force. It acts on the spherical band and vanishes on the catenoid. With this additional background, the normalized slope of any attractive load in the contact class below is **at least 2.5**. The [source-only histories](source_only.md) require 1.06657.

[Protocol](https://github.com/davidmdrpi/geometrodynamics/commit/eadd84b14306e1f2551165aac5618631375847be) · [Solver](../experiments/closure_ledger/antipodal_network/distributed_traction.py) · [Numerical results](../experiments/closure_ledger/runs/20261219_distributed_traction/response.json) · [Interval bounds](../experiments/closure_ledger/runs/20261219_distributed_traction/certificate.json)

![Scalar stress changes sign along the band and stops at the rim. The resulting displacement propagates into the neck and differs from the smooth radius profile.](../experiments/closure_ledger/runs/20261219_distributed_traction/distributed_traction.png)

The figure uses the N sector at half bias energy relative to bare tension. Left is the signed amplitude of the local force divided by the local mass density, before the center constraint. Right is the harmonic shift with the common translation removed, compared with the [previously imposed profile](throat_inertia.md). Each curve is normalized separately. The shift phasor has a factor of i relative to the scalar.

## Work from the induced metric

Keep the supported circular surface, length $\ell$, tension $\sigma$ and local clock $\lambda$ of the [inertia calculation](throat_inertia.md). Assume the scalar acts on the surface through its induced metric. This identifies the incident field with the internal scalar after transmission at the rim. Transmission strength is unspecified. Use dimensionless $t=\tau/\ell$, shift $u=X/\ell$ and scalar $\Phi=\Phi_{\rm physical}/(\ell\sqrt{\sigma})$ for a canonically normalized scalar. Divide the action by $\sigma\ell^3$. In these units the action away from the contacts is

$$
S=-\int\sqrt{-h}\left(1+\tfrac12 h^{ab}\Phi_a\Phi_b\right)dt\,ds\,d\phi .
$$

The undeformed metric is $h=\operatorname{diag}(-1,\rho^2,\rho^2)$. Use one continuous s running from 0 at the equator to $2L$ at the waist, with $L=\operatorname{atanh}(\cos 1)$. The band radius is $\rho=\operatorname{sech}s$, the neck radius $\rho=\sin^2(1)\cosh(2L-s)$. Radius and first derivative match at the rim. Integrals below refer to one half divided by π. The symmetry-related half gives the same equations.

To shift a circle along the cosine axis, put $Y=\rho\cos\phi$. Then $\delta h_{ab}=Y_a\,\partial_b\delta u+Y_b\,\partial_a\delta u$. With $T^{ab}=\Phi^a\Phi^b-h^{ab}\Phi_c\Phi^c/2$ the exact first variation of the scalar part about the undeformed geometry is

$$
\delta S_\Phi=\int\sqrt{-h}\,T^{ab}Y_b\,\partial_a\delta u .
$$

This weak form includes the work at boundaries. For any winding-one waveform $\Phi=v_c(s,t)\cos\phi+v_s(s,t)\sin\phi$, the stress is unchanged by a half turn while $Y_b$ changes sign. The angular integral vanishes for either transverse axis, including both traveling directions, reflected waves and arbitrary delays. The scalar stress has harmonics 0 and 2. There is no term linear in the wave about a vanishing field.

### A force that survives the symmetry

Consider the fixed-rim breathing coordinate of the [neck family](neck_collapse_protocol.md), with radius variation $D(s)=\cosh s-s\sinh s/(L\tanh L)$, now measuring s from the waist to the rim for this paragraph. For a real scalar $v(s)\cos\phi\cos(zt)$ with $v(L)=1$ and $z=\ell\omega_0/\lambda=13.3227972$, define $P=z^2v^2$ and $J=(v_s^2-v^2)/\rho^2$. The azimuthal and cycle-averaged generalized force in the stated units is

$$
\overline{Q}_a=\frac14\int_0^L
\left[\rho_s D_s(P+J)+\rho D(P-J)\right]ds .
$$

This follows from $\delta h_{ss}=2\rho_s D_s\,\delta a$ and $\delta h_{\phi\phi}=2\rho D\,\delta a$. The time derivative term in virtual work averages to zero. The sine sector uses the same formula. The N and D forces are **−15.1191** and **−193.837** per squared rim amplitude. Positive displacement widens the waist. Independently, differentiating the on-shell scalar neck stiffness at fixed rim gives $-\partial_a A_{\rm neck}/4$ and reproduces both forces. A harmonic wave also produces a twice-frequency term. In a regular small-amplitude expansion the waist moves at second order and feeds back on the scalar at third order. The sign of the mean force alone establishes neither collapse nor a closed trajectory.

## A linear coupling from a background current

Test the extra field $\Phi_0=qt$, a solution of the free scalar equation in the frozen geometry. It carries energy density $e=q^2/2$ in units of σ. The constant derivative and the stress are stationary. The field value need not satisfy any proposed global identification. No origin for this current is assumed in the source-only histories. The supports must balance its background pressure.

Put $\Phi=qt+v\cos\phi$. Write $g=\operatorname{sech}^2s$ on the band and $\operatorname{sech}^2(2L-s)$ on the neck, and $w=g\rho^2$. The mixed part of the quadratic action before integration by parts is

$$
q\int[-u_t(\rho_s v_s+\rho v)+u_s\rho_s v_t]\,ds\,dt .
$$

The rim terms cancel by continuity. At the equator and waist $\rho_s=0$. Integrating by parts gives the reduced Lagrangian

$$
\mathcal L_2=\frac12\int\left[
\rho^2 v_t^2-v_s^2-v^2+(1+e)w u_t^2-(1-e)g u_s^2
+2q f u v_t\right]ds ,
\qquad f=\rho-\rho_{ss}.
$$

The homogeneous scalar increases inertia and reduces the restoring tension. Both changes come from the second variation of its kinetic term. Require $0\le e<1$ so the spatial quadratic form is positive apart from translation. The velocity coupling cancels in the energy. In particular, the force and its reciprocal term are fixed together,

$$
\begin{aligned}
(1+e)w u_{tt}-(1-e)(g u_s)_s &= q f v_t,\\
\rho^2 v_{tt}-v_{ss}+v &= -q f u_t + J_{\rm rim},\\
f_{\rm band} &= 2\rho^3,\qquad f_{\rm neck}=0 .
\end{aligned}
$$

Thus a shift can reach the neck **by propagation** despite zero local transverse drive there. In N we also solve a constrained internal problem with $\int wu\,ds=0$, adding a balancing multiplier times w. Keeping the free shift is a separate control. We use the local unconstrained equations for signal times because the global constraint can redistribute acceleration instantly.

### Propagation and mode content

Along proper meridional distance the scalar speed is one and the shift speed is $\sqrt{(1-e)/(1+e)}$. The coupling is lower order. At $e=1/2$ the earliest scalar signals from an impulsive rim source reach the equator and waist at $t=\int_{\rm band}\rho\,ds=0.57080$ and $t=\int_{\rm neck}\rho\,ds=0.45465$. The shift can be excited locally as the scalar reaches the equator. To reach the waist, shift motion has to traverse the neck at the slower speed.

| First signal | Characteristic time | First magnitude above $10^{-5}$ | First above $10^{-3}$ |
|---|---:|---:|---:|
| Scalar at equator | 0.57080 | 0.56148 | 0.56479 |
| Scalar at waist | 0.45465 | 0.44753 | 0.45001 |
| Shift at equator | 0.57080 | 0.56632 | 0.57093 |
| Shift at waist | 0.78747 | 0.78230 | 0.78974 |

Times are in units of ℓ in the proper frame. Multiply by 0.0657098 for the frozen conformal time. The last two columns use 2,048 panels per piece, a unit scalar impulse, N parity and zero incoming motion. Discrete precursors give early crossings. At the smaller threshold the maximum discrepancy decreases from about 0.036 to 0.0094 over four grid levels. A finite threshold also delays detection of a smoothly rising signal.

For the harmonic solve take $v=V e^{-izt}$ and $u=iH e^{-izt}$ with real amplitudes. The phase choice makes the two off-diagonal terms equal to $zqf$. Normalize to unit scalar trace. Let A be the sum of scalar fluxes into the rim from both end solutions and $B=-dA/dy$ at $y=(\omega/\omega_0)^2=1$.

| e | N A | N B | D A | D B | N first mode | N radius profile |
|---:|---:|---:|---:|---:|---:|---:|
| 0 | −38.628 | 690.835 | −82.103 | 1156.510 | no force | no force |
| 0.1 | −43.160 | 1047.508 | −72.177 | 960.562 | 0.2582% | 0.2513% |
| 0.5 | −27.372 | 418.758 | −70.221 | 922.042 | 0.3143% | 0.3077% |
| 0.9 | −28.168 | 603.031 | −70.882 | 883.851 | 0.3169% | 0.3102% |

The last columns measure squared overlaps of the projected local acceleration $fV/w$ with the first internal mode and with $\rho-\langle\rho\rangle_w$ in the mass inner product. Remove the weighted mean before normalizing. These two directions are nearly parallel, so their shares cannot be added. The earlier 99.9972% was the overlap **between those directions**. Here the propagated scalar changes sign along the band and drives a very different pattern. These numbers characterize the spatial drive, not the fraction of energy absorbed.

## A slope bound for every stable current

Allow any frequency-independent quadratic contact on the two **scalar** rim traces, including mixing and massless coordinates, with nonnegative total static form. There is no separate applied mechanical rim force. The following argument works with or without the shift constraint. The length, parity and clock are those of the [scalar certificate](converter_resonance.md).

At fixed unit exterior drive let F be the stationary dynamic quadratic form, normalized without the common factor of one half. Write $F=K-yM+2\sqrt y\,C$ at the stationary amplitudes. K includes the static contact, M the kinetic form evaluated with the carrier frequency, and $C=zq\int fVH$. Stationarity removes implicit amplitude derivatives. Thus at the carrier

$$
E=K+M=F-2F'(1).
$$

This identity includes the reciprocal velocity coupling. It avoids assigning the derivative to bare kinetic energy alone.

For scalar trace a let $A_0$ be the relaxed zero-frequency scalar stiffness. Static passivity permits a contact contribution as low as $-A_0|a|^2$, summed over sectors. The shift can relax to zero at zero frequency. At the carrier, stationary variation of the internal fields gives their dynamic form as scalar rim flux times trace. In the neck the scalar equation is unchanged. Write $A_n$ for its unit-trace flux and $E_n=A_n+2B_n$ for its positive energy. Let P denote the scalar and shift energy on the band. Dropping the nonnegative neck shift energy gives $E\ge P+(E_n-A_0)|a|^2$ per sector, with contact inequalities understood after summing.

Test the scalar band equation against a linear ramp ψ from zero to one over the last $h=1/8$ of the band. Put $x=z^2$. The band flux is

$$
j=\int_{\rm band}\!\left[V_s\psi_s+(1-x\rho^2)V\psi+zq f H\psi\right]ds .
$$

The band energy controls $|V_s|^2+(1+x\rho^2)|V|^2+x(1+e)w|H|^2$. Cauchy–Schwarz gives

$$
|j|^2\le P\int\left[\psi_s^2+
\left(\frac{(1-x\rho^2)^2}{1+x\rho^2}
+\frac{2e}{1+e}\frac{f^2}{w}\right)\psi^2\right]ds
\le P\left[h^{-1}+(1+x+4)h/3\right]<17P
$$

for positive P, using $f^2/w=4\rho^2$ on the band. The bound extends to zero P by continuity. Hence $|aj|\le P/4+17|a|^2$. Combining both legs and the static contact gives

$$
-F\le\sum_i\left[P_i/4+(17+A_{0i}-A_{ni})|a_i|^2\right].
$$

| Sector | $A_0$ | $A_n$ | $E_n$ | $(E_n-A_0)/4-(17+A_0-A_n)$ |
|---|---:|---:|---:|---:|
| N | 1.08061 | 2.80555 | 72.9260 | 2.6863 |
| D | 2.39112 | −40.66940 | 960.8001 | 179.5417 |

Both last entries are strictly positive under [directed rounding](../experiments/closure_ledger/antipodal_network/certify_traction.py). It follows that $-F\le E/4$. For a finite differentiable attractive response,

$$
\boxed{\displaystyle \frac{-F'(1)}{-F(1)}\ge\frac52.}
$$

This conservative bound excludes the target for the entire stable current range without searching for favorable poles. A singularity with nonzero residue at the carrier also fails to match the finite target. Independent positive overall normalizations cancel. The certificate does not cover an external distributed force, additional matter, a changed geometry, or nonlinear feedback from a finite wave.

## Numerical checks and limits

- The table uses a continuum transfer solve and centered differences in y with steps $10^{-5}$ and $5\times10^{-6}$ and Richardson extrapolation. The largest difference between the two raw derivatives is 0.00098. With translation retained, N at $e=0.5$ gives $A=-27.30247$ and $B=417.0973$.
- A separate symmetric lumped mesh evaluates B from the kinetic and mixed terms. At 4,096 panels per piece, the maximum differences from the continuum are 0.00095 in A and 0.454 in B, both rounded up. The largest B discrepancy is at $e=0.9$ in N. Successive doublings reduce the errors by approximately four. Only the slope inequality uses interval arithmetic.
- The tests expand the full metric numerically, differentiate the fixed-rim neck response, verify the energy identity, and compare pulse arrivals and both harmonic solves. The archived source-only [recoil follow-up](source_only.md) uses the old fitted converter.
- No absolute pressure for a particular history follows without mapping its field normalization onto this surface. A direct next calculation is the retarded, amplitude-dependent response of the breathing coordinate to the same wave, including its backreaction on scalar scattering. No new closed history is claimed.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLBACKEND=Agg
python -m experiments.closure_ledger.antipodal_network.distributed_traction
python -m experiments.closure_ledger.antipodal_network.certify_traction
python -m experiments.closure_ledger.antipodal_network.plot_distributed_traction
python -m pytest -q tests/test_distributed_traction.py tests/test_throat_inertia.py
~~~
