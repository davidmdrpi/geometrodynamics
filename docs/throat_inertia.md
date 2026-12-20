# What inertia does a moving throat supply?

**A transverse deformation of the supported Alice surface has a calculable mass per unit tension. Driving only its rims still leaves the full earlier inertia deficit.** A distributed force can access the mass much more efficiently. In an exploratory calculation it reproduces the desired carrier value and slope with two fitted constants. Its first coupled pole is at **7.70078** times the carrier. The [source-only fold pair](source_only.md) used **4.002632**.

[Protocol fixed before the rim calculation](https://github.com/davidmdrpi/geometrodynamics/commit/f1fbcc0a9529d965919f608c62f01892b5dd920e) · [Numerical results](../experiments/closure_ledger/runs/20261219_throat_inertia/response.json) · [Interval certificate](../experiments/closure_ledger/runs/20261219_throat_inertia/certificate.json) · [Solver](../experiments/closure_ledger/antipodal_network/throat_inertia.py)

![A localized rim drive excites oscillations along the throat. Distributed springs move the waist against the equator. Their response departs from the target above the carrier.](../experiments/closure_ledger/runs/20261219_throat_inertia/throat_inertia.png)

The left panel compares two drives of the same transverse sector after removing translation. Each curve has its own amplitude normalization. The right panel shows the consequence of extrapolating the local fit.

The subsequent [stress calculation](distributed_traction.md) derives the actual spatial drive for a minimally coupled scalar. It also separates the axisymmetric pressure from the transverse response.

## Which mass is missing?

Use the [passive converter](passive_converter.md) in one real quadrature of its attractive channel U. Measure time in conformal units η. Set $Q=-\sqrt{\Omega/(2k)}\,q$. The follower energy is

$$
E=I\left[\frac{k}{\Omega^2}(Q')^2+k(Q-U)^2\right],\quad
I=0.025/1024,\quad k=b(r^2-1),\quad \Omega=r\omega_0.
$$

At $b=38.6007067$, $\omega_0=202.752$ and $r=4.002632$, the mass multiplying $(Q')^2/2$ is $2Ik/\Omega^2=4.29877\times10^{-8}$. At the carrier $Q/U=S_*=r^2/(r^2-1)=1.06657318$. The effective mass per squared drive is therefore **$4.89019\times10^{-8}$**, including the motion of the follower. This distinction matters for a deforming surface.

The [previous bound](converter_resonance.md) requires $T/b>0.99475$ from degrees of freedom outside the scalar handle. A proper mass M moving through displacement $\xi U$ contributes $T=M\xi^2\omega_0^2/(2I\lambda)$ for unit drive, where $d\tau/d\eta=\lambda=0.6976463262$. The bound concerns a kinetic response. It gives no fraction of the mouth's rest mass.

## Area action and the choice of coordinate

Assume a thin surface with positive tension σ and rest energy σ per proper area, in units with light speed one. Work in local flat charts at the frozen encounter. Hold the spherical band and catenoid profiles by supports that do no work on shifts of the circular slices. Transfer the [Klein reflection](../geometrodynamics/bulk/alice_handle_ports.py) to the transverse axes at the join. This is an effective material and seam hypothesis. The scalar wave action does not imply it. We use no global embedding of a Klein bottle in three-space and solve no Einstein junction conditions.

On a meridian use axial coordinate Z and radius $R(Z)$. Shift a circular slice to $(X+R\cos\phi,R\sin\phi,Z)$ in proper time τ. The determinant of the induced world volume gives the action

$$
-\sigma\int d\tau\,dZ\,d\phi\ R
\sqrt{1+(R_Z+X_Z\cos\phi)^2-X_\tau^2\cos^2\phi}.
$$

The terms along the azimuthal tangent cancel in the determinant. The linear term averages to zero. The quadratic action on one piece is

$$
\frac{\pi\sigma}{2}\int d\tau\,dZ
\left[\frac{R X_\tau^2}{\sqrt{1+R_Z^2}}
-\frac{R X_Z^2}{(1+R_Z^2)^{3/2}}\right].
$$

Use $s=0$ at the equator or waist, increasing to $L=\operatorname{atanh}(\cos 1)$ at the rim on both pieces. Write $R=\ell\rho$ with inherited $\ell=0.04584221373193455$. On the band $\rho=\operatorname{sech}s$, on the neck $\rho=\sin^2(1)\cosh s$. Both have $|dZ/ds|=R\operatorname{sech}s$. Including the two related halves gives

$$
S_2=\pi\sigma\int d\tau\sum_{\rm pieces}\int_0^L
\left[\ell^2 w X_\tau^2-g X_s^2\right]ds,\qquad
g=\operatorname{sech}^2s,\quad w=g\rho^2 .
$$

For a shape $X=f(s)Q$ the **proper inertia** is $M[f]=2\pi\sigma\ell^2\int w f^2\,ds$. Here and below integrals sum both pieces of the reduced half. A uniform shift has inertia $0.01044244\,\sigma$ in this action. The support and the rest of the mouth can also carry momentum. We exclude this shift from the internal inertia.

### What about breathing?

The [fixed-rim neck family](neck_collapse_protocol.md) supplies a separate check. Write $a=\ell\sin^2(1)$, $h=aL$, $R_b=a\cosh L$ and $R(Z;r)=r\cosh[(Z/h)\operatorname{arccosh}(R_b/r)]$. At $r=a$ the radial derivative is $D=\cosh s-s\sinh s/(L\tanh L)$. Expanding the axisymmetric area with $R_\tau=D\dot r$ gives

$$
M_r=4\pi\sigma a^2\int_0^L D^2 ds=0.00434839\,\sigma .
$$

The second derivative of the static area times σ is $4\pi\sigma\int_0^L[(f_s)^2-2gf^2]ds=19.09284\,\sigma$ with normal motion $f=D\operatorname{sech}s$. This gives a one-coordinate trial frequency 66.263 in proper time. Breathing is invariant under $\phi\to\phi+\pi$ and the winding-one drive changes sign. Their linear coupling vanishes if the contact preserves that symmetry. Even for transverse motion, varying a scalar action quadratic in the wave gives an interaction of order $X\Phi^2$ around zero wave background. A linear transducer requires another physical input. We test explicit contacts below.

## Internal response at the rim

At $x=(\ell\omega_0/\lambda)^2=177.496925$, solve $-(gX_s)_s=xwX$. The equator is free. The even transverse component has a free waist (N), the other has zero shift there (D). At the rim the shift is continuous and the two inward-coordinate fluxes add to the applied load. For unit rim shift the sum of fluxes is the stiffness A. Differentiation and integration by parts give $B=-x\,dA/dx=x\int wX^2ds$.

The N problem has a constant mode with weight $W=\int w\,ds$. In the mass inner product, a unit load on the **relative** rim coordinate is $\delta_{\rm rim}-w/W$. The unprojected compliance contains $-1/(xW)$ from translation. Hence

$$
G_{\rm int}=1/A+1/(xW),\quad
A_{\rm int}=1/G_{\rm int},\quad
B_{\rm int}=\frac{B/A^2-1/(xW)}{G_{\rm int}^2}.
$$

At zero frequency the balancing force gives flux $J(s)=\int_0^s w(t)\,dt/W$ on each piece. The static N compliance is $\int J^2/g\,ds$. For D it is $\int_0^L ds/g$ on the neck alone. D needs no projection.

| Drive | Static A | Carrier A | B | Proper mass / σ for unit internal rim shift | $(A(0)-A)/B$ |
|---|---:|---:|---:|---:|---:|
| N with translation removed | 6.75617 | −43.56303 | 1153.584 | 0.0858162 | 0.043620 |
| D | 1.46237 | −71.41123 | 1202.902 | 0.0894850 | 0.060582 |

Mass here uses the actual oscillating shape, $2\pi\sigma\ell^2 B/x$. Large interior excursions at fixed rim shift explain the large numbers. Much of the kinetic response comes with compensating strain energy.

Allow any static quadratic coupling of these two traces, the two independent scalar traces and massless contact coordinates, with nonnegative total static form. At fixed trace, only the interior stiffness changes. Static passivity bounds the attractive load by the summed stiffness drops weighted by squared trace amplitudes. Stationarity gives the negative load derivative in $y=(\omega/\omega_0)^2$ as the same sum with B in place of the drops. Thus the ratio cannot exceed the largest entry across the four sectors. This argument also covers either field separately.

The needed ratio is $1/S_*=0.937582$. The transverse maximum is below 0.060582. The scalar maximum remains larger at 0.0730593. Consequently the joint minimum slope is still 13.6875 and **any further independent ordinary inertia must still supply $T/b>0.99475$**. No choice of tension or trace normalization changes these inequalities. They apply to the specified rim traces and internal projection. A coupling to free center motion would also have to update the recoil equations.

## A distributed alternative, explored after the rim test

I screened several ways to spread a force, including opposite pulls on the two pieces, a tilt, a smooth cosine and a shift proportional to local radius. The last has a simple geometric interpretation. Impose the same fractional transverse offset on each circular section, then remove the common translation. The dimensionless profile is

$$
p=\rho-\frac{\int w\rho\,ds}{W}.
$$

The resulting profile puts **99.9972% of its mass norm squared** in the first nonconstant N eigenmode. This overlap is a geometric calculation for a selected profile. It is independent of the spring fit. The bare mode is at only 0.21699 carrier. The proper mass for a perfectly following displacement $X=\ell\gamma p U$ is

$$
M_{\rm lock}=2\pi\sigma\ell^4\gamma^2\int wp^2ds
=2.50947\times10^{-7}\,\sigma\gamma^2 .
$$

Here γ is the fractional offset per field amplitude. As a test of accessibility, add the positive spring energy $\pi\sigma C\int w(X-\ell\gamma pU)^2ds$ in proper units. This assumes the exterior coordinate acts throughout the surface instantaneously in the frozen rest frame. The scalar rim cannot implement this law by itself. A causal propagation model for that drive remains open.

For unit drive set $u=X/(\ell\gamma)$. With $K=-\partial_s(g\partial_s)$ the forced problem and the conformal load are

$$
[K+(C-xy)w]u=Cwp,\quad
F=D C\int wp(p-u)\,ds,\qquad D=\pi\sigma\lambda\ell^2\gamma^2/I .
$$

Stationarity gives $-F'(1)=D x\int wu^2ds$ at the carrier. Solve the slope ratio first for C on $[2x,100x]$, then set D by $F(1)=-b$. This inverse calculation requires **$C=10517.56$ and $\sigma\gamma^2=0.131613$**. Neither is independently fixed. Once the slope equation has an admissible root, the two matches follow by construction. They demonstrate nonuniqueness of the realization and give no independent support for the fitted converter. At these values the carrier mass per $\sigma\gamma^2$ is $2.59217\times10^{-7}$. Multiplying by the fitted product and dividing by λ recovers the required effective mass. The surface rest energy $4\pi\sigma\ell^2\int\rho^2ds$ times $\gamma^2$ would have to equal 0.00306953 in mouth units. No identification of surface energy with the whole mouth mass is needed.

| Frequency / carrier | Distributed $F/b$ | Target $F_*/b$ |
|---|---:|---:|
| 0 | +0.048588 | 0 |
| $\sqrt{0.98}$ | −0.978676 | −0.978697 |
| 1 | −1.000000 | −1.000000 |
| $\sqrt{1.02}$ | −1.021339 | −1.021360 |
| 2 | −4.373297 | −4.998248 |
| 3 | −10.889604 | −19.254858 |

The sampled band edges differ by at most $2.12\times10^{-5}b$. The nonzero static load already rules out exact equality. For any finite positive C, zero static energy would require a constant shift simultaneously equal to the nonconstant profile. Every internal squared frequency is raised by C in unit geometry. The first coupled pole is $\sqrt{(C+8.35745)/x}=7.70078$ carriers. The fitted single spring has its pole far below that. A local slope does not identify an actual pole when there is static stiffness.

The predicted peak slice speed in the linear response is $2.277|\gamma U|$ in proper units. Small motions require this to be much less than one. The result concerns one real quadrature. The second quadrature would also need a physical realization. We have neither inserted these fitted springs in the two-time equations nor demonstrated recoil or closure with them. The next physical input is a source of distributed transverse traction with a calculable gain, stiffness and propagation time.

## Checks

- The tests differentiate the full induced metric determinant, the fixed-rim area and the radial profile. A separate mass-lumped solver balances the rim force before integration. From 1,024 to 4,096 panels per segment the maximum errors in A fall from 0.00486 to 0.000304 and in B from 0.234 to 0.0147 or less. Differencing the continuous solution in y gives B within $10^{-6}$.
- The [interval solver](../experiments/closure_ledger/antipodal_network/certify_inertia.py) uses $v=\operatorname{sech}(s)X$. Then $v''=(1-2g-x\rho^2)v$, the rim flux per unit shift is $g(v'/v+\tanh L)$ on each side, and the mass integral uses $\rho^2v^2$. The [previous Taylor bounds](converter_resonance.md) still hold. On each complex disk $|g|\le4$, so the coefficient bound $1+8+196\cdot4<32^2$ suffices. The projected static integrals use closed antiderivatives. The certificate inherits the same clock and length boxes and covers the rim inequality only.
- For the exploratory springs, the first pole changes by less than 0.000002 over the three meshes. A separate dense modal sum checks the forced solve on a small mesh. These numbers are numerical estimates.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLBACKEND=Agg
python -m experiments.closure_ledger.antipodal_network.throat_inertia
python -m experiments.closure_ledger.antipodal_network.certify_inertia
python -m experiments.closure_ledger.antipodal_network.plot_throat_inertia
python -m pytest -q tests/test_throat_inertia.py tests/test_converter_resonance.py
~~~
