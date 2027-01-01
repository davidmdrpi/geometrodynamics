# What changing the Ricci action cannot fix

**On the regular branches considered here, physical null energy and
auxiliary null curvature have the same sign for corresponding rays.** In
the plane times sphere model, an auxiliary transverse area already
contracting cannot recover. The conserved magnetic flux also puts a
finite bound on a weighted physical light distance. This part does
not use the Born–Infeld determinant action.

There is a separate result for that action. Following the two physical
sphere minima in [#469](palatini.md) further gives two maxima, then
a loss of invertibility in the equations for the physical rates. All
five positive cases reach this obstruction with finite radii. A simple
fold predicts physical curvature growing as inverse remaining time
**cubed**. The observation of the fold is numerical.

[Protocol](auxiliary_focusing_protocol.md) · [Bounds](../geometrodynamics/bulk/auxiliary_focusing.py)
· [Continuation up to the fold](../experiments/auxiliary_focusing/fold.py)
· [Results](../experiments/auxiliary_focusing/results.json)
· [Tests](../tests/test_auxiliary_focusing.py)

![Physical radius in the two 96 runs. Both rise to a maximum and then fall to the fold](../experiments/auxiliary_focusing/second_turn.svg)

## 1. A sign theorem without a fluid rest frame

Take a six-dimensional action with gravitational density
$\sqrt{-g}\,f(P)/2$ in Einstein units. Here
$P=g^{-1}\mathrm{Ric}_{(\cdot\cdot)}(\Gamma)$ and $f$ is a scalar
function of its matrix invariants. Matter couples minimally to $g$
and is independent of the connection. Use the branch with the
connection given by the auxiliary Levi-Civita connection, up to
projective gauge. This is the standard
[Ricci-based mapping](https://arxiv.org/abs/1801.10406)
([review, equations 8–9](https://arxiv.org/abs/2203.04116)).
With $df=\operatorname{tr}(\Sigma\,dP)$ and
$T=g^{-1}T_{\rm cov}$ the equations give

$$
P\Sigma=\tfrac12 f I+T,\qquad q=g\Omega,\qquad
C\Omega^{-1}=\Sigma,\qquad C=\sqrt{\det\Omega}=(\det\Sigma)^{1/4}.
$$

The last power follows by taking the determinant in six dimensions.
Require a nonsingular branch with $C>0$ and a real $g$-self-adjoint
square root $S=\sqrt\Omega$ commuting with $T$. In particular this
holds on the positive-spectrum branch using the principal square
root. The invariant derivative commutes with $P$, so $\Omega$ and
$T$ commute. The argument includes non-diagonalizable positive-spectrum
deformations.

For any $q$-null $k$, set $n=Sk$. Then $g(n,n)=q(k,k)=0$.
Since $q^{-1}\mathrm{Ric}(q)=(f I/2+T)/C$,

$$
\boxed{ C\,\mathrm{Ric}(q)(k,k)
=q(k,Tk)=g(Sk,T Sk)=T_{\rm cov}(n,n). }
$$

The map is invertible, so the physical null energy condition is
equivalent to auxiliary null convergence here. The vectors generally
differ. There is no conclusion about the sign of $\mathrm{Ric}(g)$.
Tests use a quadratic Ricci action with both signs of the quadratic
coefficient, a boosted anisotropic frame and a null-flow Jordan block.

For a twist-free auxiliary null congruence,
$\theta'=-\theta^2/4-\sigma^2-\mathrm{Ric}(q)_{kk}$. Reversing
negative expansion on that congruence before a caustic requires
violating an assumption. In fact, to reach zero from $\theta_0<0$,
the integral of $-T_{\rm cov}(Sk,Sk)/C$ over auxiliary affine parameter
must equal $|\theta_0|+\int(\theta^2/4+\sigma^2)\,d\lambda$.
This local statement allows radial inhomogeneity. A regular caustic
can occur in a closed universe. Focusing alone does not prove a
curvature singularity or preclude every timelike radius minimum.

## 2. What the plane flux adds

Now restrict to the homogeneous geometry of [#468](core_screen.md).
Use auxiliary proper time $\tau$ in units of the entry length $L$,
auxiliary plane scale $a$, sphere radius $R$ and rates
$A=a'/a$, $B=R'/R$. Take a Cartesian beam along one plane direction.
The transverse sheet has area proportional to $aR^3$. This choice
avoids the extra radial divergence of a polar bundle from a point.
For $J=-(A+3B)/a$, the radial null equation gives exactly

$$
J'=\frac{A^2+3B^2+(\rho+p_a)/C}{a}.
$$

Indeed the normalized auxiliary null Ricci component in these units
is $-A'-3B'+3AB-3B^2$. With ordinary null stress, $J_0>0$ persists.
In particular a minimum of $R$ cannot reopen the whole sheet while
the other direction contracts sufficiently fast.

The uniform Maxwell field on the plane has constant coordinate
component $F_{xy}$. Put $b=L|F_{xy}|>0$ and
$Z=\Omega_a^2/C$. Since the physical plane scale is $a/\sqrt{\Omega_a}$,
the Maxwell contribution to $(\rho+p_a)/C$ is $b^2 Z/a^4$.
The remaining projected matter has nonnegative radial null stress.
This uses the plane field, distinct from the sphere three-form.
Then with $m=b\sqrt Z$,

$$
J'\ge aJ^2/4+m^2/a^5,\qquad
L\frac{dJ}{dx_q}\ge a^2J^2/4+m^2/a^4,
\qquad dx_q=L\,d\tau/a.
$$

Minimizing each right side over $a>0$ at fixed $J,m$ gives
$a^6=20m^2/J^2$ and $8m^2/J^2$ respectively. Thus the first lower
bound is $6m^{1/3}J^{5/3}/20^{5/6}$ and the second is
$3m^{2/3}J^{4/3}/4$. These pointwise minima need no monotonicity
of $Z$. Integrate to any regular slice with $J_1\ge J_0$,

$$
\begin{aligned}
\int Z^{1/6}d\tau &\le
\frac{20^{5/6}}{4b^{1/3}}(J_0^{-2/3}-J_1^{-2/3}),\\
\int Z^{1/3}dx_q &\le
\frac{4L}{b^{2/3}}(J_0^{-1/3}-J_1^{-1/3}).
\end{aligned}
$$

For a common upper bound drop the final inverse powers. These
inequalities restrict any regular homogeneous continuation, even
one where the auxiliary volume clock of #469 no longer works.

### The physical clock and physical light

Let $(s_0,s_a,s_R)$ be the positive eigenvalues of $\Sigma$ with
multiplicities $(1,2,3)$. Write $t$ for physical proper time in units
of $L$ and $x_g$ for the coordinate distance covered by physical
light over the same slices. Substituting $d\tau=\sqrt{\Omega_0}dt$
and $dx_q=\sqrt{\Omega_0/\Omega_a}\,dx_g$ gives

$$
Z^{1/6}d\tau=\frac{s_R^{1/2}}{s_0^{1/3}}dt,\qquad
\boxed{ Z^{1/3}dx_q=\left(\frac{s_R^3}{s_0^5}\right)^{1/12}dx_g.}
$$

**The plane eigenvalue cancels from both physical bounds.** If
$s_R$ stays bounded away from zero and $s_0$ stays bounded above,
both the remaining physical time and physical light range are finite.
Changing just the plane response cannot remove this restriction at
fixed $J_0,b,L$. No fixed lower bound on the weight is assumed in
the integral version. A branch approaching degeneracy may exhaust
finite weighted distance over much longer physical distance.

For scale, use the two actual Einstein projections, where $q=g$ at
entry, $b=2L|A_{\theta,0}/x^2|$ with the regular axis coefficient
understood as a limit, and $a_0=N_0$. These are reference initial
values. A different action needs its own constrained $J_0$.

| Entry | Weighted time ceiling | Weighted distance ceiling | Maximum mean light weight to reach 0.05 |
|---|---:|---:|---:|
| 96 | 4.203e6 | 5.550e−8 | 1.110e−6 |
| 128 | 3.004e6 | 5.002e−7 | 1.001e−5 |

The table rounds upward. The last column divides the preceding
column by 0.05 and averages with respect to $dx_g$. Equivalently the
weight is $\sqrt{c_R}\,s_0^{-1/6}$ where
$c_R=\sqrt{s_R/s_0}$ is the sphere-direction auxiliary light speed
relative to physical light. For example, with $s_0\le2$, reaching
that distance would require $c_R$ to dip below $1.6\times10^{-12}$
or $1.3\times10^{-10}$ respectively. Very slow is different from
imaginary. This is a necessary condition only. The full closed
solution need not preserve the homogeneous plane flux, and 0.05 is
a comparison scale, not a receiver introduced into the patch.

## 3. Where the positive Born–Infeld solutions end

The [#469 review](https://github.com/davidmdrpi/geometrodynamics/pull/469#pullrequestreview-6585508718)
reported two second turns and a limiting pressure ratio near 2.67.
Here we stop directly at a zero of the physical rate determinant.
The calculation is a continuation of the homogeneous background
beyond the old safety thresholds. It does not establish that the
full perturbation equations remain hyperbolic that far.

Use $e=\epsilon/L^2>0$, $d=1-e p_R$ and $r=(1-e p_a)/d$.
The pressure factors are $s_R=d,s_a=rd$. Carry $\log d$ and form
the other factors by exact stress differences, cancelling the large
kinetic terms. In the [rate solve](palatini.md) write
$M(h,j)^T=v$ with $h,j$ the physical rates. Use unknowns
$((2h+3j)/d,j)$, and multiply the old clock derivative by
$\Delta=d\det M$. Twice the determinant in the new variables equals
$\Delta$. The adjugate gives $\Delta h,\Delta j$ without dividing
by the vanishing factor. The new parameter $u$ obeys
$d\eta/du=\Delta$ for $\eta=-\log(V_q/V_{q,0})$. We stop at the
first detected zero, with no branch choice beyond it.

### Why 8/3?

Keep just stiff kinetic energy and sphere flux in the pressure
derivatives. In units multiplied by $e$, these are
$k=1-d-z$ and $z=(r-1)d/2$. At fixed field values their rate terms
are $-2k(2h+3j)$ and $-6zj$. Differentiating the deformation gives

$$
\Delta=\frac{d^2(r^2-2r-2)+d(8-2r)+3r-8}{2r(d-2)} .
$$

Thus $\Delta\to (8-3r)/(4r)$ at small $d$ and fixed positive $r$.
A tiny sphere flux becomes important when it competes with $d$.
All runs retain the full matter of #469. At their determinant zeros
the simplified expression differs from zero by less than $10^{-12}$.

| Core | e | Sphere min → max | Final $R/R_0$ | Final $d$ | Ratio $r$ | Physical $t$ | Physical light distance |
|---|---:|---|---:|---:|---:|---:|---:|
| 96 | 1e−4 | 0.46694 → 0.56904 | 0.48414 | 1.3785e−9 | 2.666667 | 0.78815 | 8.529e−21 |
| 96 | 1e−6 | 0.31619 → 0.39440 | 0.33588 | 2.3178e−10 | 2.666667 | 0.69188 | 6.406e−21 |
| 128 | 1e−4 | none | 0.28248 | 0.004785 | 2.662402 | 0.65924 | 7.818e−20 |
| 128 | 1e−6 | none | 0.16769 | 0.001956 | 2.664926 | 0.63812 | 7.471e−20 |
| 128 | 2.084e−11 | none | 0.04939 | 0.000165 | 2.666520 | 0.63523 | 7.396e−20 |

The five runs reach the obstruction with positive metric factors.
It is the derivative of the map that fails. The normalized numerator
$\sqrt e\,\Delta j$ ranges from −0.345 to −0.292. Thus the source
does not satisfy the compatibility condition for finite rates there.

### Curvature at a simple fold

This further check is exploratory. Suppose the rescaled solution
is smooth through its one-sided limit $u_*$, with $\Delta'(u_*)<0$
and finite positive lapse ratio and auxiliary contraction. Then
$dt/du=\Delta/(\sqrt{\Omega_0}S)$ for $S=-2A-3B$. Put
$\beta=-t''(u_*)/2>0$ and $v_a,v_R$ equal to the limiting derivatives
of the two physical log scales with respect to $u$. For
$\delta=t_*-t$, $\delta\sim\beta(u_*-u)^2$. The physical rates have
leading terms $v_i/(2\sqrt{\beta\delta})$. Consequently

$$
\boxed{\lim_{t\to t_*}\delta^3 L^4 K_g=
\frac{2v_a^2+3v_R^2}{4\beta}.}
$$

The time-space sectional squares dominate. The purely spatial terms
grow at most as $\delta^{-2}$ because the limiting radius is nonzero.
This differs from the inverse fourth power at the [Einstein axis](vortex_tip.md).
Here the measured slopes of $\Delta$ range from −1.165 to −0.978.
In table order the predicted coefficients are 30.394, 292.51, 34.588,
335.13 and 70393. We computed physical curvature from the time
derivatives before the fold and integrated the last proper-time ticks
by eight-point Gauss quadrature. At parameter gaps 0.01, 0.001 and
0.0001 the scaled curvature moves toward the predicted coefficient
in all ten integrations. The largest discrepancy at the closest
sample is below 0.0032%. These checks share the same equations.

## What the closed geometry changes

Even without magnetic flux, $d\lambda=a\,d\tau$ gives
$dJ/d\lambda\ge J^2/4$ in the plane core. At positive entry $J_0$,
the regular positive-area description lasts at most $4/J_0$ in this
affine normalization. In a closed geometry a shrinking congruence
can instead reach an ordinary axis. The scale of the spatial slice
can have a minimum while null convergence holds.

The [review of this calculation](https://github.com/davidmdrpi/geometrodynamics/pull/470#pullrequestreview-6586138924)
gives a useful example. On the closed five-sphere with positive
Born–Infeld parameter $e$, a formal fluid with $p=-\rho/2$ and
$e\rho=1$ at radius $5\sqrt e$ turns near $0.832\sqrt e$ where
the corresponding Einstein solution keeps contracting. As a barotrope
it has negative sound speed squared. And the auxiliary equatorial
four-sphere already has two negative future expansions during auxiliary
contraction. A later timelike bounce cannot establish prevention.

The review also resolves a separate warning at the velocity fold.
In its three 128 projections the smallest radial matter kinetic
coefficient tends to zero approximately linearly in $\Delta$, while
the gradient coefficient remains positive. The inferred characteristic
speed grows like $\Delta^{-1/2}$ and passes physical light very close
to the fold. This is exploratory. The crossing in the 96 projections
was unresolved. The [additional controls supplied in review](../tests/test_auxiliary_focusing_controls.py)
check one such crossing, the closed fluid example, order-one source
terms, moving frames and corrupted archives. Even an integrable double
time integral of the leading $\delta^{-3/2}$ tidal term would give
no smooth continuation rule.

## Checks and limits

Use DOP853 with maximum steps 0.06 and 0.025, relative tolerances
$2\times10^{-9}$ and $2\times10^{-11}$ and absolute tolerance
$10^{-33}$. Across resolutions, all compared endpoints and turns
agree within $8\times10^{-12}$ relatively. Agreement with #469 at
$d=0.01$ is within $4\times10^{-12}$ in radius, time and both
distances. The largest sampled fractional auxiliary constraint
residual is below $2.2\times10^{-11}$ and the maximum absolute
pressure-factor defect below $5\times10^{-15}$. Integrated weighted
times and distances use less than $2.2\times10^{-7}$ of their finite
segment ceilings. The general inequalities are deliberately loose.

No interval certification of the numerical inputs, fold or asymptotic
profile is claimed. A decisive inhomogeneous test would track both
auxiliary expansions, the radial energy flux and the magnetic field
on a moving sheet. It must distinguish an ordinary caustic from
curvature growth. Changing the Ricci function alone cannot reverse
the expansion along the same regular auxiliary rays under the
hypotheses of section 1.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -m experiments.auxiliary_focusing.score
python -m experiments.auxiliary_focusing.plot
python -m pytest -q tests/test_auxiliary_focusing.py
python -m experiments.auxiliary_focusing.run /tmp/folds.json
```
