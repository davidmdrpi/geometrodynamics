# A physical sphere reopens briefly and then contracts again

**Two physical radius minima, no complete regular bounce.** In core 96
with positive coupling the physical sphere and then its transverse area
turn outward. The extended runs below find a second sphere turn
back toward collapse. The radial matter equations tested here still have real
speeds at those turns. But by the sphere minimum the auxiliary metric,
which carries gravitational waves, is already contracting fast enough
to force a finite limit on its regular homogeneous evolution.
Core 128 turns in the plane directions instead. Negative coupling
encounters an ill-conditioned relation between the metrics before
any observed minimum.

[Registration](palatini_protocol.md) · [Model](../geometrodynamics/bulk/palatini_core.py)
· [Run](../experiments/palatini/run.py) · [Data](../experiments/palatini/results.json)
· [Replay](../experiments/palatini/score.py) · [Tests](../tests/test_palatini.py)

![Physical sphere and area turn while auxiliary area and gravity speed fall and auxiliary curvature rises](../experiments/palatini/bounce.svg)

These are local homogeneous projections of the two [#444](vortex_continuation.md)
entries, as in [#468](core_screen.md). The labels 96 and 128 identify
different inputs. The observed turn is a minimum in time of a spatially
uniform three-sphere radius. It establishes neither a spatial flare-out
nor an Alice identification. We do not match this patch to the original
closed universe or change its topology.

## What turned?

Write $a,R$ for the physical plane scale and sphere radius. Transverse
area means $aR^3$ per unit transverse coordinate on a Cartesian radial
sheet, or up to a fixed radial factor on a comoving polar orbit.
The physical clock unit is the entry value $L=N_0 T_0$ and
$e=\epsilon/L^2$. The two small positive couplings marked † implement
one common dimensionful coupling. Negative partners use the same
magnitudes. The primary stop is the first algebraic margin at 0.01.
The last two columns use the **physical** sphere radius and the
**auxiliary** plane-direction gravity speed at that primary stop.

| Core | Positive $e$ | First minimum | Value / entry | $R/R_0$ at stop | $c_g$ at stop |
|---|---:|---|---:|---:|---:|
| 96 | 1e−4 | sphere | 0.466945 | 0.478154 | 0.07089 |
| 96 | 1e−6 † | sphere | 0.316194 | 0.323784 | 0.07089 |
| 128 | 1e−4 | plane | 0.481339 | 0.327555 | 0.08081 |
| 128 | 1e−6 | plane | 0.327667 | 0.203374 | 0.07382 |
| 128 | 2.084e−11 † | plane | 0.133310 | 0.062333 | 0.07105 |

At each 96 sphere minimum the radial gravity speed is approximately
0.2684 times physical light speed. The slowest positive radial matter
speed is 0.2827. The physical radial null Ricci component is negative.
At the later area minimum the gravity speed is about 0.1618. By the
last, 0.0001, margin the sphere has reached 0.50863 or 0.34442 of
entry. In the first run $\epsilon^2 K_g$ falls from $3.64\times10^{-4}$
at the primary stop to $5.02\times10^{-5}$, while $\epsilon^2 K_q$
grows from $2.54\times10^5$ to $2.57\times10^{10}$. Looking at
physical curvature alone would miss the problem.

All four registered predictions pass on the sampled histories.

* **P1.** No complete bounce through the screen. Only two runs have
  a sphere minimum. In both the auxiliary transverse area keeps falling.
  The bound below strengthens this finite observation.
* **P2.** In all five negative cases the algebraic Hessian reaches its
  primary margin while the density factor still exceeds 0.55. At the
  last margin the slow matter speed is about 0.0107 and gravitational
  propagation exceeds 1.62 times physical light speed. Superluminality
  and loss of real speeds are distinct.
* **P3.** Both principal gravity speeds fall below 0.5 in all five
  positive cases before the primary stop.
* **P4.** Both 96 positive runs exhibit the predicted split between
  the physical radius and the auxiliary area.

The Einstein controls reach a five-volume reduction of $10^8$ with
both metrics identical. No integration crosses a degenerate metric.
The stops are finite safety margins, not measured singularities.

## After the registered stops

The [review of #469](https://github.com/davidmdrpi/geometrodynamics/pull/469#pullrequestreview-6585508718)
carried the logarithms of the two pressure factors as independent
variables. This avoids subtracting nearly equal numbers to recover
$1-e p_i$. The [additional tests](../tests/test_palatini_controls.py)
reproduce the second turn on both 96 inputs using this method.
The figure and registered archive still end at their original margins.

| $e$ | First minimum | Next maximum | Increase from minimum |
|---|---:|---:|---:|
| 1e−4 | 0.466945 | 0.56903 | 21.9% |
| 1e−6 | 0.316194 | 0.3944 | 24.7% |

These are fractions of the entry radius. Beyond those maxima the
sphere shrinks while the plane expands. The review's deeper runs
point to a singular metric response in finite physical time at a
nonzero radius in all five positive cases. The observed ratio of
pressure factors approaches about 2.67. This is a numerical inference,
not a proof of divergence. Both factors can still be positive while
their derivative map becomes singular.

The kinetic terms dominate at entry. In the flat stiff limit the
auxiliary shear scales as inverse auxiliary volume. This explains
why the slower contracting direction turns first, and why P2–P4
mostly test the stiff limit. At much smaller pressure margins the
initially tiny sphere flux can compete with the margin itself.
These couplings act at the late entry scale, far below the original
neck scale. The runs cannot decide an order-one correction there.

## Why the auxiliary contraction matters

Here is a **conditional analytic bound**, derived after the runs.
Use auxiliary proper time in units of $L$. Write $A,B$ for the
auxiliary plane and sphere log rates, $S=-2A-3B$, and $R_q$ for the
auxiliary sphere radius. In the regular positive branch the metric
deformation eigenvalues $\Omega_i$ below are positive. The mixed
Ricci eigenvalues $r_i=(1-1/\Omega_i)/e$ are strictly below $1/e$
when $e>0$. The trace of the spatial equations and the time equation
independently give

$$
\begin{aligned}
S' &= S^2 + 6L^2/R_q^2-2r_a-3r_R > S^2-5/e,\\
S' &= 2A^2+3B^2-r_0 > 2A^2+3B^2-1/e.
\end{aligned}
$$

Thus if $k=S_0\sqrt e>\sqrt 5$ the remaining regular auxiliary
proper time in these units is at most
$\sqrt{e/5}\,\operatorname{arctanh}(\sqrt5/k)$. Either the regular
branch ends earlier, or $S$ must diverge by this time. The positive
sectional squares of the flat two-plane and round sphere give
$L^4K_q\ge4(S/5)^4$. This rules out an indefinitely regular
homogeneous continuation in this branch. It does not locate the
endpoint in physical time.

### How far can a gravitational signal travel?

For $\eta=-\log(V_q/V_{q,0})$ and $p=-A/S$, combine two thirds
of the first inequality with one third of the second. Since $S$
increases and $B/S=(2p-1)/3$,

$$
\frac{d\log(Sa_q)}{d\eta}=\frac{S'}{S^2}-p
> \frac{10}{9}\left(p-\frac{13}{20}\right)^2+
\underbrace{\frac{37}{120}-\frac{11}{3k^2}}_{c}.
$$

When $c>0$, integrate $dx/d\eta=L/(Sa_q)$ to bound **all remaining**
radial gravitational propagation while the homogeneous solution is
regular, even if the plane shrinks. The result is
$\Delta x_q\le L/(c S_0 a_{q,0})$. A subscript 0 here means the
slice where the estimate is applied. The code keeps the original
entry coordinate normalization $a_{\rm entry}=N_0$.

| Core 96 sphere turn | $k$ | Remaining $q$ time bound | Remaining $q$ distance bound | $q$ distance measured | Physical light distance measured |
|---|---:|---:|---:|---:|---:|
| 1e−4 | 4.56032 | 0.002400 | 4.13e−22 | 6.54e−23 | 9.35e−22 |
| 1e−6 | 4.56038 | 0.000240 | 7.27e−23 | 1.15e−23 | 1.65e−22 |

Measured distances run from the turn to the last margin. The bounds
use numerical input rounded outward in the table. They are not
interval certificates of that input. All five positive cases satisfy
$k>23$ at the primary stop. Adding propagation from entry through
that stop to the remaining bound gives less than $8\times10^{-20}$
in every case. The nearest old cut was 0.05. This comparison only
sets a scale. The bound applies inside the homogeneous model and
only to waves following the auxiliary cone. It does not bound the
future range of physical light or rule out an earlier exterior signal.

## Six-dimensional field equations

Use torsion-free Palatini variation with symmetric Ricci and minimal
matter coupling to $g$. Set $\lambda=1$ and count the vacuum energy
in $T$ once. The connection is Levi-Civita for $q$. In units absorbing
the Einstein coupling into the stress,

$$
q=g+\epsilon\,\mathrm{Ric}(q),\qquad
\sqrt{-q}\,q^{-1}=\sqrt{-g}\,(g^{-1}-\epsilon T^{\mu\nu}).
$$

For background, see the [higher-dimensional equations](https://arxiv.org/abs/1810.08780),
[scalar mapping](https://arxiv.org/abs/1810.04239) and an earlier
[cosmological tensor warning](https://arxiv.org/abs/1204.1691).
The present anisotropic matter calculation and range bound are derived here.

Use density and principal pressures in units $L^{-2}$, including all
the [projected matter terms](core_screen.md#what-was-evolved). With
$D=(1+e\rho,1-e p_a,1-e p_R)$,

$$
C=(D_0 D_a^2 D_R^3)^{1/4},\qquad
\Omega_i=C/D_i,\qquad q=g\Omega,\qquad
r_i=\frac{C-D_i}{e C}.
$$

The fourth root follows from $\sqrt{\det\Omega}\,\Omega^{-1}=D$
in six dimensions. Use log1p and expm1 for the small difference
and the analytic trace-reversal limit at zero. With physical
proper time $t$ in entry units, $dt_q/dt=\sqrt{\Omega_0}$ and
$a_q=a\sqrt{\Omega_a}$, $R_q=R\sqrt{\Omega_R}$. The speeds
relative to physical light are $c_{g,i}^2=D_i/D_0$. In particular
$1-c_{g,i}^2=e(\rho+p_i)/D_0$. For a radial null direction
normalized in the auxiliary orthonormal frame,
$L^2\mathrm{Ric}(q)_{kk}=r_a-r_0=(\rho+p_a)/C$. Thus ordinary
null stress still focuses the auxiliary metric even when the
physical metric defocuses.

Solve the positive scalar rate near the Einstein root at fixed
physical log rates using

$$
A^2+6AB+3(B^2+L^2/R_q^2)=(-r_0+2r_a+3r_R)/2.
$$

The spatial equations are $A'=r_a+SA$ and
$B'=r_R+SB-2L^2/R_q^2$. To recover the physical rates, differentiate
the two spatial log scale relations. In physical time the matter
equations make $d\log D_i/dt$ affine in the two physical rates,
so the update is a two by two solve. Evolve the auxiliary rates
and physical matter together. The auxiliary clock obeys
$d\eta/dt=S\sqrt{\Omega_0}$. For each metric with log rates $h,j$
and proper accelerations $u,v$ divided by the corresponding radii,

$$
L^4K=4[h^4+6h^2j^2+3(j^2+L^2/R^2)^2+2u^2+3v^2].
$$

The physical accelerations use a complex directional derivative
of the rate solve along the full physical flow.

## Matter propagation with the metric response included

A scalar moving on a prescribed metric misses a principal coupling.
At fixed $q$, eliminate $g$ algebraically **after** varying the matter
derivatives. Work in a local physical orthonormal frame with radial
coordinate $x$, transverse $y$ and sphere log perturbation $r$.
The base line element is $-n^2dt^2+X^2(dx+s\,dt)^2+Y^2dy^2$.
Use $z=(\log n,\log X,\log Y,r,s)$. Let $v,w$ denote time and
radial derivatives of the angle, scalar, dual displacement and
transverse Maxwell potential, canonically normalized at the point.
Their background values are
$(\sqrt F\chi_t,\sqrt\kappa\phi_t,\sqrt\kappa E,0)$
and $(0,0,0,\mathcal B)$ in the conventions of #468.

The local density up to terms independent of these variations is

$$
\begin{aligned}
\mathcal L={}&nXY e^{3r}\left[
\tfrac12\sum_i f_i\left(\frac{(v_i-sw_i)^2}{n^2}-
\frac{w_i^2}{X^2}\right)-U-3\sigma e^{-2r}-P e^{-6r}-1/e\right]\\
&+\frac{D_0(n^2-X^2s^2)+D_a(X^2+Y^2)+3D_R e^{2r}}{2e},
\qquad f=(1,1,e^{-6r},Y^{-2}).
\end{aligned}
$$

Here exponentials use Euler's number. $U$ includes vacuum and scalar
mass, $3\sigma$ is angular sigma energy and $P$ includes the sphere
flux and displacement potential. The last line enforces the algebraic
metric equation. Write $M=e\mathcal L_{zz}$, $J=\mathcal L_{z,(v,w)}$
and eliminate $\delta z$ by the Schur complement,

$$
\begin{pmatrix}K_m & I_m\\ I_m^T & -G_m\end{pmatrix}
=\operatorname{diag}(I,-I)-e J^T M^{-1}J.
$$

Require positive $K_m,G_m$ and solve
$\det[c^2 K_m-c(I_m+I_m^T)-G_m]=0$. The primary metric safety
test uses the smallest singular value of $M$ in the specified log
and shift variables and the smallest $D_i$. The numerical condition
threshold depends on that normalization. The separate determinant
of the homogeneous rate solve is monitored too. This tests the
radial symmetry sector. It does not certify the complete angular,
gauge or inhomogeneous initial-value problem.

For a single stiff scalar $u=e\rho$, $D=(1+u,1-u,1-u)$.
Direct substitution gives its kinetic and gradient factors

$$
K_m=\frac{1+3u^2/2}{1+2u-u^2/2},\qquad
G_m=\frac{1-u}{1+u}.
$$

The response has a pole at $u=2-\sqrt6$, where the density factor
is still $3-\sqrt6\simeq0.55051$. That explains the location of
the negative-coupling warning. The coupled runs stop short of the
pole. For positive coupling the stiff-limit gravitational speed
tends to zero as $u$ tends to one.

## Numerical checks and reproduction

Use DOP853 with relative tolerances $2\times10^{-9}$ and
$2\times10^{-11}$, absolute tolerance $10^{-33}$ and maximum
log-volume steps 0.06 and 0.025. Record the primary event and
two closer approaches at 0.001 and 0.0001 using dense output.
All positive cases first hit the sphere pressure margin. At the
last margin the 128 runs instead hit the Hessian threshold and
physical curvature is growing rapidly. No smooth continuation
through that threshold is assumed.

Across both resolutions the largest sampled fractional Hamiltonian
residual is below $3.0\times10^{-10}$. Relative changes of stopped
and turning radii are below $1.1\times10^{-10}$. Check the 96
sphere turn at $e=10^{-4}$ independently with RK45 in physical
proper time. The tests compare the Hessian to numerical second
variation, verify conservation and the GR limit and check the
completed square in the range proof. The first GR comparison also
exposed the expected constraint term when we deliberately moved
off the Hamiltonian surface. The two formulations agree on it.
Sampling and refinement do not exclude missed intermediate events.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -m experiments.palatini.score
python -m experiments.palatini.plot
python -m pytest -q tests/test_palatini.py
root=$(mktemp -d)
python -m experiments.palatini.run "$root"
python -m experiments.palatini.score --root "$root" --out "$root/results.json"
```
