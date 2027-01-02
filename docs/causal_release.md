# Can the wave leave before the equator traps?

**Yes, for two of four matched pairs of closed launches.** In each pair
the two spacetimes start with identical data on an open equatorial band.
At peak scalar velocity 1.70 the near case exports 98.5% of the band's
initial scalar energy by the time the late equator first traps. Every
round orbit in the near evolution stays clear through the test. At 1.78
the near launch traps later too. All observed trapped equators re-expand.

**There is a limit to this diagnostic.** In a separate narrow-band
family all round latitudes can stay clear while a compact surface
through the poles is future trapped. Section 5 gives a small-expansion
argument and a numerical example. This prevents a conclusion about
general trapping from round orbits alone.

[Registration](causal_release_protocol.md) · [Equations and solver](../geometrodynamics/bulk/causal_release.py)
· [Run and data](../experiments/causal_release/) · [Tests](../tests/test_causal_release.py)

![Same kinetic density near the equator. The two expansions separate after first contact. The late one crosses zero and returns.](../experiments/causal_release/release.svg)

## 1. Why match an open set?

In [the previous comparison](prevent_trapping.md) the two placements
differed at the equator from the outset. Its [review](https://github.com/davidmdrpi/geometrodynamics/pull/471#pullrequestreview-6586468539)
found later expansion, a negative squared mass for the fixed internal
radius and a local explanation of the first zeros. Here the comparison
holds the local pressure history fixed until a front arrives. We
compare equal proper times, since the coordinate clocks differ.

This is a new **Einstein** comparison with the internal magnetic
three-form, a dynamical external Maxwell two-form and a free sphere
radius. The scalar is canonical. There is no Born–Infeld correction
and the auxiliary and physical six-metrics coincide. We choose a
different vacuum and flux scale for a local potential minimum. The
model omits the vortex, wound field and detector. It does not evolve
either original BAM launch.

## 2. Reduction and pressure

Use Einstein units. Take the six-dimensional Lagrangian per metric
volume to be
$\mathcal R_6/2-\Lambda-(\nabla\phi)^2/2-F_2^2/4-H_3^2/12$ and write

$$
ds_6^2=e^{-6r}h+\tfrac14 e^{2r}d\Omega_3^2,\qquad
h=N^2(-dt^2+dx^2)+W^2 d\theta^2,\qquad s=\log N.
$$

Set $\Lambda=10$. The closed internal form is proportional to the
unit volume form with density 3 at $r=0$. The physical internal
radius is $e^r/2$. Integrating out the sphere gives the radion kinetic
term $-12(\nabla r)^2/2$. The external Maxwell term acquires a factor
$e^{6r}$ from two inverse metrics and the volume. Dualize on the
three-dimensional base via $F_2=\pm e^{-6r}*_h d\psi$ with orientation
chosen for positive initial flux. Its Bianchi identity conserves the
dual current. The dual scalar kinetic term follows by a Legendre
transform or by matching the stress tensor.

With $X=(\phi,\psi,r)$, field metric
$G=\mathrm{diag}(1,e^{-6r},12)$ and all derivatives in $h$, the
reduced action density divided by $\sqrt{-h}$ is

$$
\mathcal R_h/2-G_{ij}\partial X^i\cdot\partial X^j/2-V,\quad
V=e^{-6r}(10-12e^{-2r}+3e^{-6r}).
$$

Here $V(0)=1$, $V'(0)=0$ and $V''(0)/12=2$. This is only a
local minimum. Initially the Maxwell field pushes the radius away
from it. In the nominated near run $\max|r|=0.01272$, its largest
spatial range is 0.000894 and $\max|\psi_x/N|=0.02831$.
Both the radius and plane field respond.

Writing $D=\partial_t^2-\partial_x^2$ and
$L f=Df+(W_t f_t-W_x f_x)/W$, the equations are

$$
\begin{aligned}
D W &= 2N^2 V W, &
D s &= N^2 V+(|X_x|_G^2-|X_t|_G^2)/2,\\
L\phi&=0, &
L\psi&=6(r_t\psi_t-r_x\psi_x),\\
12Lr&=-N^2 V'-3e^{-6r}(\psi_t^2-\psi_x^2).
\end{aligned}
$$

The factors of $r$ cancel from the orbit area, proportional to $W/8$.
With six-dimensional unit-normal normalization the expansions are
$e^{3r}(W_t\pm W_x)/(NW)$. At the equator they coincide. Along
that line put $d\tau=Ndt$ and $Y=W_t/(NW)$. The constraint gives

$$
dY/d\tau=V-|\partial_\tau X|_G^2/2-Y^2 .
$$

This provides a separate pressure integral for the directly evolved
$Y$. A positive $V$ and positive equatorial expansion protect the
other round orbits here. On the northern half, $W_t+W_x$ increases
along $dx/dt=-1$ by the first equation. Its past endpoint lies either
on the initial slice or at the equator. Reflect for the south.

## 3. Initial geometry and matching

Start with $r=\partial_\tau r=\phi=\psi=0$, external expansion
$H=0.06$ in both external directions, normal velocities
$\partial_\tau\psi=b=0.35$ and $\partial_\tau\phi=u(z)$. Here the
normal proper derivative at launch is $N^{-1}\partial_t$. In proper
meridian length $\ell$ from the north pole, use normalized area
$z_\ell=-W/L$, from $z=1$ to $z=0$ at the equator. The momentum
constraint vanishes. Set

$$
K(z)=1-H^2+(u^2+b^2)/2,\qquad L^{-1}=\int_0^1 K(z)\,dz .
$$

The Hamiltonian constraint is $W_{\ell\ell}=-KW$, with $W=0$ and
$W_\ell=1$ at the pole. Consequently
$W_\ell=\int_0^z K(y)dy$ and

$$
W_{\rm eq}^2=2L\int_0^1(1-z)K(z)\,dz .
$$

The latter identity matters. Matching energies alone need not match
the local geometry. From 0.04 to 0.96 on each hemisphere, place four
equal cells. Cell A has $u=P$. Cell B drops from $P$ to $0.1P$
over its first quarter by the beta(6,6) cumulative polynomial, stays
low over half the cell and rises symmetrically. Outside the cells
$u=P$. The near sequence is BAAB and the late sequence ABBA,
starting at the equator. Their distributions and first moments of
$u^2$ coincide by symmetry. Thus the areas $4\pi L$, scalar charges
and energies, plane fluxes and equatorial radii coincide. The same
constraint ODE with identical equatorial data gives identical
geometries in the whole central band, in proper distance coordinates.
The exterior geometries differ as required by the constraints.

The code uses constant initial lapse on each meridian to normalize
its coordinate length to $\pi$. In these coordinates a radial ray
has unit speed. The first possible contact times are the respective
coordinate distances from the equator to the first cell B. Use
$\tau$ for comparing histories, including all the energy figures below.

## 4. Registered comparison and independent checks

The entries are minima of the larger of the two expansions over
all sampled interior latitudes and times. The last columns give
conformal times in **each launch's own chart**. The cutoff 1.65
is beyond first polar arrival at $\pi/2$.

| Peak | Near minimum | Late minimum | Near trapped interval | Late trapped interval |
|---:|---:|---:|---:|---:|
| 1.54 | +0.04994 | +0.01125 | none | none |
| 1.62 | +0.04476 | −0.01524 | none | 0.22887–0.32345 |
| 1.70 | +0.03139 | −0.04226 | none | 0.16924–0.36562 |
| 1.78 | −0.03878 | −0.06970 | 0.71099–0.92311 | 0.13445–0.41046 |

The first late zeros precede late contact at about 0.271. For
$P=1.70$, the near contact occurs at $\tau=0.0284023$, the late
zero at $\tau=0.1217160$. Pre-contact expansion discrepancies on the
finest grid are below $6\,10^{-11}$. An independent homogeneous ODE
with conserved scalar momentum and plane flux reproduces that zero
before the late front arrives. The integrated scalar kinetic costs
to this zero are 0.06754 near and 0.17419 late. Their difference
0.10665 accounts for almost the full $Y$ difference of 0.10632.

**Energy check.** Use a fixed coordinate tube whose edge at launch
is $z=0.04$. Per unit angle on the north half of the band,
$E=W(\phi_t^2+\phi_x^2)/(2N)$ is the scalar energy density in $dx$,
$J=W\phi_t\phi_x/N$ is the flux toward the north pole. The scalar
equation gives

$$
\partial_t E=\partial_x J+
\frac{W_t}{2N}(\phi_x^2-\phi_t^2)+s_xJ-s_tE .
$$

Integrate from the edge to the equator. The edge current enters with
a minus sign and the remaining three terms give metric work. These
are frame-dependent energies of a specified tube. The scalar shift
charge is conserved separately. The extra eighth-order replay gives

| At the late first zero | Initial | Net export | Work | Remaining |
|---|---:|---:|---:|---:|
| Near | 0.02907647 | 0.02864476 | −0.00014603 | 0.00028568 |
| Late | 0.02907647 | about 0 | −0.00020978 | 0.02886669 |

The low-pressure region sends a signal inward while scalar energy
flows out. The initial arrangement is prescribed. No feedback rule
or self-selection of a successful arrangement has been shown.

**Numerical limits.** Use even cosine collocation, the regular
cotangent limit at the pole, and RK4 with step at most 0.375 times
the mesh spacing at 384, 768 and 1536 intervals. The three classifications
agree for every run. Finest two minima differ by less than 0.000006
and first zeros by less than 0.000002. Finest charge and flux errors
per $4\pi$ are below 0.000003, regular-axis errors below 0.000001
and pressure errors below 0.0000002. The Hamiltonian residual can be
large near the pole. For example its maximum for the 1.70 near case
falls from 3.01 to 0.45 to 0.0304, and the sine-weighted momentum
defect falls to 0.0000982.

For this reason the [extra replay](../experiments/causal_release/audit.py)
uses the DOP853 eighth-order formula at the same finest spacing
and step for all three pairs with a crossing. It shares the spatial
operator. Hamiltonian maxima fall below 0.000053, the band energy
balance residual stays below 0.000001, and the minima and crossings
agree with the registered runs within 0.000002. This is convergence
evidence, without a continuum error bound.

## 5. A counterexample to using round orbits alone

This extension is exploratory. The **background** still has rotational
symmetry. The following candidate trapped surface breaks it.
Take a full meridian through both poles, times the internal sphere,
with a time graph $t=f(x)$ on a quadrant, reflected smoothly at the
equator and poles. Put $v=f'$ with $|v|<1$. The azimuthal normal
contributes zero by reflection across the meridian. Both future
expansions equal

$$
\boxed{\theta_{\rm mer}=\frac{e^{3r-s}}{\sqrt{1-v^2}}
\left(s_t+v s_x+\frac{v'}{1-v^2}\right)_{t=f(x)} .}
$$

Indeed the meridian line element contributes $e^{-3r}$ and the
sphere volume $e^{3r}$, so the area functional reduces to the
spacelike curve length in $N^2(-dt^2+dx^2)$. The factor $e^{3r}$
in the expansion comes from normalizing the six-dimensional normal.
The formula extends through the poles by even reflection. This
construction explains why testing every latitude can still miss a
compact trapped surface.

### Short-time separation in a scaled family

Keep $P=1.70$, $b=0.35$, and shrink the entire four-cell pattern,
including its central band, by $H/0.06$ as $H\downarrow0$.
Outside it set $u=P$. Write $u=P F(z/H)$ with the appropriate
near or late profile $F$. Define

$$
K_*=1+(P^2+b^2)/2=2.50625,\quad
d=K_*-2=0.50625,\quad
T=N_0t/H,\quad X=N_0(\pi/2-x)/H ,
$$

where $N_0$ is each chart's initial constant lapse. The following
argument concerns $0\le T\le2.8$, not a fixed conformal duration.

**Leading solution.** The initial formula for $W$ gives
$L\to1/K_*$, $W_{\rm eq}\to1/\sqrt{K_*}$ and
$z/H\to\sqrt{K_*}X$ on bounded $X$. Locally write
$\phi=H\Phi$, $\psi=H\Psi$, and divide
$\log(W/W_{\rm eq}(0))$, $s-\log N_0$ and $r$ by $H^2$.
Their scaled initial values and derivatives are bounded on fixed
characteristic diamonds. For example $W_\ell=O(H)$ there. In the
scaled system the field equations for $\Phi,\Psi$ are free waves
plus $H^2$ times smooth functions of the rescaled variables and
first derivatives. The three geometric wave equations have bounded
sources in the limit, forced by the leading fields. There is no
inverse power of $H$ left. At zero parameter this triangular system
has bounded solutions on any of the fixed diamonds used here.

For clarity, integrate each rescaled wave equation along both
characteristics for its two first derivatives. On a bounded
neighborhood of that limiting solution the sources have a common
Lipschitz bound. The sup norm of the difference in fields and first
derivatives up to time $T$ is bounded by the initial difference
plus $O(H^2)$ and a constant times its time integral. Gronwall
and continuation keep it in that neighborhood for sufficiently small
$H$. Differentiating once gives uniform second derivative bounds
in scaled variables. The joined profiles are $C^5$. Choose the
initial diamond width to cover the whole scaled pattern plus twice
the target duration. Outside its region of influence the polar caps
are exactly homogeneous by finite propagation. Their initial curvature
is constant and their regular homogeneous evolutions overlap the
diamonds. Thus the estimates do not require uniform unscaled high
derivative bounds at the cell edges or a singular chart at an axis.

The free wave formula at $X=0$ gives $\Phi_T=P F(\sqrt{K_*}T)$
and $\Psi_T=b$ to leading order. Since $d\tau/H=(1+O(H^2))dT$,
the pressure identity yields, uniformly,

$$
Y/H=1+\int_0^T
\left[1-\tfrac12 b^2-\tfrac12 P^2 F(\sqrt{K_*}u)^2\right]du+o(1).
$$

* Late relief starts at scaled area coordinate $4.5$, beyond
  $2.8\sqrt{K_*}$. Thus $Y/H\to1-dT$, strictly negative at 2.8.
* The near low plateau covers scaled coordinates $13/8$ to $85/24$.
  Before it, the slope is at least $-d$, giving a lower bound
  above 0.47 for the limiting value. On the plateau the slope
  is $1-b^2/2-0.01P^2/2>0.92$. Even allowing slope $-d$
  thereafter through 2.8 leaves a positive margin. By the
  characteristic argument in section 2, **all near round orbits
  stay clear** for sufficiently small positive $H$.

**A different surface traps in that same near slab.** Take the time
$t_0=2.6H/N_0$. Outside an $O(H)$ equatorial strip the solution
is homogeneous with
$s_t(t_0,x)=N_0H(1-2.6d)+o(H)$, by the homogeneous rate equation.
Inside the strip $s_t=O(H)$, $s_x=O(H)$ and $s_{tt}=O(1)$ by
the scaling above. Let $m$ be the coordinate mean of $s_t(t_0,x)$
over the quadrant. Thus $m=N_0H(1-2.6d)+o(H)<0$.

Solve $g''=m-s_t(t_0,x)$ with Neumann ends and mean zero.
The nonconstant part has integral absolute size $O(H^2)$ since
the exterior value is constant and the exceptional strip has width
$O(H)$. Hence $g,g'=O(H^2)$ and $g''=O(H)$. The graph $f=t_0+g$
lies strictly inside the slab and is spacelike. The bracket in
the boxed formula is $m+O(H^2)$ uniformly, strictly negative.
Both future expansions are therefore negative on a compact
$S^1\times S^3$. This is compatible with the earlier short-time
exclusion in #471, which used a different family and foliation.

### Numerical check of the graph

The [search](../experiments/causal_release/meridian.py) iterates the
Neumann solve on the displaced graph and evaluates the actual
expansions using time interpolation. A separate fourth-order stencil
differentiates the resulting graph again. At $H=0.006$ in the near
slab the [results](../experiments/causal_release/meridians.json) are

| Intervals | Least larger latitude expansion | Largest meridian expansion | Local stencil maximum |
|---:|---:|---:|---:|
| 3072 | +0.004127 | −0.001411 | −0.001343 |
| 6144 | +0.004120 | −0.001464 | −0.001458 |

These are signs in a separate scaled experiment. They do not use the
registered 0.005 decision margin. The analytic argument gives no
explicit upper bound on the sufficiently small $H$. For the unscaled
near runs at 1.62, 1.70 and 1.78 this limited meridian search found
no negative maximum. That negative search result proves no exclusion.

## Reproduce

Run from the repository root. The scoring command reads the committed
files. The commands below write fresh numerical runs under /tmp.
The plot and meridian modules regenerate their own repository outputs.

~~~sh
export OPENBLAS_NUM_THREADS=1
for p in 1.54 1.62 1.70 1.78; do
  python -m experiments.causal_release.run "$p" "/tmp/p$p.json"
done
for p in 1.62 1.70 1.78; do
  python -m experiments.causal_release.audit "$p" "/tmp/a$p.json"
done
python -m experiments.causal_release.score
python -m experiments.causal_release.meridian
python -m experiments.causal_release.plot
python -m pytest -q tests/test_causal_release.py
~~~

The next test is to construct a time foliation with positive trace of
extrinsic curvature on **every spatial four-plane** throughout the
unscaled successful slab, or exhibit a trapped surface there. Only a
positive bound with control between numerical samples would upgrade
the exclusion. Neither outcome alone would settle geodesic completeness
in a closed universe.
