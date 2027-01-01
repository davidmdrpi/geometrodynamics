# Can a Gauss–Bonnet core bounce while its waves remain causal?

**The ten runs identify failing waves in nearly stiff cores.** Each homogeneous core was
still contracting when a gravitational wave speed reached zero. Which
wave failed depended on the core. In one case a disturbance traveling
around the sphere failed while every radial squared speed was positive.

There is a separate local obstruction, also for nonuniform round
solutions. With positive Gauss–Bonnet coupling, **radial null
defocusing requires a gravitational cone wider than the metric cone**
under the kinetic and hyperbolicity assumptions below. A wider cone
and imaginary wave speeds are different failures. Here the causal
requirement is propagation at most as fast as metric light.

The [second experiment](#what-drives-the-outward-sigma-current) stays
in Einstein gravity. About 91% of the outward sigma current survives
a matched continuation of the pre-turn log rates inside 0.05,
blended out by 0.10. The fraction depends on the region chosen.

[Registration](core_screen_protocol.md) · [Gravity model](../geometrodynamics/bulk/lovelock_core.py)
· [Measurements and archives](../experiments/core_screen/) ·
[Independent tensor checks](../tests/test_lovelock_core.py) · [Replay tests](../tests/test_core_screen.py)

![Two gravitational squared speeds approaching zero and fractions of sigma flow retained by two controls](../experiments/core_screen/screen.svg)

## A local identity for radial light

Use the round metric of [#466](vortex_visibility.md), a Lorentzian
base with a circle of radius $W$ and a unit three-sphere scaled by $R$.
Take $G+\alpha H=T$ with the standard Gauss–Bonnet tensor, absorbing
the gravitational constant in $T$. Choose an orthonormal frame with
indices 0,1 on the base, 2 on the circle, 3,4,5 on the sphere.
Let $k$ be either radial metric-null vector. Write

$$
d=R_{k2k2}=-\nabla^2_{kk}W/W,\qquad
e=R_{k3k3}=-\nabla^2_{kk}R/R,\qquad R_{kk}=d+3e.
$$

On a regular orbit, the radial circle–sphere shear $h_{23}$ and
sphere shear $h_{34}$ are transverse physical modes. Normalize
their principal polynomials $P_V,P_T$ to $-\omega^2+|\xi|^2$ in
Einstein gravity. Evaluated on the **metric** null covector they give

$$
P_V(k^\flat)=-8\alpha e,\quad
P_T(k^\flat)=-4\alpha(d+e),\quad
\boxed{P_V(k^\flat)+P_T(k^\flat)=-4\alpha R_{kk}}.
$$

To derive this, vary one off-diagonal transverse $h_{ij}$. In the
antisymmetric Lovelock contraction the two polarization indices
and the differentiation index cannot recur in the remaining curvature.
For a pure time or pure radial derivative in a diagonal curvature
frame, its Einstein coefficient is multiplied by one plus $4\alpha$
times the sum of the three sectional curvatures on the complementary
three indices. The factor four counts the two placements of the
varied curvature and the two pair assignments relative to the
Einstein term. More explicitly, with remaining fiber indices $l,m$
and $D_{ab}=R_{albl}+R_{ambm}$ for base indices $a,b$, this reads

$$
P^{ab}=(1+4\alpha[R_{lmlm}+D^c{}_c])g^{ab}-4\alpha D^{ab}.
$$

Here the time index in a sectional curvature is raised. The formula
follows for any base frame by evaluating on timelike
covectors in their rest frames, then extending the quadratic form.
Thus mixed Hessians need not vanish. Insert $l,m=4,5$ or $2,5$.
Minimal matter supplies no second metric derivatives here.
As a separate verification the tests vary the full Riemann tensor
in the Einstein and Lanczos contractions with both signs of $k$,
arbitrary mixed Hessians and independent fiber curvatures.

On the Einstein kinetic branch, with real speeds inside or on the
metric cone, each polynomial is nonpositive at both metric-null
covectors. Hence $\alpha>0$ implies $R_{kk}\ge0$. The Raychaudhuri
argument for $WR^3$ then still applies while the hypotheses hold.
It excludes a smooth change of negative affine expansion into positive
expansion on that congruence. It does **not** equate a caustic with a
curvature singularity, exclude every timelike sphere minimum, or
transfer the numerical constant 0.28 to different initial data.

For negative coupling there is a weak-curvature obstruction too.
Let $Z=R_{3434}$ and $M=R_{2323}$. The null component of the same
antisymmetric contraction gives

$$
T_{kk}=A d+3B e=A(d+e)+(3B-A)e,\quad
A=1+12\alpha Z,\qquad B=1+4\alpha(2M+Z).
$$

The complementary indices for $d$ give three sphere pairs, those
for each $e$ give two mixed pairs and one sphere pair. For $\alpha<0$,
subluminality implies $d+e\le0$ and $e\le0$. Wherever $A>0$ and
$3B-A=2+24\alpha M>0$, these are incompatible with **strictly**
positive $T_{kk}$. This includes weak curvature with nonzero radial
null stress. No universal high-curvature sign claim follows for
negative coupling. The identities concern this warped product and
constant coupling. They do not settle other actions.

For context see [Reall, Tanahashi and Way](https://doi.org/10.1088/0264-9381/31/20/205005)
on Lovelock characteristics and [Maeda and Nozawa](https://arxiv.org/abs/0803.1704)
on branch restrictions for symmetric static throats. The static
maximally symmetric orbit assumptions in the latter paper differ
from the circle times sphere used here.

## A stronger restriction for either sign

The [review of #468](https://github.com/davidmdrpi/geometrodynamics/pull/468#pullrequestreview-6585260451)
identified a condition that applies even where curvature is strong.
At a nondegenerate homogeneous sphere minimum $j=0$, $V>0$, so
$M=Y=0$, $e=-V<0$ and $3B-A=2$. For positive coupling $P_V>0$.
For negative coupling, $T_{kk}\ge0$ and $A>0$ imply $d+e>0$
and hence $P_T>0$. With positive kinetic coefficients and real
speeds this places a gravitational characteristic outside metric light.
Requiring both waves inside metric light already excludes such a turn.

The same calculation holds at a regular axis stationary in both
directions with nonnegative spatial and time Hessians of $R$ and
strictly positive sum. In orthonormal base components the mixed
Hessian vanishes by symmetry, $M=-R_{;11}/R\le0$ by elementary
flatness and $e=-(R_{;00}+R_{;11})/R<0$. For negative coupling
$3B-A\ge2$. This covers a static neck with strictly positive spatial
second derivative. A wider cone alone does not imply loss of
hyperbolicity.

In the two inputs more than 99.89% of the density is kinetic.
In the flat stiff limit $j=0$ gives $Y=Z=0$, $p_a=p_R=\rho=X$,
$U=-X$ and $V=0$ whenever the pressure solve is invertible.
Uniqueness makes this line invariant. Thus G1 is a weak discriminator
for these entries. The small nonzero flux and curvature prevent using
that limiting argument as an exact invariant of the full runs.
The [review controls](../tests/test_core_screen_controls.py) also
include a flux-driven sphere turn with positive coefficients and a
speed above light, and direct sigma evolutions on modified metrics.
The review's exploratory variation of the outer blend radius from
0.05 to 0.20 changed the retained fraction from about 97% to 72%.

## What was evolved

Project the two [analytic entries](vortex_continuation.md), identified
by their parent grids 96 and 128. **These are different physical inputs**,
not a convergence pair. Use proper time in units $L=N_0T_0$ and
$\beta=\alpha/L^2$. The local product metric has a flat two-plane
with scale $a$ and a three-sphere of radius $R$. Initialize $a=N_0$,
$R=R_0$ and the log rates $h,j$ with the two entry rates. Set the
vortex amplitude to zero, retaining its vacuum potential. Keep a uniform
magnetic two-form on the plane with initial orthonormal strength
$2A_0/N_0^2$ from the regular polar potential. It scales as $a^{-2}$.
Keep $\chi,\phi,\Pi$, the angle and displacement velocities, sphere
flux, mass terms and couplings. The archive stores $\Pi_t$, so its
initial dimensionless derivative is $T_0\Pi_t$. Solve the modified
Hamiltonian for positive $\phi'$. Homogeneity satisfies the momentum
constraint. Spatial derivatives of the original core and the global
identification are lost. No error estimate connects this truncation
to an inhomogeneous Lovelock solution.

With primes in dimensionless proper time, use sectional curvatures
in units $L^{-2}$,

$$
X=h^2,\quad Y=hj,\quad Z=j^2+L^2/R^2,\quad U=a''/a,\quad V=R''/R .
$$

Here $M=Y$ in the same units. Set
$A=1+12\beta Z$, $B=1+4\beta(2Y+Z)$, $C=1+4\beta(X+2Y)$.
For density and pressures in the same units, summing disjoint
sectional pairs gives

$$
\begin{aligned}
\rho &= X+6Y+3Z+12\beta(XZ+2Y^2+2YZ),\\
AU+3BV&=-p_a-3(Y+Z)-12\beta YZ,\\
2BU+2CV&=-p_R-X-4Y-Z-4\beta(XZ+2Y^2).
\end{aligned}
$$

Use the [matter equations](../geometrodynamics/bulk/lovelock_core.py)
in proper time with volume friction $2h+3j$. In particular the dual
velocity $E=\Pi'/(mR^3)$ obeys $E'=-2hE-mL^2(\Pi-h_c\phi)/R^3$.
The tests check $\rho'=-2h(\rho+p_a)-3j(\rho+p_R)$ and propagation
of the Hamiltonian off the constraint surface.

### Characteristics beyond the round evolution

Put $F=1+4\beta(2V+Z)$, $G=1+4\beta(U+V+Y)$,
$H=1+4\beta(2U+X)$ and $D=(3B^2-AC)/2$.
The squared speeds are gradient divided by kinetic coefficient.

| Direction | Polarization | Count | Kinetic | Gradient |
|---|---|---:|---:|---:|
| Radial | Mixed vector | 3 | B | F |
| Radial | Sphere tensor | 5 | C | G |
| Radial | Scalar | 1 | D | $(3BF-AG)/2$ |
| Sphere tangent | Plane tensor | 2 | A | F |
| Sphere tangent | Mixed | 4 | B | G |
| Sphere tangent | Sphere tensor | 2 | C | H |
| Sphere tangent | Scalar | 1 | CD | $(4BCG-C^2F-B^2H)/2$ |

For a diagonal transverse perturbation the kinetic quadratic form
is proportional to minus the sum of distinct pairs of diagonal
amplitudes times their corresponding shear coefficients. Use the
same rule for the gradient. For radial propagation impose the
constraint $A h_{22}+3B h_{33}=0$ on the scalar with equal sphere
components. For angular propagation impose $2B h_{11}+2C h_{44}=0$
with equal components in each remaining pair. Substitution and
positive rescaling on the Einstein branch give the table. Tests
independently build both 15 by 15 spatial principal matrices in
synchronous gauge, discard the six zero roots on nonsingular test
data and compare all nine remaining eigenvalues in each direction.
Oblique directions and strong hyperbolicity of a gauge formulation
remain unchecked. One failing direction suffices to reject a run.

A flat isotropic stiff-fluid check gives $\rho=10h^2(1+6z)$ and
$h'=-5h^2(1+6z)/(1+12z)$, $z=\beta h^2$. All squared speeds reduce to
$(1-16z-96z^2)/(1+12z)^2$. For positive coupling the numerator
vanishes at $(\sqrt{10}-2)/24$ while the universe still contracts.

## Stops and zeros

**G1 passes** for both signs and both entries. In the registered
radial calculation, 96 reached the scalar gradient floor for either
sign. On 128 the positive case reached the tensor gradient floor
and the negative case reached the trace elimination floor $A=0.01$.
The latter alone says nothing about loss of radial hyperbolicity.
Both Einstein controls reached the five-volume ratio of $10^{-8}$.
All negative-coupling runs exhibited speeds above metric light speed.

**Exploratory extension.** Restart from entry and locate the first
zero among both sets of coefficients. At 128 the angular failure
precedes even the registered radial safety stop. The later radial
numbers describe only the homogeneous ODE. In the table, strength
is $|\alpha|\sqrt{K}$ with $K$ the Kretschmann scalar. The ordering
in each pair is positive then negative coupling.

| Entry | $\lvert\beta\rvert$ | First zero for both signs | $R/R_0$ | Strength |
|---|---:|---|---|---|
| 96 | 1e−4 | Radial scalar gradient | 0.47188 / 0.49756 | 0.69423 / 1.80522 |
| 96 | 1e−6 | Radial scalar gradient | 0.31953 / 0.33694 | 0.69423 / 1.80517 |
| 128 | 1e−4 | Angular sphere tensor gradient | 0.38142 / 0.40023 | 0.70452 / 1.92310 |
| 128 | 1e−6 | Angular sphere tensor gradient | 0.22856 / 0.23984 | 0.70511 / 1.93057 |
| 128 | 2.084e−11 | Angular sphere tensor gradient | 0.06901 / 0.07242 | 0.70553 / 1.93516 |

The last row matches the dimensionful coupling of the second row.
The corresponding kinetic coefficients stay positive. Directional
derivatives of the vanishing gradients along the homogeneous solution
are negative (centered step $10^{-6}$ in minus log volume).
The radial null Ricci component $X-U+3(Y-V)$ is positive at every
sampled radial step and at the zeros. No solution is continued as
a physical wave evolution through that boundary.

Integrate in minus log volume by DOP853. For radial runs use maximum
steps 0.05 and 0.02, relative tolerances $10^{-9}$ and $10^{-11}$,
absolute tolerance $10^{-24}$. For zeros use 0.04 and 0.01. Relative
changes in stopped radius are below $2\times10^{-11}$ and sampled
Hamiltonian errors divided by density below $1.3\times10^{-10}$
(radial histories and zero endpoints). Events are numerical, without
interval enclosures. The samples do not rule out earlier missed zeros.

## What drives the outward sigma current?

Use the [original closed histories](turnaround.md) with no change
to their gravity law. Evolve a passive copy of the sigma field, with
the same value and velocity at the turn. In $t$ measured from that
turn, set $l=\log(WR^3)$ and $s=\log(N/R)$. Its equation is

$$
\chi_{tt}=\chi_{xx}+l_x\chi_x-l_t\chi_t-\tfrac32 e^{2s}\sin(2\chi).
$$

Inside 0.05 replace each log coefficient $f$ by
$f(0,x)+t f_t(0,x)$ or by $f(0,x)$. Blend the replacement to zero
weight at 0.10 by $1-35z^4+84z^5-70z^6+20z^7$ for
$z=(x-0.05)/0.05$. Include the spatial derivative of the blend.
At the axis remove $\log x$ before interpolating $l$.
Subtract the measured equation and evolve the difference with zero
initial data. Outside 0.10 the backgrounds are identical. A third
copy leaves every coefficient unchanged and returns zero.

Integrate $-F_\chi WR^3\chi_t\chi_x$ at each cut. Let
$\delta=\chi_{\rm actual}-\chi_{\rm control}$. The excess splits
into the current quadratic in $\delta$ and two cross terms between
the control and $\delta$. All percentages below divide by the
actual integrated sigma current in the same window.

| Phase | Tangent retained | Frozen retained | Tangent excess | Quadratic part of tangent excess, as % of actual |
|---|---:|---:|---:|---:|
| 0 | 90.667% | 65.514% | 9.333% | 0.239% |
| π/2 | 90.751% | 65.550% | 9.249% | 0.234% |

**S1 passes** at 0.20 for retarded times 0 to 0.25. About 97.5% of
the tangent excess is interference. In the shorter window from 0 to
0.05, the tangent excess as a percentage of actual falls with distance.

| Phase | 0.15 | 0.20 | 0.30 | 0.40 |
|---|---:|---:|---:|---:|
| 0 | 5.91% | 4.24% | 3.26% | 3.01% |
| π/2 | 5.88% | 4.22% | 3.24% | 2.99% |

Both excess and quadratic current are outward in every measured
window for both controls, beyond their observed refinement changes.
The intervention is extended over a region and externally prescribed.
It includes changes to the lapse and the contracting circle, and
leaves any indirect influence already in the exterior metric intact.
It measures sensitivity to local forcing. It cannot identify energy
emitted by a single event or demonstrate permanent escape.

Use centered fourth-order differences, the regular doubled second
derivative at the axis and RK4 with step one quarter the spacing.
At time 0.45 the outer edge at 0.75 lies beyond the continuum
support of the response, bounded by 0.55. Use 200, 400 and 800
cells per unit on each fine parent and 400 on each coarse parent.
The maximum pre-arrival excess before $t=x-0.12$ is below
$7\times10^{-7}$ of the peak sampled actual power in the measurement
window, below $2\times10^{-13}$ on the finest grids. The long-window
retained fraction changes by less than 0.000013 across refinements.

## Reproduce

From the repository root run the following. The last command uses
the regenerated #467 histories. The three JSON files checked in here
are the raw summaries used by the score.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -m experiments.core_screen.score
python -m experiments.core_screen.plot
python -m pytest -q tests/test_core_screen.py tests/test_lovelock_core.py
root=$(mktemp -d)
python -m experiments.core_screen.gravity "$root/gravity.json"
python -m experiments.core_screen.boundary "$root/boundary.json"
python -m experiments.turnaround.history "$root"
python -m experiments.core_screen.sigma "$root" "$root/sigma.json"
```
