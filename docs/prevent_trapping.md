# Preventing the first trapped orbit

**Moving the same scalar velocity distribution from the equator to
the poles changed the outcome in seven of nine matched pairs.** The
equatorial launch trapped. Its polar partner stayed clear past the
first arrival of polar light at the equator. This is a finite-time
numerical test of round orbits in a new six-dimensional matter model.

There is a separate **short-time existence argument** for one such
pair at sufficiently small positive initial expansion. On the polar
side it excludes even tilted, nonsymmetric compact future-trapped
surfaces. It does not give the time reached by the simulations.

The construction changes the matter coupling and fixes the internal
sphere. It uses neither a sign reversal of null convergence nor a change
of topology. The original two vortex launches remain open.

[Registration](prevent_trapping_protocol.md) · [Solver](../geometrodynamics/bulk/closed_pulse.py)
· [Archive](../experiments/prevent_trapping/results.json)
· [Tests](../tests/test_prevent_trapping.py)

![Same initial kinetic density distribution. The equatorial placement crosses zero at 0.1831, while the polar placement keeps expanding.](../experiments/prevent_trapping/placement.svg)

## 1. Where to intervene, including a moving internal sphere

Write the auxiliary line element and orbit area as

$$
q=N^2(-dt^2+dx^2)+W^2d\theta^2+R^2 d\Omega_3^2,\qquad A=WR^3.
$$

Use future normals $(\partial_t\pm\partial_x)/N$. The expansions are
$(A_t\pm A_x)/(NA)$. At a reflection equator the two coincide.
Use auxiliary proper time there and set
$a=\dot W/W$, $r=\dot R/R$, $\Theta=a+3r$.
Let $p_x=G(q)^x{}_x$ in Einstein units. It is an **effective auxiliary**
pressure. The radial Einstein tensor, evaluated where the first spatial
derivatives vanish, gives an exact identity

$$
\boxed{\dot\Theta=-p_x-3/R^2-a^2-3ar-6r^2.}
$$

Indeed $G^x{}_x=-\ddot W/W-3\ddot R/R-3ar-3r^2-3/R^2$.
The rate cost is $(a+3r/2)^2+15r^2/4$. At zero expansion,
crossing strictly toward expansion requires
$-p_x>3/R^2+6r^2$ for a positive first derivative. More generally
integrate the entire right side from launch. A strictly positive
initial margin can survive a short interval of adverse pressure.

The same identity works on the translational plane cores. The
[entry check](../experiments/prevent_trapping/parent.py) reconstructs
$p_x$ from the auxiliary Ricci eigenvalues and checks the derivative
against the old solver. In entry units, the two Einstein and five positive
Born–Infeld projections give $\Theta$ from −1.315 to −1.108,
$p_x$ from 0.857 to 0.986 and $\dot\Theta$ from −2.069 to −1.630
(rounded out). They start too late. Those planes are local models,
not compact trapped surfaces of a reconstructed closed universe.

For the full closed space set
$U=\mathrm{Ric}^\theta{}_\theta+3\mathrm{Ric}^{S}{}_{S}-6/R^2$
(one sphere eigenvalue in the second term). The warped product
equations give $A_{tt}-A_{xx}=N^2 A U$. If $U\ge0$ and
$A_t+A_x>0$ initially on the northern half, strict equatorial expansion
suffices everywhere. Follow $A_t+A_x$ backwards along $dx/dt=-1$
to launch or the equator. Its forward derivative is $N^2 A U$.
Reflect for the south. A positive orbit area in the interior and smooth
axes are assumed. With $U<0$ one must retain the signed integral.
This argument compares different rays. The [null focusing identity](auxiliary_focusing.md)
continues to hold along each ray.

## 2. An exact comparison sector with real scalar characteristics

Here is the price of a solvable example. In units with external
de Sitter radius one, take $\epsilon=0.05$, $b=1-2\epsilon$,
$c=1-4\epsilon$, $D=(bc)^{3/2}$, $B=(b+c)/(2D)$.
Write $h=g+\epsilon\,d\phi\otimes d\phi$ and use a closed magnetic
three-form $F$. With $|m|=-\det m$ for Lorentzian metrics the
**total** Lagrangian density is

$$
\frac{\sqrt{|g+\epsilon\,\mathrm{Ric}_{\rm sym}(\Gamma)|}
      -B\sqrt{|h|}}{\epsilon}
-\sqrt{|h|}\frac{F_{abc}F^{abc}_{h}}{12}.
$$

Equivalently add $(\sqrt{|g|}-B\sqrt{|h|})/\epsilon$
and the form term to the usual unit-parameter Born–Infeld gravity
density. The scalar enters the form metric too. This engineered
coupling, its vacuum term and the absence of plane flux are assumptions.

Let $q=q_3\oplus q_S$ with $q_S=\tfrac12 d\Omega_3^2$ and
$h=bq_3\oplus cq_S$. Take $F=Q\,\mathrm{vol}_{S^3,\rm unit}$,
$\rho_F=Q^2/[2(c/2)^3]=(b-c)/(2\epsilon D)$.
The connection equation gives the auxiliary Levi-Civita connection
in projective gauge. Metric variation at fixed field gives

$$
\sqrt{|q|}q^{-1}=\sqrt{|h|}(B I-\epsilon T_F)h^{-1},
\qquad T_F=\rho_F\,\mathrm{diag}(-I_3,I_3).
$$

It holds because $D(B\pm\epsilon\rho_F)=b,c$ respectively.
The form and its $h$ dual are closed. Varying the scalar through
$h$ therefore gives the current density
$-\sqrt{|q|}q^{-1}d\phi$. The remaining equation
$q=g+\epsilon\,\mathrm{Ric}(q)$ gives exactly

$$
\mathrm{Ric}(q_3)=2q_3+d\phi\otimes d\phi,\qquad
\Box_{q_3}\phi=0,\qquad \mathrm{Ric}(q_S)=4q_S.
$$

Thus $U=2$, and the scalar has the ordinary auxiliary wave cone.
This sector has the same dynamics in the Einstein limit. No special
Born–Infeld high-curvature effect is needed.

For $X=|d\phi|^2_{q_3}$ (signed), require $b-\epsilon X>0$.
Then $g=h-\epsilon\,d\phi\otimes d\phi$ is regular, and every
$q$-causal vector is $g$-causal since $0<c<b$. On a $g$-null
vector $v$, the physical stress obeys

$$
\epsilon\sqrt{|g|}T_g(v,v)=\sqrt{|q|}
\left[(b-c)g_S(v,v)+\epsilon(b-\epsilon X)(v\phi)^2\right]\ge0 .
$$

This follows by expanding $-gq^{-1}g$ using the metric equation.
Here $g_S=cq_S$. Algebraic substitution and the wave equation suffice
in this invariant sector. They do not establish hyperbolicity of all
independent form and metric perturbations. The tests differentiate the
unreduced density in arbitrary metric and scalar-gradient directions.

## 3. Matched launches

Use proper meridian length $\ell$ at launch. Define $z$ by
$z_\ell=-W/L$, with north pole 1, equator 0 and south pole −1.
$4\pi L$ is the external area. The initial two expansion rates on
the external sphere are $H$ and the internal rates vanish.
Set $\phi=0$ and $\dot\phi=u=m\pm d\cos(\pi z)$.
The momentum constraint vanishes. The Hamiltonian constraint is

$$
-W_{\ell\ell}/W=1-H^2+u^2/2,\quad
I_H(z)=\int_0^z(1-H^2+u^2/2)\,dz,\quad
z_{\ell\ell}=-I_H(z),\quad L^{-1}=1-H^2+m^2/2+d^2/4 .
$$

Integrate from $z=1,z_\ell=0$ and set $W=-L z_\ell$.
Then $W_\ell(0)=1$ at the north pole and $W_\ell=0$ at the equator.
Rescale the meridian to $x\in[0,\pi]$, giving constant initial $N$.
Both signs have the same distribution under normalized area, since
$z\mapsto1-z$ exchanges them in a hemisphere. Charge divided by
$4\pi$ is $Lm$, initial kinetic energy divided by $4\pi$ is
$L(m^2+d^2/2)/2$. Spatial geometry is solved separately. This is
a redistribution in a constrained initial state, not a dynamical
feedback rule that transports energy on demand.

## 4. A short interval with no compact future-trapped surface

This argument came after the runs. Fix $(m,d)=(0.8,0.95)$ and vary
$H$ near zero. There is a common short forward interval such that
for all sufficiently small **positive** $H$ the plus data develop a
trapped equator inside it while the minus data admit no smooth closed
future-trapped spacelike four-surface wholly inside it.

First consider $H=0$. For the plus sign, at the equator
$\dot\Theta=1-u(0)^2/2=-17/32$. Thus the equator is strictly
future trapped immediately afterwards. For positive $H$ the first
local zero in auxiliary proper time is $32H/17+O(H^2)$.

For the polar sign choose a time foliation with initial lapse
$f=1-3z^2/10+z^4/20$, zero shift, and positive expansion convention
$K=\mathcal L_n\gamma/2$. Use the same lapse in transported
coordinates for short time, independent of the internal sphere.
On the initially totally geodesic slice the external part of
$\partial_T K$ is
$\mathrm{Hess}_\gamma f+f(1-u^2/2)\gamma$ by the spatial Ricci
equation. The internal and mixed blocks vanish for all time.
Write $I=I_0$, $J=z_\ell^2=2\int_z^1 I(y)\,dy$, $k=1-u^2/2$.
The two external eigenvalues are

$$
E_\theta=fk-f_z I,\qquad E_\ell=E_\theta+f_{zz}J .
$$

The [rational enclosure](../experiments/prevent_trapping/barrier.py)
gives $E_\theta>0.1423$, $E_\ell>0.0821$ on the whole hemisphere.
It divides $[0,1]$ into 256 equal cells, encloses cosine at each
midpoint by its degree-16 polynomial with the Taylor remainder,
pi error and a Lipschitz allowance for the half-cell. It bounds the
integrals by summing lower and upper cell values, using increasing
$I$, decreasing $J$, decreasing $f$, increasing $-f_z$ and
$f_{zz}\le0$. Reflection covers the other hemisphere. All operations
in this check use rational endpoints.

The data in smooth polar charts are analytic, including at the axes
by the odd expansion of $W$ in proper distance and even expansion
of $z$. Local existence and continuous dependence here need only
the analytic Cauchy problem. With prescribed analytic positive lapse
and zero shift the spatial Ricci and scalar equations solve for the
second time derivatives. Apply Cauchy–Kowalevski with $H$ as an
additional parameter in local charts, use uniqueness on overlaps and
compactness of the slice. The constraints propagate by the contracted
Bianchi identity and scalar equation. The physical map is regular
at launch and remains so locally. Consequently the external block
starts at $H\gamma$ and increases for some uniform short time.
The strict trapping on the other launch persists at a fixed small
positive time by continuity.

At the **minimum** of $T$ on a hypothetical compact future-trapped
surface its tangent four-plane lies in a spatial slice. It must trace
at least one positive external direction because the internal factor
has dimension three. The trace of the spacetime Hessian of $T$ there
is $-\mathrm{tr}_{4}K/f<0$. The mean curvature vector (trace of
the normal second fundamental form) is past timelike for two negative
future expansions, so its contribution to the surface Laplacian of
$T$ is also negative. This contradicts the minimum. No symmetry
of the candidate surface was used.

This proves a local separation for the family. It supplies neither
a lower bound on the interval nor a guarantee that $H=0.06$ is
inside that neighborhood. The obstruction to trapping is the existence
of an expanding foliation, independent of which coordinates the
solver uses. A change of coordinates cannot remove a trapped surface.

## 5. Registered finite-time results

Set $H=0.06$. With $s=\log N$ the solver integrates

$$
W_{tt}-W_{xx}=2N^2W,\quad
s_{tt}-s_{xx}=N^2+(\phi_x^2-\phi_t^2)/2,\quad
(W\phi_t)_t=(W\phi_x)_x .
$$

Evolve $\log(W/\sin x)$ at both regular ends of the half domain,
with fourth-order centered differences, even reflections and RK4.
At the equator the independent transport check is

$$
\partial_t(W_t/N^2)=W\left[1-\frac{\phi_t^2/2+s_t W_t/W}{N^2}\right].
$$

The larger expansion $D_+=(W_t+|W_x|)/(NW)$ must become negative
to trap an orbit. The table gives first zero times when the run
then reached $D_+<-0.005$. Clear requires a minimum above $0.005$
through $t=1.65$. The single unresolved row stays in the table.

| Mean | Amplitude | Equatorial peak | Polar peaks |
|---:|---:|---:|---:|
| 0.80 | 0.65 | clear | clear |
| 0.80 | 0.95 | 0.183119 | clear |
| 0.80 | 1.20 | 0.084170 | clear |
| 1.05 | 0.65 | unresolved | clear |
| 1.05 | 0.95 | 0.086244 | clear |
| 1.05 | 1.20 | 0.057637 | clear |
| 1.25 | 0.65 | 0.110764 | clear |
| 1.25 | 0.95 | 0.063542 | clear |
| 1.25 | 1.20 | 0.046562 | clear |

All three grids agree in each classification. All polar minima
are 0.06 including launch. The unresolved equatorial case crosses
zero near 0.25829 but reaches only −0.001157 before recovering.
The weak equatorial control stays above 0.0576. The instrument
stops at the first sampled negative threshold crossing in the
seven decisive cases. No later endpoint for those launches is inferred.

Across 128, 256 and 512 intervals the Hamiltonian, sine-weighted
momentum and smooth-axis defects decrease. On the finest grids
their maxima are below $2.7\,10^{-7}$, $1.5\,10^{-8}$ and
$1.8\,10^{-9}$. Absolute charge error is below $6.7\,10^{-6}$
(trapezoidal integration, divided by $4\pi$), equatorial transport
error below $8\,10^{-10}$. Finest two first-zero times differ by
less than $1.5\,10^{-5}$ and positive minima by less than
$1.1\,10^{-6}$. The sampled map margin $1-\epsilon X/b$ exceeds
0.902 and the extra spatial check $1-\epsilon\phi_x^2/(bN^2)$
exceeds 0.887. The homogeneous control uses
$W^2/\sin^2 x=1/2+(L-1/2)\cosh(2\tau)+HL\sinh(2\tau)$ in proper time.

### Exploratory extension to other surfaces

For the second polar case the raw angular principal expansion
reaches −0.112 near a pole. After exploring tilted slices, use
$T=t(1+\cos^2 x/4)$ with $v=-T_x/T_t$. Its future unit normal
is proportional to $(1,v)$. Divide the following expressions by
$N\sqrt{1-v^2}$ to get its two external principal expansions,

$$
s_t+v s_x+\frac{v_x+v v_t}{1-v^2},\qquad
(W_t+v W_x)/W .
$$

Both sampled minima exceed 0.0596 at all three resolutions and
$|v|<0.369$. The [tilt check](../experiments/prevent_trapping/tilt.py)
also follows transport through $x=\pi/4$. The cap charge drops by
0.36160 in the integral of $W\phi_t$ and the flux balance error
falls from $6.4\,10^{-8}$ or less to $2.4\,10^{-10}$ or less.
The signed outward energy current $-W\phi_t\phi_x$ ranges from
−0.0567 to 0.2536. The polar wave does propagate. A continuum
enclosure of these slice inequalities would extend the minimum
argument through the full numerical interval. Sampling alone does
not prove that extension.

## What the review continuation changed

The [independent review](https://github.com/davidmdrpi/geometrodynamics/pull/471#pullrequestreview-6586468539)
reproduced the nine classifications. Its exploratory continuations
followed all eight equatorial zero crossings, including the unresolved
case, to large lapse. **All eight expanded again** with expansion
approaching one. The separation concerns the first trapped orbit.
It does not show that placement prevented collapse. In a closed
geometry the focused rays can reach a regular axis.

The same review perturbed the internal radius. The homogeneous
log-radius mass squared is about −1.36 at this coupling. The fixed
sphere is an unstable equilibrium. In the review a one percent
increase of its initial radius removed the crossing in the illustrated
pair. The [review controls](../tests/test_prevent_trapping_controls.py)
check the mass, an independent spectral evolution and re-expansion
of two cases, among other checks.

Finally, all seven decisive zeros precede polar light arrival by a
wide margin. The two placements already differ in local scalar pressure
at launch, and their constraint geometries differ. The data do not
isolate a rescue by transport. That requires identical initial data
in a neighborhood of the endangered orbit and a pressure comparison
after their domains of dependence diverge.

## Reproduction and next test

Run from the repository root.

~~~sh
python -m experiments.prevent_trapping.barrier
python -m experiments.prevent_trapping.parent
python -m experiments.prevent_trapping.run /tmp/placements.json
python -m experiments.prevent_trapping.score
python -m experiments.prevent_trapping.tilt
python -m experiments.prevent_trapping.plot
python -m pytest -q tests/test_prevent_trapping.py
~~~

The scorer reads the committed archive. The next test should move
upstream of the projected entries, let $R$ evolve and restore the
original plane field. Measure $p_x$, the integrated equatorial margin
and both signed characteristic integrals on the closed launch.
A failure of $U\ge0$ requires checking the interior even when the
equator is safe. No result here supplies global singularity avoidance,
a long-lived throat or an Alice identification.
