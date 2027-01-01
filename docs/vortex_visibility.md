# Can the equator see arbitrarily high curvature at the tip?

**No for the twelve constructed closed examples.** The observer on
the equator encounters divergent curvature locally before a signal
from either axis on or after the construction slice can get there.
This includes the slower exteriors, even though the initial contraction
rate there can be hundreds of millions of times smaller than at the tip.

**For the two original packet launches, the computed arrivals still
show an expanding tip.** The equatorial orbit area falls by a factor
of 100 in the new evolution. The signal then arriving was emitted at
about $11.88b$ on the way out. The future of that receiver beyond
the resolved interval remains open.

There is also an exterior-independent restriction. If an outgoing
radial ray from a sufficiently late [analytic tip](vortex_tip.md)
arrives at a fixed exterior orbit in the same regular radial strip,
the orbit area at first arrival must tend to zero as the emission
curvature tends to infinity. This excludes a receiver whose orbit
area stays bounded below, even without the homogeneous exterior.

[Registration](vortex_visibility_protocol.md) ·
[Exterior solver](../geometrodynamics/bulk/vortex_receiver.py) ·
[Run and scoring](../experiments/vortex_visibility/run.py) ·
[Results](../experiments/vortex_visibility/results.json) ·
[Rational bounds](../geometrodynamics/bulk/vortex_visibility.py) ·
[Tests](../tests/test_vortex_visibility.py)

## 1. What arrived in the original launches?

Use the original round, reflection-symmetric negative-velocity
launches with $J/b^3=0.01$. The [review of #465](https://github.com/davidmdrpi/geometrodynamics/pull/465#pullrequestreview-6580449522)
estimated another 0.095 in coordinate time from the end of #434
to zero equatorial area, by linear extrapolation. Both predictions
here were informed by that estimate. We restarted earlier, at
the [inward 6b handoff](vortex_focus.md), and solved the coupled
field equations in a separate equatorial patch.

In the metric $N^2(-dt^2+dx^2)+W^2d\theta^2+R^2d\Omega_3^2$ write
$A=WR^3$ for orbit area up to the constant angular factor. For a
receiver at fixed equatorial $x=L$ and a matching angular position
on the axis, the earliest light is radial. On the original cover

$$
L=\int_0^{\ell_{\rm eq}}\frac{d\ell}{N_{\rm static}(\ell)}
 =1.748465966,\quad
t_e=t_{\rm rec}-L,\quad d\tau_{\rm rec}=N_{\rm rec}\,dt_{\rm rec},
\quad \frac{\omega_{\rm rec}}{\omega_e}=\frac{N_e}{N_{\rm rec}}.
$$

The static lapse converts the mesh label to the fixed conformal
coordinate. Both frequencies use the evolving lapse because
$N^2 k^t$ is constant on the radial ray. The two symmetry-related
paths have equal length. Retarded quantities use linear interpolation
in the [archived #434 histories](../experiments/closure_ledger/runs/20261226_vortex_opening_probe).
$T_{\rm beat}=19.996775176$ is the initial exchange time. The
receiver clocks below start at handoff. $K_e$ is the curvature at
emission, not the curvature experienced by the receiver.

| Phase | Remaining $A/A_0$ | Elapsed $t$ | Elapsed $\tau_{\rm rec}$ | $t_e/T_{\rm beat}$ | $R_e/b$ | $b^4K_e$ | Frequency ratio |
|---|---:|---:|---:|---:|---:|---:|---:|
| 0 | 1 | 0 | 0 | 1.83761 | 11.403 | 87.97 | 11.063 |
| 0 | 0.01 | 0.110458 | 0.00116465 | 1.84314 | 11.882 | 119.79 | 2.233 |
| π/2 | 1 | 0 | 0 | 1.81627 | 11.397 | 88.17 | 11.060 |
| π/2 | 0.01 | 0.110535 | 0.00116507 | 1.82180 | 11.876 | 120.15 | 2.233 |

Both predictions pass. At all monitored steps both equatorial
expansions are negative. At the two fine endpoints the equatorial
sphere is still about $1.64b$. The circle has grown slightly.
The sampled emission speeds exceed 5.41 and the maximum sampled
$b^4K_e$ is below 121 in each retarded interval. This includes the
endpoints, all registered area crossings and the five intervening
#434 samples per run. Individual emission times within the same
sampling interval share the same interpolant.

The new fine endpoints are about 0.09269 and 0.09382 after the last
#434 outputs. **They are not estimates of the last possible arrival.**
It would take about another 1.16 conformal units even to receive
light from the [turnaround](vortex_opening.md) of the tip. The
observed blueshift decreases despite the rise in emission curvature.

### How the equator was evolved

Use the existing whole-space solver up to handoff. Thereafter the
new solver uses the absolute fields $s=\log N,w=\log W,r=\log R$,
$\chi-\pi/2$, the deviation of the Maxwell potential from its static
value, the signed vortex amplitude, scalar and dual flux. It includes
the background derivatives of the potential. The two odd fields
are the angle deviation and the Maxwell deviation. Reflect the rest
evenly about the equator. Only the receiver patch is advanced.

Let $u$ be distance from the equator in the static proper mesh
divided by the patch width. Put $t=t_0+\eta f(x)$,
$f=(1-u^2)_+^4$ and $l=\eta f_x$. For $Y(\eta,x)=y(t,x)$ and
$V(\eta,x)=y_t(t,x)$, the original equation $y_{tt}=y_{xx}+S$
becomes

$$
Y_\eta=fV,\quad y_x=Y_x-lV,\qquad
(1-l^2)y_{tt}=Y_{xx}-2lV_x-\eta f_{xx}V+S,\quad V_\eta=f y_{tt}.
$$

Here subscripts on $Y,V$ denote differentiation along the new
slices. Reconstruct $y_{tx}=V_x-l y_{tt}$ and
$y_{xx}=Y_{xx}-2lV_x-\eta f_{xx}V+l^2 y_{tt}$ for the constraints.
The largest sampled $|l|$ is below 0.439. The outer edge is frozen
at handoff, at optical distance above 0.480 or 0.560. It is outside
the continuum past cone of every reported event. Varying the width
checks sensitivity to the finite stencil.

Use centered eleven-point differences in the mesh label, classical
RK4, a maximum step of one eighth of the mesh spacing and an
additional cap on the predicted log area change. Retry the final
step to locate each target. Integrate lapse by the trapezoid rule.

| Run | Parent nodes, 0 / π/2 | Patch cells | Width | Log cap | Largest normalized constraint |
|---|---|---:|---:|---:|---:|
| Base | 80 / 112 | 120 | 0.48 | 0.006 | 4.80e−6 |
| Fine | 96 / 128 | 240 | 0.48 | 0.003 | 1.06e−8 |
| Wider | 96 / 128 | 280 | 0.56 | 0.003 | 2.20e−9 |

The constraints use the registered three central nodes and denominator
$b^{-2}+s_t^2+w_t^2+3r_t^2$. Over all events the maximum change in
absolute arrival time is 0.000087. The largest relative changes in
emission radius, frequency ratio and emission curvature are below
0.0036%, 0.031% and 0.031%. These are numerical comparisons. The
proper clock starts at slightly different handoff times across grids.
They do not enclose the continuum solution or the interpolation error.

A preliminary run with the 96-node parent on the 120-cell patch
continued past the registered endpoint. Its normalized residual
exceeded 0.0001 by $A/A_0=0.00256$. We draw no conclusion from
the later part. The endpoint was registered before that run.

## 2. How small must the receiving orbit be?

Here take any round development with the late analytic bounds of
[#444](vortex_continuation.md). Use the same regular conformal strip
from the axis to a fixed receiver at positive $x$, with no intervening
axis. Write $d=t_*-t_e$ for remaining conformal time at emission,
$T$ for the shrinking clock of #444, and
$F_0=N(t,0)R(t,0)^3/T(t)$, constant by elementary flatness and
the clock definition. For all sufficiently late emissions, any
direct arrival must satisfy

$$
\boxed{A_{\rm rec}<0.28\,F_0\,d^2.}
$$

**Step 1. Obtain a negative outgoing expansion before leaving the
known solution.** Evaluate the radial ray at $x=3d/4$, $t=t_*-d/4$.
Over the whole segment $T_t=-D$, $1.05\le D\le1.48$ and
$T(t_*)=0$. At the evaluation point

$$
1.05d/4\le T\le1.48d/4,\qquad
y=\frac{x^2}{0.001T}\le\frac{9d}{4(0.001)1.05}<3\cdot10^{-16}
$$

for $d\le10^{-19}$. The bound on $y$ holds earlier too. For closed
data, take emission late enough that the past cone at the original
matching slice stays inside the unchanged core. This is possible
because the remaining time at matching is strictly less than the
core radius and the furthest characteristic here has
$t+x=t_*+d/2$.

By #444 write $A=x F_0 T e^h$. With $z=y/(1-y)$ the coefficient
bounds give $|h|\le0.0004z$, $|T h_t|\le0.00022z$ at fixed $x$
and $|x h_x|\le0.0008z$. Thus

$$
T(\partial_t+\partial_x)\log A
\le -1.05+1.48/3+(0.00022+0.0008\cdot1.48/3)z<-0.55 .
$$

Also $A/(F_0d^2)\le(3\cdot1.48/16)/(1-0.0004z)<0.28$.
The ray has already passed the [first marginal orbit](vortex_tip.md).

**Step 2. Propagate the area bound without assuming a lapse.**
Let a dot denote the derivative along the affinely parametrized
outward ray $k=N^{-2}(\partial_t+\partial_x)$. With $w=\log W$
and $r=\log R$ the radial null equation is

$$
\frac{d^2\log A}{d\lambda^2}
 =-\dot w^2-3\dot r^2-R_{kk}
 \le -\frac14\left(\frac{d\log A}{d\lambda}\right)^2.
$$

This follows directly from the two warped factors since the base
Ricci tensor contracts to zero. In this model

$$
R_{kk}=F\dot\chi^2+W^{-2}\dot A_\theta^2+\dot g^2+
\kappa(\dot\phi^2+R^{-6}\dot\Pi^2/m^2)\ge0.
$$

Here $F$ is the sigma kinetic coefficient and $g$ the vortex
amplitude. The tests check the identity including both constraint
residuals in the independent equations. Hence $A^{1/4}$ is concave
in affine parameter and stays decreasing while the orbit is
regular. Either the radial segment ends or its receiver satisfies
the displayed bound. No estimate on the lapse beyond the disk is
needed.

The [axis curvature law](vortex_tip.md) and the relation between
proper and conformal time give $d^2=O(K_e^{-(1-q)/2})$ for the
two late entries. In particular a fixed receiver with $A\ge A_{\min}>0$
at the arrivals cannot see unbounded emission curvature from that tip.
Every causal path has $|dx/dt|\le1$. In a regular Cauchy development
on this strip the outgoing radial characteristic is the earliest
arrival on the receiving orbit. A later relay cannot circumvent a
bound that excludes first contact with the whole persistent orbit.
For this conclusion the area floor must hold at **first** contact,
not just at a later reading. This concerns the specified axis,
not all possible sources of high curvature.

A shrinking receiver could meet the necessary area condition. The
concavity estimate alone does not convert an affine interval into
a conformal distance. That is where the exterior matters.

## 3. The equatorial lifetime in the constructed spaces

We can decide the shrinking-receiver case in all twelve closed
examples from [#445](vortex_closed.md) and
[the slower construction](vortex_enclosure.md). They have a
homogeneous region $1\le x\le3$ across the equator at 2 on the
cover. Here the coordinates differ from the original packet runs.
Its half width is one. In this belt at the initial slice,

$$
N=W=N_0,\quad R=1,\quad \chi=\pi/2,\quad A_\theta=\Phi,
\quad (s_t,w_t,r_t)=-\frac1{4S}(1,1,1).
$$

The vortex, scalar and electric displacement have constant values
$g_0,\phi_0,\Pi_0$. Only the scalar has nonzero matter velocity,
fixed by the Hamiltonian. The local gauge for the potential can be
chosen across the belt. Its field strength vanishes there. The
constant angle and potential persist by their equations. At the
tip entry write $D_0=-v_{w,0}-3v_{r,0}$ in the original scaled
velocities. Then $S=T_0/D_0$ in the fast extension and
$S=\sqrt{T_0/512}/D_0$ in the slow one. Direct rational checks on
the twelve inputs give

$$
S\le0.00015,\quad SN_0\le1.3\cdot10^{-6},\quad
|g_0|\le1/4,\quad|\phi_0|\le7,\quad|\Pi_0|\le1/2 .
$$

### Homogeneous equations

Write $s=\log N,w=\log W,r=\log R$ and use the time variable
$\xi$ defined by $dt/d\xi=B=S A/A(0)$. Primes here use this
clock. It removes the common term in the velocity equations. Set

$$
Z=(BN)^2,\quad J=\Pi-h_c\phi,\quad P=\Pi'/(mR^3),\quad
U=\Lambda+\alpha(g^2-v^2)^2,\quad H=4Q^2/R^6 .
$$

With $\mu$ the scalar mass squared and $m$ the vector mass, the
equations on the homogeneous patch are

$$
\begin{aligned}
s''&=Z[(U-H)/2+\kappa(\mu\phi^2/4-J^2/(2R^6))]+3\kappa P^2/4,\\
w''&=s''+Zg^2/W^2,\\
r''&=Z[(U+H)/2+(F-2)/R^2+\kappa(\mu\phi^2/4+J^2/(2R^6))]-\kappa P^2/4,\\
g''&=-Zg[1/W^2+4\alpha(g^2-v^2)],\\
\phi''&=-Z(\mu\phi-h_cJ/R^6),\\
P'&=3r'P-mZJ/R^3,\qquad \Pi'=mR^3P .
\end{aligned}
$$

For example, the lapse equation follows by substituting

$$
s'(w'+3r')+3r'(w'+r') =
Z[U+H/2+(3F/2-3)/R^2+g^2/(2W^2)
+\kappa(\mu\phi^2+J^2/R^6)/2]
+(g'^2+\kappa(\phi'^2+P^2))/2
$$

in the homogeneous base equation. This is the Hamiltonian constraint.
The left side is initially $10/16$. The momentum constraint is
identically satisfied. We estimate the constrained solution of the
original equations, for which the constraints propagate. At any
finite $\xi$ the change of clock is regular if the fields are bounded.

### Closing the rate bounds

Use $\kappa=3/16$, $0<F<3$, $|\Lambda|<1$, $4Q^2\le0.00029$,
$|h_c|\le0.024$, $0<m\le3$, $0\le\mu\le3$, $v^2\le0.00005$ and
$0\le\alpha\le3\cdot10^6$, covering the
[parameters](../experiments/vortex_enclosure/run.py). Up to a first
exit assume

$$
-0.26\le s',w',r'\le-0.24,\quad |g'|\le0.01,\quad
|\phi'|\le5,\quad |\Pi|\le1,\quad |P|\le10^{-8}e^{-\xi/2}.
$$

Initially the metric rates are $-1/4$, $g'=P=0$ and
$\phi'^2<7$ by the constraint. Write $z=(SN_0)^2$, $a=1+\xi$.
Then $|g|\le a/4$, $|\phi|\le7a$, $|J|\le2a$. Crucially

$$
Z/R^6=S^2(NW/N_0)^2\le z e^{-0.96\xi},\qquad
Z/W^2\le S^2 e^{-1.92\xi}.
$$

The first bound also controls $Z/R^j$ for $0\le j\le6$ since
$R\le1$. Thus the shrinking sphere does not produce an unbounded
flux source in this clock. As $3r'\le-0.72$, the integrating factor
for $P$ gives

$$
e^{\xi/2}|P|\le 6z\int_0^\infty(1+u)e^{-0.46u}\,du
 < 7\cdot10^{-11}.
$$

The bootstrap bound on $P$ alone gives $|\Pi-\Pi_0|\le6\cdot10^{-8}$.
For completeness put $c=1/16+0.00005$. Each remaining absolute
acceleration is bounded by $a^4 e^{-0.96\xi}$ times the respective
coefficient below. The metric row bounds all three equations.

| Rate | Coefficient | Bound on change |
|---|---|---:|
| Metric | $z[1+3\cdot10^6c^2+0.00029+\kappa(4+147)+10]+S^2/16+\kappa10^{-16}$ | $1.64\cdot10^{-6}$ |
| Vortex | $S^2/4+3\cdot10^6cz$ | $2.48\cdot10^{-5}$ |
| Scalar | $z(21+0.048)$ | $2.73\cdot10^{-9}$ |

The [calculator](../geometrodynamics/bulk/vortex_visibility.py)
integrates this common envelope by the binomial formula. The metric
coefficient also bounds the nonkinetic constraint terms initially.
All improvements are strict. On compact clock intervals the fields
and rates remain bounded and $N,W,R$ stay positive, so ordinary
local continuation excludes a finite endpoint in $\xi$.

### The causal comparison

Integrating $B$ and $BN$ bounds remaining conformal time by
$S/0.96$ and remaining proper time by $SN_0/1.20$. The latter
is below $1.09\cdot10^{-6}$ in every case. As $\xi\to\infty$,
$R\to0$. In a homogeneous metric all time-space mixed Hessians
vanish. The [curvature formula](vortex_opening.md) then gives
$K\ge12/R^4$. The equatorial observer really encounters a curvature
singularity. An asymptotic coordinate slowdown would not suffice
for this conclusion.

| Construction | Count | Upper bound on equatorial conformal lifetime |
|---|---:|---:|
| Original late extension | 2 | $8\cdot10^{-20}$ |
| Slower late extension | 2 | $1.1\cdot10^{-11}$ |
| Slower extension at $b/2$ | 8 | $0.000152$ |

Even the longest bound is below the unit distance to the **edge**
of the homogeneous belt. By local uniqueness and finite propagation,
the equator follows this homogeneous solution for its entire regular
future from the construction slice. No signal starting outside the
belt at or after that slice can get there. The same argument covers
every fixed observer in the belt farther from both edges than the
lifetime bound. It does not require a global slice through the
surface of divergent curvature, or any ordering of the two singular
times. The receiver sees arbitrarily large curvature of its own
region, a distinct statement from receiving light from the tip.

## 4. Scope and reproduction

The distinction between local curvature growth and reception was
motivated by [the vacuum collapse papers](vortex_tip.md#why-measure-both).
Here there is no asymptotic sky. We use a specific timelike receiver
and ordinary future causal propagation on the round closed cover.
No claim follows about an event horizon, nonspherical radiation,
changes of topology, or passage through a singularity. The homogeneous
belt is a choice in the closed extension. The [original launch
gap](vortex_trajectory.md) remains. The next unresolved calculation
is a lifetime bound on the inhomogeneous equatorial patch of the
original launch, including the spatial stress terms.

Replay the archived decisions, run the tests, then optionally
reconstruct all four parent solutions and six receiver evolutions
from the repository root.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -m experiments.vortex_visibility.run
python -m pytest -q tests/test_vortex_visibility.py tests/test_vortex_tip.py
python -m experiments.vortex_visibility.run --run --out /tmp/receiver.json
```

The tests check the rational inequalities and data, the two null
identities, the homogeneous lapse equation, the static background,
a manufactured time-dependent slice and corrupted archives. They
do not formalize the geometric argument. The archived emission
history and the new computation use the same parent model.

### Why the receiver matters

As the [review](https://github.com/davidmdrpi/geometrodynamics/pull/466#pullrequestreview-6580559084)
pointed out, the whole-space runs already resolve the reversal for
nearby observers. Take the penultimate sample of each #434 replay,
excluding the failing last row. Subtract the interpolated turnaround
time. Light has traveled 0.4985 to 0.4999, or 28.5–28.6% of the way
to the equator. At distance 0.20 the retarded tip is contracting.
At 1.00 it is expanding. These are causal comparisons. The amount
of energy passing either observer is a separate measurement.

The review also reports an independent shrinking-domain calculation
to much smaller areas and a change in the late equatorial rates.
The 1% cutoff here remains the endpoint of this registered experiment.
