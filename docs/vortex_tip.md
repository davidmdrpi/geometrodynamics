# Curvature and the first marginal orbit at a collapsing axis

For the two [analytic entry solutions](vortex_continuation.md) of the
round six-dimensional model, the Kretschmann scalar at the axis grows
as **a positive constant times remaining proper time to the power −4**.
The exponent agrees between the two entries. The constants provably
differ under the earlier continuation bounds.

An outgoing radial ray emitted sufficiently late crosses a marginally
outer trapped orbit about halfway through the remaining **conformal**
time, then crosses future trapped orbits. It is locally blueshifted
at that first crossing. These conclusions use only a shrinking region.
There is no inference that the signal reaches a distant observer.

[Exact interval calculation](../geometrodynamics/bulk/vortex_tip.py)
· [Tests](../tests/test_vortex_tip.py)
· [Initial data](../experiments/closure_ledger/runs/20261227_vortex_continuation_probe/probe.json)

## Why measure both?

[OpenAI's family 390](https://github.com/openai/math/blob/main/CONTENTS.md#family-390)
separates several questions often conflated in interpreting a collapse.
Paper I treats visibility and nonunique smooth extensions of a maximal
Cauchy development. II relates optical measurements to the endpoint
of null infinity. III considers focusing by vacuum waves, including
caustics. IV controls returns at fixed inflow in discretely self-similar
geometry. A circuit of a Maxwell packet in our model is not a
self-similarity echo.

Two comparisons are particularly useful here.

- The [curvature record in the formal statements](https://github.com/openai/math/blob/main/lean/ComparatorChallenges/StableNakedSingularities.lean)
  for the stable-attractor problem in V has a periodic, sign-changing
  leading profile in log remaining time. The exponent varies among
  basins. The [closed-slice result](https://github.com/openai/math/blob/main/lean/ComparatorChallenges/MultipleVacuumSingularities.lean)
  allows multiple causally unrelated late regions on a connected closed
  three-manifold. Global connectedness alone does not settle late
  communication.
- The [two thresholds in VI](https://github.com/openai/math/blob/main/lean/ComparatorChallenges/BlackHoleFormation.lean)
  distinguish black hole formation from concealment. Even at the
  second threshold, complete null infinity can receive light from
  arbitrarily high curvature. In our closed space the natural question
  concerns reception on specified timelike worldlines.

These are comparisons with the authors' [reported results](https://github.com/openai/math/blob/main/lean/docs/390.md).
The formal statements are challenges with separate solution modules,
including the [closed case](https://github.com/openai/math/blob/main/lean/OAI/MathematicalPhysics/VacuumCollapse/StableAttractors/MultipleVacuumSingularities.lean).
We did not recompile their proofs. None of the four-dimensional vacuum
theorems is used to establish a property of the six-dimensional matter
model below.

## 1. Two limiting rates

Use the [continuation notation](vortex_continuation.md). The metric is

$$
N^2(-dt^2+dx^2)+W^2 d\theta^2+R^2d\Omega_3^2,\qquad
s=\log N,\quad w=\log(W/x),\quad r=\log R.
$$

On the regular axis $s=w$. Put $a=-v_{w,0}$ and $b=-v_{r,0}$,
where the velocities use $d/d\xi=T\,d/dt$ on the axis. Here $b$
is a rate, unrelated to the initial radius unit. With $D=a+3b$ and
$H=2a+3b$ the axis equations give

$$
(\log T)'=-D,\quad (\log NT)'=-H,\quad
a'=P/2+e_a,\qquad b'=-P/2+e_b .
$$

The nonnegative wall $P$ is bounded by a quadratic polynomial in
$\xi$ times $\exp(-0.96\xi)$, and $|e_i|\le10^{-12}\exp(-\xi/4)$
by (1) of the continuation proof. Both rates tend exponentially
to positive limits. The constraint corrections in those data leave
both rates at entry unchanged. If $I$ bounds $\int P/2$ and
$\epsilon=4\cdot10^{-12}$, then

$$
a_\infty\in[a_0-\epsilon,a_0+I+\epsilon],\qquad
b_\infty\in[b_0-I-\epsilon,b_0+\epsilon].
$$

Write $d=t_*-t$ for remaining conformal time and $\delta$ for
remaining proper time along the axis at fixed sphere position.
This observer is geodesic by regularity and symmetry. Integrating
the two clocks (or using l'Hôpital's rule) gives

$$
d/T\to 1/D_\infty,\qquad \delta/(NT)\to 1/H_\infty .
$$

The two transverse scale factors have exponent $q=a_\infty/H_\infty$,
and the three sphere directions have $p=b_\infty/H_\infty$. Thus
$2q+3p=1$. Integrable convergence of the rates gives
$N(t,0)\sim c_N\delta^q$ and $R(t,0)\sim c_R\delta^p$ with positive
constants. The radial scale at the axis is the regular limit of $W/x$.

## 2. The full invariant

One quick exclusion uses just the [existing lower bound](vortex_opening.md).
For any regular round tip collapsing in finite proper time,

$$
\int_{\tau_0}^{\tau} K^{1/4}\,d\tau
\ \ge\ 12^{1/4}\left|\log\frac{R(\tau)}{R(\tau_0)}\right|.
$$

Consequently an upper bound $K=O(\delta^{-\nu})$ with $\nu<4$ is
impossible. No power-law fit or monotonicity of $R$ is required.

For the analytic entries one can compute the coefficient too.
The bounded first coefficients in $y=x^2/(0.001T)$ make the axis
second derivatives of $s,w,r$ in $x$ of order $1/T$. In regular
Cartesian coordinates on the transverse plane the spatial metric
therefore contributes $O(1/(N^2T))+O(1/R^2)$ to orthonormal spatial
curvatures. The first term includes the polar plane, since the
constant parts of $s,w$ coincide and the next terms are quadratic.
The normalized spatial lapse Hessian has the same first bound.
After multiplication by $\delta^2$ these contributions vanish as
$O(T)+O(\delta^{2-2p})$. Curvature components with one time index
vanish at the axis by transverse rotation by π and sphere reflection.

Take $(u_1,\ldots,u_5)=(q,q,p,p,p)$. The proper log rate of
scale factor $i$ is $-a/(NT)$ or
$-b/(NT)$. Its product with $\delta$ tends to $-u_i$ and its
proper derivative times $\delta^2$ tends to $-u_i$, using the
rate equations above. The time-space curvature planes thus contribute
squares of $u_i(1-u_i)$ and the spatial planes squares of $u_i u_j$
in the scaled limit. In the convention $K=R_{abcd}R^{abcd}$,

$$
\lim_{\delta\downarrow0}\delta^4 K
= C(q)=4\left[2q^2(1-q)^2+3p^2(1-p)^2+q^4+6q^2p^2+3p^4\right].
$$

Its derivative is $16(5q-1)(37q^2-22q+4)/27$. The quadratic is
positive, so the endpoints and the isotropic minimum at $1/5$
suffice to enclose $C$. This rules out a nonconstant leading
log-periodic factor on these two axes. The argument does not
classify off-axis geodesics or less symmetric solutions.

## 3. Outgoing light and a local trapping threshold

For the round orbit of area proportional to $WR^3$, take the future
null normals $N^{-1}(\partial_t\pm\partial_x)$. Put $z=x/T$. On any
bounded positive range of $z$, we have $y=O(T)$. The coefficient
bounds on positions and fixed-$x$ velocities give

$$
NT\,\theta_\pm=-D\pm 1/z+O(T).
$$

Indeed $T\partial_x(w+3r)=O(T)$ and
$T\partial_t(w+3r)=-D+O(T)$. The errors and their first $z$
derivatives are uniform by the convergent series. Only the
$1/z$ term is singular at zero. The outgoing expansion has one
nearby root $z=1/D+O(T)$ on this scale, the ingoing expansion
is negative, and both are negative just outside. The marginal
coordinate radius satisfies $x_m/d\to1$.

On an outgoing ray $x=t-t_e$ emitted on axis, set
$\lambda=(t-t_e)/(t_*-t_e)$. For fixed $0<\lambda<1$,
$x/d=\lambda/(1-\lambda)$. Thus for any small fixed positive
$\eta$ the first crossing is between $1/2-\eta$ and $1/2+\eta$
for sufficiently late emission. The expansion estimate is uniform
up to the earlier fraction, so it excludes an earlier root. The
ray stays inside the analytic disk over these segments since
$x^2/T=O(T)$. This proves the halfway limit without extending
the solution through the tip.

Along the radial null geodesic $N^2 k^t$ is constant, since the
two-dimensional metric is conformal to flat and the angular momenta
vanish. Local observers at rest in this gauge measure frequency
proportional to $1/N$. Now $N(t,0)\sim c\,d^{a_\infty/D_\infty}$
and $s(t,x)-s(t,0)=O(T)$ at crossing. The ratio measured at the
marginal orbit to that at emission tends to

$$
\frac{\omega_m}{\omega_e}\longrightarrow
2^{a_\infty/D_\infty}=2^{q/(1-q)}.
$$

The measuring frame here is the unit normal to the time slice at
each event. It is not the velocity of the marginal surface.

## 4. Outward intervals for the two constructed entries

| Entry | Sphere exponent p | Transverse exponent q | Limit of δ⁴K | Frequency ratio |
|---|---|---|---|---|
| From phase 0 | [0.1693054, 0.1693057] | [0.2460414, 0.2460420] | [0.57882082, 0.57882088] | [1.2538223, 1.2538230] |
| From phase π/2 | [0.221737, 0.223157] | [0.165265, 0.167395] | [0.577978, 0.578269] | [1.14709, 1.14954] |

Run `python -m pytest -q tests/test_vortex_tip.py tests/test_vortex_continuation.py`.
The tests replay the rational entry certificates, bound the exponential
by rational series and check the plane count and derivative. They
do not formalize the geometric proof.

These are corollaries for the specified analytic solutions and any
extension agreeing on the ray segments used. The [closed construction](vortex_closed.md)
and the [original launch problem](vortex_trajectory.md) have different
hypotheses. Neither the original launch-to-entry gap nor the propagation
of late signals to a fixed receiver is closed here. For the latter,
one must control a region wider than $x=O(T)$, check the receiver's
lifetime and record first arrivals in its proper time as emission
curvature increases. A local trapped orbit alone cannot decide that test.

The [visibility follow-up](vortex_visibility.md) propagates a necessary
area bound along outgoing rays, bounds the lifetime in the constructed
equatorial belts and evolves the original receiver patch separately.
