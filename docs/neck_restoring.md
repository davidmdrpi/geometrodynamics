# What restores a breathing neck?

22 December 2026 · [Registration](https://github.com/davidmdrpi/geometrodynamics/commit/8e47172208fe98536c4fe08e6dc7f450192de459) · [Protocol](neck_restoring_prereg.md) · [Measurements](../experiments/closure_ledger/runs/20261222T195835Z_neck_restoring_probe/probe.json) · [Solver](../geometrodynamics/waves/neck_restoring.py)

**The scalar supplies positive relaxed stiffness and insufficient inertia.**
In the fixed-mouth family, allowing the field velocity to adjust leaves a
negative coefficient for the radius velocity squared. Adding enough inertia
to restore positivity gives a mode extremely close to 5/2 in the registered
example. Less than one part per million of its kinetic norm is in the radius.
A frequency match alone would misidentify a field mode as a slow throat mode.

R1, R2 and R3 passed at both angles. **R4 failed** for the shorter flux pulse.
All numerical gates passed. The physical support and gravitational action
remain unspecified.

**After review.** [Einstein's radial equation](#after-review--einsteins-equations-imposed)
at the neck centre contains no free inertia, so the coefficient −L is a property of the
prescribed metric family. This does not show that the reduced kinetic form of a complete
throat is positive. How the support responds decides the central motion. With unit central
lapse, a pole at 5/2 requires that response to be within 0.0003 to 0.0011 of neutral
at the pole. In the diagnostic pencil the radius weight sits far above 5/2, at a place that
depends on the trial inertia.

## Which motion is being varied?

Use the conformal scalar of [#418](neck_launch.md), per unit solid angle.
Let $R=\sin a$, $b=R^2$, $B=b+q(t)$, $S(B)=\sqrt{R^2-B^2}$.
Hold the exterior fixed. In the neck take unit lapse, zero shift and

$$
ds_5^2=-dt^2+S(B)^2dx^2+r(B,x)^2d\Omega_3^2,\qquad
r^2=B^2+S(B)^2x^2,\qquad -1\le x\le1.
$$

This specifies a particular material motion. At equilibrium $s=S(b)x$,
$\phi_0=s/(b^2r)$ and $\partial_s\phi_0=1/r^3$. Freeze this background at
fixed $x$ when varying the action. Assume external **linear** sources in
the chosen coordinates cancel first variations of the field and radius.
They have no second derivatives. Unit flux describes the reference state.
Changing the source ensemble can change the stiffness. No assumption that
a free static flux solves the global scalar equations is needed.

This calculation varies a prescribed metric family. It omits the Einstein
action, constraints, supporting material and any independent junction dynamics.
The sign below is a property of this restricted scalar contribution.

## Static restoring term

The part of the potential depending on $B$ is

$$
U=\frac12\int_{-1}^1\frac{r^3}{S}\phi_x^2\,dx
-\frac9{16}R^2\left(\cos a-\frac{S}{R}\right)\sum_{\pm}\phi(\pm1)^2 .
$$

The second term comes from the distributional spatial curvature at the
mouths. Write $u=\partial_B\log S=-b/S^2$ and
$v=\partial_B\log r=b(1-x^2)/r^2$ at $B=b$. Twice differentiating gives

$$
C=\frac12\int_{-S}^{S}
\left[\frac{3(1-x^2)}{r^2}+3v^2-6uv+\frac1{S^2}+3u^2\right]\frac{ds}{r^3}
-\frac98\frac{R^3}{S^3}\phi_0(S)^2 .
$$

With odd field displacement $f$, stiffness $K$ and the force $h$ of #418,
the quadratic potential is $(Cq^2-2q h^T f+f^TKf)/2$. Minimizing over $f$
leaves $C-P$ with $P=h^TK^{-1}h$. The solver uses the full finite element
space for this step. The ratio $C/P$ compares the direct Hessian with static
softening. It is **not** a prescription for switching a detector.

For an independent check solve $(\sin^3\chi\,y')'=(9/4)\sin^3\chi\,y$
with $y(\pi/2)=0$ and set $Z=-R^3 y'(a)/y(a)$. On the half neck put
$F=3v-u$, $H=(9/8)bR\phi_0(S)/S$, $d\mu=ds/r^3$. The minimizing trace at
unit displacement is $T=\int(H-F)d\mu/(1+Z\int d\mu)$. The first integral
$r^3 f'=H-F-ZT$ then gives $P=2[\int(H-F-ZT)^2d\mu+ZT^2]$.
All these integrals run from the center to the mouth.

## Why the scalar kinetic term is insufficient

The scalar Lagrangian contains $-\xi\mathcal R_5\phi^2/2$ with $\xi=3/16$.
In the metric above the extrinsic expansion rates are
$(u,v,v,v)\dot q$ at first order. With expansion tensor $A$ and trace $T_A$,
the time part of the curvature is
$2\dot T_A+T_A^2+\mathrm{tr}(A^2)$, as follows directly from
$\Gamma^0_{ij}=\dot g_{ij}/2$ and $\Gamma^i_{0j}=A^i{}_j$.
Integrate the time derivative by parts using $\partial_t dV=T_A dV$.
After dropping the endpoint term, the velocity part is

$$
2L_{\rm kin}=\int dV\left[\dot f^2+
4\xi(u+3v)\phi_0\dot f\dot q+6\xi v(u+v)\phi_0^2\dot q^2\right].
$$

The free field term includes the exterior, where the expansion vanishes.
Completing the square leaves the following coefficient of $\dot q^2$,

$$
M-c^Tm^{-1}c\ \longrightarrow\
\xi\int [6v(u+v)-4\xi(u+3v)^2]\phi_0^2dV
=-\frac{3\xi}{4}\int(u-v)^2\phi_0^2dV=-L .
$$

Here $m$ is the field mass matrix, $c$ the mixed mass column and $M$ the
direct radius inertia. The arrow denotes completion in the full velocity
space. The discrete projection approaches this limit under refinement.
A scalar with an externally prescribed metric is consistent. Promoting this
metric variable to an independent positive-energy oscillator requires more
physics.

## Which pole belongs to the radius?

Add radius inertia $I$ with no extra stiffness. For squared frequency $\lambda$
the field equation gives $f=(K-\lambda m)^{-1}(h+\lambda c)q$ away from field
poles. Hence the added mass required at a specified frequency satisfies

$$
I=\frac{C-(h+\lambda c)^T(K-\lambda m)^{-1}(h+\lambda c)}{\lambda}-M .
$$

We tested $\lambda=1/4$ by independently diagonalizing the resulting pencil.
For the spectrum at **diagnostic** $I=2L$, define
$D=I+M-c^Tm^{-1}c$. For a mass-normalized eigenvector the squared fraction
orthogonal in the kinetic metric to the pure field subspace is $p_j=D|q_j|^2$.

| Registered measurement | 0.085 | 0.115 |
|---|---:|---:|
| R1 direct stiffness / static softening $C/P$ | 1.55910 | 1.56936 |
| Scalar residual inertia / $L$ | −0.999617 | −0.999441 |
| R2 lowest frequency | 2.499899 | 2.499666 |
| Radius fraction in that mode | 2.42 × 10⁻⁸ | 2.30 × 10⁻⁷ |
| Sum over first five | 3.28 × 10⁻⁶ | 2.97 × 10⁻⁵ |
| R3 added inertia / $L$ required at 1/2 | 111,673 | 39,090 |

The large inferred mass at 1/2 assumes no added stiffness. This frequency
satisfies the same odd half-period phase rule as 5/2. The inverse calculation
does not infer the true radius mass.

### After review — where the radius weight sits

The [review](https://github.com/davidmdrpi/geometrodynamics/pull/420#pullrequestreview-6467642118)
asked for two controls. The first removes the radius. The second uses every mode
of the same diagnostic pencil with $I=2L$.

| | 0.085 | 0.115 |
|---|---:|---:|
| Lowest mode of the field alone | 2.500034 | 2.500114 |
| Lowest mode with the radius | 2.499899 | 2.499666 |
| Frequency below which half the radius weight lies | 173.4 | 97.2 |
| The same times b | 1.250 | 1.280 |

- The mode near 5/2 is the free field mode. Its frequency says nothing about the
  throat, and the frequency half of R2 could hardly fail.
- The median is a property of this pencil and not a throat frequency. At I = 10L it
  falls to 0.398/b and 0.435/b, while the lowest modes stay at 2.499899 and 2.499664.
  The question left open in [#418](neck_launch.md#next-test) needs a physical support.
- R3 repeats the stiffness result. The required inertia is $(C-P)/(\lambda L)$ to
  about one part in 10⁵, so passing a threshold of 100 was nearly certain.
- The stiffness depends on the sources. Here they are fixed and linear. If the
  flux were conserved instead, the gradient energy alone would be about six times
  stiffer. That estimate omits the shells.

### Additional bound after the run

For a support contributing only inertia $I$ and nonnegative stiffness $K_s$,
the radius entries of the inverse mass and stiffness matrices give the sum rules

$$
\sum p_j=1,\qquad \sum p_j/\omega_j^2=D/(C+K_s-P).
$$

Consequently $\sum_{\omega_j\le\Omega}p_j\le\Omega^2 D/(C+K_s-P)$.
Taking the full velocity limit $D=I-L$, even **half** the radius weight at
or below 2.6 requires $I/L\ge1+(C-P)/(2\cdot2.6^2 L)$, approximately
**2,066 and 724** at the two angles. This bound is conditional on the fixed
couplings and absence of additional support coordinates. An independent
support mode or a change of the static Hessian could alter the conclusion.

## R4 — a different calculation for switched contacts

The [review of #419](phase_width.md#after-review--finite-contacts) proposed
integrating the retarded field response over a Gaussian contact. We used
that Dawson integral with the original three switched pulses, no fitted
parameter, $a=0.115$, cutoff $4/b$ and 80 steps per width. The frozen
comparison is 1.106394 from #419. The table gives width excess $X$ and
worst response error $E$ in the order unit, frozen, calculated.

| Background and duration | Calculated multiplier | $X$ | $E$ |
|---|---:|---|---|
| Flux, 1.5b | 1.07411 | 0.002619 / 0.000944 / 0.001176 | 0.06637 / 0.06802 / 0.06663 |
| Flux, 3b | 1.07684 | 0.010780 / 0.001599 / 0.000389 | 0.13997 / 0.11815 / 0.11297 |
| Uniform, 3b | 0.57169 | 0.004583 / 0.007254 / 0.000747 | 0.06773 / 0.07168 / 0.05456 |

The calculated value beats both alternatives on width at 3b for both
backgrounds. At 1.5b it loses to the frozen fit on width and to the unit
multiplier on response error. The failure survives doubling time resolution.
The negative result stays in the archived verdict.

## After review — Einstein's equations imposed

This section was derived after the registered runs. It changes no registered result.

**The central radius obeys an exact equation.** Take any metric
$-N^2dt^2+\Lambda^2ds^2+\rho^2d\Omega_3^2$ that is mirror symmetric about $s=0$.
There $\rho'=0$ at all times, and every term with $N'$, $\Lambda$ or $\dot N$ drops out
of the radial Einstein equation once proper time $\tau$ is used. For
$B(\tau)=\rho(\tau,0)$ and total radial pressure $p_s$ at the centre,

$$
\ddot B=-\frac{1+\dot B^2}{B}-\frac{8\pi G_5}{3}\,p_s\,B .
$$

Nothing is assumed about the matter, and no inertia appears that could be chosen. In
spherical symmetry gravity has no radial wave of its own (Birkhoff), so the radius is not
an independent oscillator. The coefficient −L above belongs to a calculation in which the
metric family was prescribed. A local equation cannot establish that the kinetic form
left after solving the constraints is positive. That depends on the support.

**The support decides stability.** A static neck needs $8\pi G_5p_s=-3/b^2$. Let the total
tension at the centre respond instantaneously as $|p_s|\propto B^{-n}$ for small changes.
Then, in proper time at the centre,

$$
\ddot q=-\frac{n-2}{b^2}\,q,\qquad \Omega^2=\frac{n-2}{b^2} .
$$

| Response of the support | n | Central motion |
|---|---:|---|
| Tension does not respond | 0 | grows at rate $\sqrt2/b$ |
| Neutral: tension always balances the new radius | 2 | static at every radius |
| Tension set by a conserved radial flux | 6 | oscillates at $2/b$ |

**A slow throat is a nearly neutral throat.** The detector's 5/2 is measured on the clock of
the global return schedule. For a static central lapse $N_0$ a frequency $\omega_t$ on that
clock is $\Omega=\omega_t/N_0$ at the centre, so

$$
n-2=\left(\frac{b\,\omega_t}{N_0}\right)^2 .
$$

At $\omega_t=5/2$ and the registered $N_0=1$ this is **0.00032** at a = 0.085 and
**0.00108** at a = 0.115. A support with another lapse also has its own optical return time,
which changes the target. If the response depends on frequency, this condition fixes it at
the pole and not necessarily in the static limit. For $N_0$ of order one, an ordinary
departure from neutrality gives a frequency or growth rate of order 1/b. Matching the
detector therefore needs a reason for the support to be neutral, such as a symmetry
under changes of scale. We have not found one.

**The sign depends on the constraint.** The Einstein kinetic term per unit solid angle and
$\dot q^2$ is $\int(K_{ij}K^{ij}-K^2)dV$. Let $w=\rho v$ be the areal velocity. The
momentum constraint without matter momentum fixes the radial strain rate as $w'/\rho'$.

| Radial strain rate, same areal velocity | 0.085 | 0.115 |
|---|---:|---:|
| Prescribed, as in the registered family | −25.96 b² | −22.37 b² |
| From the momentum constraint | **+6.28 b²** | **+6.46 b²** |

Integration by parts for a velocity that vanishes at the mouth gives

$$
\int_{-S}^{S}(K_{ij}K^{ij}-K^2)dV
=6b^2\int_0^S\left(-\frac{d w^2}{ds}\right)\frac{\rho-s\,\mathrm{arsinh}(s/b)}{s}\,ds .
$$

The kernel is positive for $|s|<1.509\,b$ and negative beyond. The sign is thus a property
of the motion chosen and not of the throat. Neither row is a physical mass, because the
Hamiltonian constraint has not been solved.

The rows also differ at the mouth. With $N=\Lambda=1$ on the reference slice the proper slope
$J=\rho'/\Lambda$ changes at the rate $\dot J=w'-\alpha\rho'$. The momentum constraint is the
statement $\dot J=0$, so the constrained motion preserves the slope to first order and needs
no added angular surface layer there. The prescribed motion has
$\dot J(S)=-b/(S\sin a)$ and does change it. Other junction conditions remain to be checked.

**What stays open.** The equation holds at the centre only. The response $n$ is a
summary of a field problem along the whole neck, and it can depend on frequency. A static
neck that flares outward needs $\rho_{\rm matter}+p_s<0$. A conserved flux alone does not
supply that, so the third row describes a response and not a complete throat. Whether a
support that does supply it is itself free of ghosts is the remaining obstacle. The
[focus-action test](focus_action_admission.md) already rejected one candidate.

## Checks and next step

The centered second difference caught a missing factor of $R$ in the initial
implementation of the shell Hessian. Correcting the derivative to $R^3/S^3$
left the registered protocol unchanged. The first attempt was not archived. Its author
[reports](https://github.com/davidmdrpi/geometrodynamics/pull/420#pullrequestreview-6472765342)
that it stopped on an indefinite stiffness matrix before the eigensolve. A diagnostic then
showed $C/P$ = −6.05 and −3.89, so R1 was seen to fail under a failed gate. No R2 or R3
outcome existed before the correction. Recomputing with $R^2/S^3$ in the shell term gives the
same two ratios. Final relative errors in $C$ were below
$7\times10^{-7}$ and in $P$ below $10^{-11}$. Bisection changed the first
frequency by less than $10^{-9}$ relative. Both target poles were within
$10^{-10}$ of 1/2. Pulse symplectic defects were below $6\times10^{-13}$.
Doubling time resolution changed $X$ and $E$ by less than 1.1%.

[Gauss–Bonnet gravity](egb_neck_breathing.md) does not change the neutral point and cannot
slow this neck by itself. A [gauge holonomy on a rigid handle](holonomy_detector.md) avoids the
radius inertia but in the model tested needs a charged background that does not radiate.

The next test is to compute the response $n$ for a specific support action that
holds the neck open, including its frequency dependence and its own kinetic sign.
A response near 2 at the pole would make a slow throat possible, once the lapse and the
optical return time of that support are included. Check the pole residue as well as its
frequency before using it as a detector.

*Added later.* The response is now known for [one support](neck_support.md#the-inertia-of-the-radius),
a brane of negative tension with a radial flux on a neck that is a mirror. For motion that
is the same all over the S³ it is $n=6q^2/b^4$, and the inertia is positive once the
constraints are solved. Slightly above $q^2=b^4/3$ the throat is slow. The pole residue
has not been calculated.

~~~sh
OPENBLAS_NUM_THREADS=1 python -m experiments.closure_ledger.neck_restoring_probe
python -m pytest -q tests/test_neck_restoring.py
python scripts/check_probe_verdicts.py --only neck_restoring_probe --jobs 1
~~~
